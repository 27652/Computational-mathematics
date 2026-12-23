# RPNCG Commit 3 / Commit 4：曲率接口与问题类型解耦

日期：2026-12-23。

本文中的 Commit 3 / Commit 4 是变更分组名称，不代表已经执行 Git commit。
本次目标是迁移几何细节和显式配置参数，不改变现有 RPNCG 外层迭代、活动集、
SSN/tCG、线搜索、停止准则或其默认数值策略。

## 1. Commit 3：几何细节归属流形

### 1.1 接口与失败策略

在 `ROPTLIB/Manifolds/Manifold.h` 新增虚函数：

```cpp
virtual Vector &WeingartenExtr(const Variable &x, const Vector &eta,
    const Vector &normal, Vector *result) const;
```

所有输入/输出均使用环境空间的外蕴表示；`normal` 是点 `x` 的法向量。
当 `eta` 为切向量时，接口表示 `D P_x[eta](normal)`，即这里采用符号约定下的
Weingarten 映射。**RPNCG 的调用还要求定义非切向 `eta` 的环境空间延拓**：
活动集限制/补零后的 tCG 向量未必是完整流形的切向量，SSN 方向也未必精确满足切约束。
不能在接口内部擅自投影输入或输出，否则不是对旧代码的等价迁移。

`Manifold.cpp` 的默认实现抛出 `std::logic_error`，而不是返回零曲率。
其他流形须显式实现该接口；平直流形也须明确提供零曲率实现。
RPNCG 构造时以零向量探测接口支持情况，缺失实现立即失败；内蕴表示仍被明确拒绝。
这去除了 `dynamic_cast<Stiefel *>` 限制，但不意味着所有现有流形已具备所需功能。

### 1.2 Stiefel 实现与符号

对实 Euclidean Stiefel 流形，令 `sym(A)=(A+A^T)/2`，则

```text
P_X(Z) = Z - X sym(X^T Z)
W_X(eta,N) = -eta (X^T N) - X sym(eta^T N).
```

第二个公式是旧 `RPNCG::ApplyBB()` 中几何项的原样迁移（相反号），
也定义了本接口对非切向 `eta` 的延拓。它不额外投影 `eta` 或结果。
实现放在 `ROPTLIB/Manifolds/Stiefel.{h,cpp}`，而不是求解器中。

`Run()` 中的法向乘子转换维持原样：SSN 原生法向坐标经
`ObtainNorVerExtr()` 转为环境向量，再乘以 `-1` 得到论文约定下的 `Blambda`。
`ApplyBB()` 只执行：

```cpp
Prob->EucHessianEta(x, y, &Hv);
Mani->WeingartenExtr(x, y, Blambda, &Wv);
return Hv - Wv;
```

因此仍有

```text
BB(y) = Hess_euc f(X)[y] + y (X^T Blambda) + X sym(y^T Blambda).
```

求解器及 `tCG()` 不再持有 `X^T Blambda` 等 Stiefel 专属中间量。
Hessian-向量积调用计数保持每次 `ApplyBB()` 加一。

## 2. Commit 4：初始步长与 SSN 参数由调用方配置

### 2.1 显式提供初始近端步长

`RPNCG.cpp` 不再包含 `Problems/StieSPCA.h`，也不再识别 `StieSPCA`、读取其 `L`，
或对其他问题默认采用 `t=1`。新增公开参数 `InitialProxStep`，默认值为 NaN，
`Run()` 必须在使用前检查其为正有限数；未提供、零、负数、NaN 或无穷均抛出
`std::invalid_argument`。

SPCA 驱动负责提供原来的 `1/L`，例如：

```cpp
Stiefel domain(n, p);
domain.ChooseParamsSet4(); // 外蕴坐标、Euclidean 度量、polar 回缩
StieSPCA problem(B, lambda, n, m, p, 1);
problem.SetDomain(&domain);
RPNCG solver(&problem, &X0);
solver.InitialProxStep = 1.0 / problem.L;
solver.CheckParams();
solver.Run();
```

也可以使用现有参数映射接口：

```cpp
PARAMSMAP params;
params["InitialProxStep"] = initialStep; // 调用方根据自身问题选择正有限数
params["SMCGmaxiter"] = 30;
solver.SetParams(params);
solver.CheckParams();
solver.Run();
```

`test/testRPNCG.cpp` 和 `test/BenchmarkRPNCG.cpp` 已迁移。
只调用 `ProxResidual(x,t)` 的诊断对象使用显式传入的 `t`，不需要设置供 `Run()` 使用的
`InitialProxStep`；诊断仍受该对象的 SSN 参数配置影响。

### 2.2 SSN 配置及默认值

以下原硬编码值成为 `RPNCG.h` 的公开成员，并可由同名 `PARAMSMAP` 键设置：

| 参数 | 默认值 | 含义 |
| --- | ---: | --- |
| `SMlambda` | 0.2 | 初始正则化系数 |
| `SMnu` | 0.99 | 非单调残差接受比例 |
| `SMtol` | 1e-11 | 外层开始时的 SSN 平方残差容忍度参数 |
| `SMCGtol` | 0.1 | SSN 内层 CG 的相对容忍度系数 |
| `SMeta1` / `SMeta2` | 0.2 / 0.75 | 残差比接受阈值 |
| `SMgamma1` / `SMgamma2` | 3 / 5 | 正则化更新系数 |
| `SMbeta` | 0.1 | SSN safeguard 步长 |
| `SMmaxiter` | 1000 | 每次近端子问题的 SSN 迭代上限 |
| `SMCGmaxiter` | 30 | 每步 SSN 的 CG 迭代上限 |
| `SMwindow` | 5 | 非单调残差历史窗口长度 |

初始 `innertol` 仍按旧策略计算，仅将 `1e-11` 替换为 `SMtol`：

```text
max(1e-13, min(SMtol, 1e-3 sqrt(Tolerance) InitialProxStep^2)).
```

后续随方向范数收紧 `innertol` 的策略、硬保护阈值和正则化更新形式未变。
`SMtol` 不是所有迭代统一使用的绝对容忍度；`1e-13` 的初始下界也仍然生效。
`CheckParams()` 检查新增参数范围；调用方调整配置后应先调用它。

## 3. 构建依赖修复

在基类新增虚函数会改变虚表布局。首次增量构建曾发生段错误，
原因判断为旧目标文件与新头文件/虚表布局混用；全量重编是必要排查步骤。
为避免再次发生，`ROPTLIB/benchmark.sh` 现在：

- 使用 `-MMD -MP` 生成项目头文件依赖；源文件、依赖头文件、构建脚本发生变动，
  或 `.d` 文件缺失时重编相应对象。
- 仅链接 `sources` 明确列出的对象，不再链接 `benchmark-build/*.o`，
  防止把其他测试或历史实验的对象意外混入可执行文件。
- 保留原有优化级别、BLAS/LAPACK 和单线程运行设置。

依赖解析用于当前工程的无空格相对源文件/头文件路径，不是通用 Make 解析器。

## 4. 验证记录

### 4.1 重构前基线

使用同一工作区重构前的 `bash benchmark.sh`，两次脚本运行共采集六次 RPNCG 求解；
下列非时间指标一致。这里比较的是修正后的 **172 步** 基线，不是历史文档中的 147 步版本。

配置：seed 2，`m=50, n=800, p=5, lambda=0.8`，`Tolerance=1e-6`，
最多 1000 步，Euclidean Stiefel、polar 回缩，初始步长 `1/L`。
固定步长近端残差是计时/计数以外的后验诊断。

| 指标 | 重构前 |
| --- | ---: |
| 外层迭代 | 172 |
| 最终目标值 | -38.814831798422489 |
| 固定步长近端残差 | 1.8600327261962183e-08 |
| f / g / gradient | 189 / 821 / 173 |
| Hessian-vector / Prox / Jacobian / Retraction | 632 / 558 / 1473 / 188 |

### 4.2 重构后验证

WSL / GCC 15.2.0，`-O2`、系统 BLAS/LAPACK，
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`。全量重编后的三轮 RPNCG
非时间指标均一致：

| 指标 | 重构前 | 重构后 | 结论 |
| --- | ---: | ---: | --- |
| 外层迭代 | 172 | 172 | 一致 |
| 最终目标值 | -38.814831798422489 | -38.814831798422517 | 绝对差约 2.84e-14 |
| 固定步长近端残差 | 1.8600327261962183e-08 | 1.8600338934700721e-08 | 绝对差约 1.17e-14 |
| f / g / gradient | 189 / 821 / 173 | 189 / 821 / 173 | 一致 |
| Hessian-vector | 632 | 632 | 一致 |
| Prox / Jacobian / Retraction | 558 / 1473 / 188 | 558 / 1473 / 188 | 一致 |

重构后可行性 `||X^T X-I||_F=2.9980288783831382e-15`，
稀疏率（`|X_ij|<1e-5`）为 0.471。日志记录 SSN / tCG 总迭代为 386 / 460。
同时运行的 IRPG 三次仍均为 552 步、目标值 `-38.814831802778059`、
残差 `1.2044851039702273e-06`。

RPNCG 三次耗时为 0.253005763 / 0.231343572 / 0.233659593 秒；
构建/接口验证工作可能造成竞争，这些时间仅作为原始运行记录，不据此判断性能变化。
结果已从被忽略的 `ROPTLIB/benchmark-build/cpp_results.csv` 单独归档至
[`results/2026-12-23-commit34/cpp_results.csv`](results/2026-12-23-commit34/cpp_results.csv)，
不会覆盖已有历史实验。

### 4.3 接口回归测试与 CMake

新增 `ROPTLIB/test/testRPNCGContracts.cpp` 和 CTest 测试 `RPNCGContracts`。
为复用编译对象，`CMakeLists.txt` 将 SPCA 测试的 `main`/驱动移至独立可执行目标，
两个测试目标链接相同核心对象；核心源列表和算法编译设置不变。

覆盖内容：

- 对 `(n,p)=(5,1),(7,3)` 的切向和非切向输入检查旧曲率公式、BB 符号，以及
  投影的环境空间延拓的中心差分；额外以 `eta=X` 检查不得投影掉的 `-2N` 项。
- 未实现曲率的测试平面：直接调用与 RPNCG 构造均须抛出 `logic_error`。
- 内蕴 Stiefel 坐标：RPNCG 构造须抛出 `invalid_argument`。
- 缺失/非法初始步长、SSN 参数映射与非法窗口检查。
- 显式零曲率的非 Stiefel 测试平面与非 SPCA 二次问题：验证运行、接口调用和残差。

WSL 中的 CMake Release 全量构建及新增接口测试目标构建均已通过。
CTest 实际执行结果为：

```text
1/1 Test #1: RPNCGContracts ...................   Passed    0.04 sec
100% tests passed, 0 tests failed out of 1
Total Test time (real) = 0.12 sec
```

测试日志末尾为 `RPNCG interface contracts: PASS`，上述曲率差分、异常、参数映射和
非 SPCA 二次问题断言均通过。二次测试问题取 `g=0`，使用基类的恒等近端映射；
其未覆盖 `ProxW` 的提示不影响该测试的数学定义，不能据此推断一般非光滑问题可省略实现。
原有 `testRPNCG` 可执行文件也已在调整后的 CMake 结构下重建并运行，仍为 172 步，
`nH=632`、`nR=188`、SSN / tCG 总迭代为 386 / 460。

该构建目录由 WSL 创建，应始终在 WSL 内配置、构建和测试，不可直接复用为 Windows
原生 CMake 构建目录；Windows 端调用会因缓存中的 `/mnt/d/...` 路径不兼容而失败。

复现命令（WSL 中，在 `ROPTLIB/` 目录下）：

```bash
cmake -S . -B build/commit34 -DCMAKE_BUILD_TYPE=Release
cmake --build build/commit34 --parallel 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ctest --test-dir build/commit34 --output-on-failure
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/commit34/bin/testRPNCG
bash benchmark.sh
```

## 5. 适用范围与未改动内容

- 当前生产曲率实现是实 Euclidean Stiefel 的环境空间延拓；未为其他流形批量实现曲率。
- 新问题仍须正确实现 `f`、`g`、`EucGrad`、`EucHessianEta`、`ProxW`、`CalJW`；
  流形仍须提供一致的法向坐标/环境表示映射、回缩和曲率延拓。
- 移除类型耦合不等于已证明任意流形、非 Euclidean 度量或复数流形上的算法正确性。
- 曲率项的加法分组发生变化，允许浮点舍入量级的目标值/残差差异；
  不要求逐位相同，也不将聚合指标一致解释为逐步轨迹已经验证一致。
- 不以本次数值回归主张性能提升；默认参数保持旧策略，而非重新调参追求相同结果。
- 未修改用户已有的 `report/RPNCG_revised.tex`、`report/RPNCG_revised.pdf` 变更，
  未执行 Git commit 或推送。
