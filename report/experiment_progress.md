# req.txt 进度与实验记录（2026-12-21）

## 完成情况

| 要求 | 状态与证据 |
| --- | --- |
| 将 MATLAB RPN-CG 移植为 C++，遵守现有风格 | 已有 `ROPTLIB/Solvers/RPNCG.{h,cpp}`、`ROPTLIB/test/BenchmarkRPNCG.cpp`；当前求解器文件含未提交的性能优化，本次不覆盖。移植在测试的 SPCA/Stiefel 场景可运行；不宣称对任意流形或所有输入正确。 |
| Overleaf 文档说明类关系、成员函数/变量、运行逻辑、内存 | 已有 `report/RPNCG_report_optimized_fontfix.tex`（本地未跟踪）完整草稿；本次实验的独立、可上传 TeX 记录见 `report/current_experiments.tex`。本地文件不等于已在线创建 Overleaf 项目。 |
| 与 C++ 一阶算法比较 | 已有同一输入上的 RPNCG 与 IRPG 三轮历史结果 `report/results/cpp_results.csv`；本次 WSL 重新编译/运行的三轮记录为 `report/results/2026-12-21-local/cpp_results_local.csv`，未覆盖历史 CSV。 |
| 与 MATLAB 二阶算法比较 | 原参考实现在 `matlab submit/RPN-CG/SPCA/solvers/driver_rpncg.m`；已提供历史三轮 `report/results/matlab_results.csv`，本次本机单线程重跑见 `report/results/2026-12-21-local/matlab_results_local.csv`。 |
| 时间开销和主要计算次数 | 两端计数均包含 f、g、梯度、Hessian-向量积、prox、Jacobian 作用和回缩。后验残差计算在计时/计数之外。 |

## 输入、环境和计时口径

历史共享输入是 `report/results/B.csv` 和 `report/results/X0.csv`；SHA-256 分别为 `BE80D03B81B762EB63580BB92732B1323F9F0962D317AEF15CB10B410285C0BA`、`F356757239193EDCE1D18EE9816B5F95BDC144DF71C2FF3F61C686CB6148519C`。配置 $m=50,n=800,p=5,\lambda=0.8$，容忍度 $10^{-6}$，最大迭代 1000，polar 回缩。各算法原生停止规则不同；共同的固定步长近端残差仅作为后验诊断。MATLAB R2024b PCWIN64，Intel MKL 2024.1，`-singleCompThread`；C++ 使用 WSL Kali 的 g++ 15.2.0、`-O2`、系统 BLAS/LAPACK，`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`。同一物理机器，但 Windows 与 WSL 的运行时/BLAS 不同，不支持直接推算语言加速比。

MATLAB 新实验从历史的 B/X0 CSV 读取数据，而不是重新生成随机数；三次耗时为 0.395395、0.2147995、0.2697725 秒（中位数 0.2697725 秒），每次均为 172 步、$F=-38.814831798422503$、近端残差约 $1.86003\times10^{-8}$，调用数 f/g/grad/H/prox/J/R = 189/821/173/632/730/1473/188。第一轮包括 MATLAB 函数首次执行的潜在预热；计时不包含读 CSV、谱范数计算和后验诊断。

C++ 本机重跑生成的 B/X0 与历史 CSV 的 SHA-256 逐字节一致。当前未提交优化版 RPNCG 三次为 147 步，时间 0.220173047、0.205018324、0.214227103 秒（中位数 0.214227103 秒），$F=-38.50512326085277$，固定步长近端残差 $1.22854\times10^{-9}$，f/g/grad/H/prox/J/R = 193/833/148/640/468/1293/192。相同 WSL 二进制中的 IRPG 三次为 552 步，时间 0.241146902、0.246893533、0.243585075 秒（中位数 0.243585075 秒），$F=-38.814831802778059$，残差 $1.20449\times10^{-6}$，f/g/grad/H/prox/J/R = 815/815/562/0/1014/4127/814。两种 C++ 方法的单次耗时可在同一构建环境下比较；但原生停止判据和收敛驻点不同，不能推广为同等解质量下的加速。MATLAB 使用 Windows/MKL，不能把三方法中位数直接解读为跨语言加速比。历史 C++ RPNCG 的 $g$ 与 prox 计数分别为 1473、615；本次缓存优化后为 833、468，但跨 GCC/BLAS 环境不能用两次时间差量化优化收益。

## `matlab submit` 的其他实验（仅供外部参考）

`matlab submit/RPN-CG/SPCA/rand_data/table_rand.m` 比较 ManPG、ManPG-Ada、ManPQN、RPN-CG、RPN-CGH：$m=50$，$(n,p,\lambda)=(400,8,0.8),(800,8,0.8),(400,12,0.8),(400,8,1)$，以 $A^\top$ 左奇异向量初始化，每组 20 个被接受的种子，`stop=1e-10`、`maxiter=5000`。现存 `table_rand.txt` 是汇总均值，不含逐次原始调用计数。例如 $(800,8,0.8)$ 下 MATLAB RPN-CG 平均 215.05 步、0.60 秒；ManPG 平均 4232.80 步、3.56 秒。由于维度/初值/精度不同，这不是本次 $p=5$ 的跨语言性能对照。

`matlab submit/RPN-CG/SPCA/RPNCG_vs_RPNCGH.m` 在 $(m,n,p,\lambda)=(50,600,10,0.8)$、固定种子 1 下比较二阶 RPN-CG 与 RPN-CGH 的不同 $\epsilon$（每组重复 20 次）；`RPNCG_vs_RPNCGH.txt` 记录的是同一数据重复运行的平均值，不是 20 个独立随机问题。`matlab submit/RPN-CG/CM/` 是另一个 CM 问题，不能直接与 SPCA 目标值比较。上述原始实验不含所要求的 prox/Hessian 等调用次数；其输出仅作为文献/仓库背景，不冒充本次实测。

## 重要限制与下一步

历史三方法数据中 C++ RPN-CG 最终目标值 $-38.50512326$，MATLAB RPN-CG 与 C++ IRPG 约 $-38.81483180$；即使近端残差都小，也不能据此认为移植逐步数值等价。应在同一输入上导出前若干步的 $F,t,\|v\|,\|u\|$、活动集、tCG 状态，定位首次分岔，避免把不同局部解的时间差称作同精度加速。MATLAB 计数脚本由原驱动添加计数、保留未阈值化的最终点；主要指标可复现，但 Windows/WSL 性能不可直接归因于语言。
