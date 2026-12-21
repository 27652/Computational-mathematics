# 本机复测原始记录

- `run_matlab_local.m` 从 `../B.csv`、`../X0.csv` 读取共享输入，调用 `report/matlab-benchmark/driver_rpncg_counted.m` 三次，输出 `matlab_results_local.csv`；`matlab-run.log` 是标准输出。
- `matlab-probe.log` 是 MATLAB 版本、BLAS 和线程探针，不含求解计时；日志保留在本地，默认不纳入版本管理。
- `cpp_results_local.csv` 是本次 WSL/GCC 15.2 构建当前工作区源码（含未提交 RPNCG 优化）的三轮 RPNCG/IRPG 记录，取自 `ROPTLIB/benchmark-build/cpp_results.csv`。请勿与 `report/results/cpp_results.csv` 的历史 GCC 14.2.0 基准混同。构建产生的 B/X0 经 SHA-256 校验与历史共享输入逐字节相同。
- `current_experiments.pdf` 是 `report/current_experiments.tex` 的本机编译产物；`.aux`、`.log` 是未跟踪的临时文件。

SHA-256（历史共享输入）：`B.csv` = `BE80D03B81B762EB63580BB92732B1323F9F0962D317AEF15CB10B410285C0BA`；`X0.csv` = `F356757239193EDCE1D18EE9816B5F95BDC144DF71C2FF3F61C686CB6148519C`。
