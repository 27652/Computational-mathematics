 Computational Mathematics: RPN-CG

C++ implementation of the [Riemannian Proximal Newton-CG method](https://arxiv.org/abs/2405.08365) in ROPTLIB, with the original MATLAB implementation as a reference. The current focus is sparse PCA on the Stiefel manifold.

## Repository overview

- `ROPTLIB/`: C++ library, including `Solvers/RPNCG.cpp` and the test entry points in `test/mainRPNCG.cpp` and `test/testRPNCG.cpp`.
- `RPN-CG/`: upstream MATLAB reference implementation (Git submodule), with SPCA and CM experiments.
- `report/`: implementation notes, requirements, and LaTeX report.
- `paper/`: reference paper.
- `matlab/`:matlab implement.

## Brief roadmap

- [x] Implement the initial C++ RPN-CG solver and sparse PCA test entry point.
- [x] Document class relationships, solver logic, parameters, and memory management.
- [x] **Check MATLAB/C++ agreement:** share input data and initial points, align retractions and stopping criteria, and investigate differences in inner iterations.
- [x] **Run matched SPCA benchmarks:** compare C++ RPN-CG with C++ first-order IRPG and MATLAB RPN-CG on the same numerical input and initial point (three runs each).
- [ ] **Publish results and polish:** update the LaTeX report, expand regression tests, and clean up solver configuration and code style.

## SPCA benchmark: first-order C++ vs. second-order C++ / MATLAB

Configuration: $B\in\mathbb R^{50\times800}$, $X_0\in\mathbb R^{800\times5}$, sparsity penalty $\lambda=0.8$, tolerance $10^{-6}$, at most 1000 outer iterations, and polar retraction. The current WSL C++ benchmark generated `ROPTLIB/benchmark-build/B.csv` and `X0.csv`; their loaded numeric arrays match `report/results/B.csv` and `X0.csv` elementwise (the CSV file bytes differ). MATLAB's local rerun read the latter files. Each method ran three times; values other than time were identical across its three runs.

| Method | Outer iterations | Final objective | Fixed-step prox residual | Feasibility $\|X^\top X-I\|_F$ | Sparsity | Time, median of 3 (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| C++ IRPG (first-order) | 552 | -38.814831802778059 | 1.2044851e-6 | 1.87e-15 | 0.471 | 0.22833 |
| C++ RPN-CG (second-order) | 172 | -38.814831798422489 | 1.8600327e-8 | 2.46e-15 | 0.471 | 0.19206 |
| MATLAB RPN-CG (second-order) | 172 | -38.814831798422503 | 1.8600339e-8 | 2.36e-15 | 0.471 | 0.26977 |

| Method | $f$ | $g$ | Gradient | Hessian-vector | Prox | Prox Jacobian | Retraction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| C++ IRPG | 815 | 815 | 562 | 0 | 1014 | 4127 | 814 |
| C++ RPN-CG | 189 | 821 | 173 | 632 | 558 | 1473 | 188 |
| MATLAB RPN-CG | 189 | 821 | 173 | 632 | 730 | 1473 | 188 |

C++ and MATLAB RPN-CG agree on iteration count and objective to about $1.4\times10^{-14}$; their Prox counts differ by 172 (one per outer iteration). This agreement on aggregate results does **not** establish step-by-step equality. IRPG has a different native stopping rule, and the fixed-step residual is a post-run diagnostic. C++ ran under WSL Kali with `g++ -O2`, system BLAS/LAPACK and single-thread BLAS settings; MATLAB ran on Windows R2024b with single-thread MKL. Timing boundaries and runtimes differ, so the time medians are descriptive measurements, **not a cross-language speedup claim**. Earlier report tables showing 147 C++ RPN-CG iterations describe the pre-fix implementation and should not be combined with these results.

Sources: `ROPTLIB/benchmark-build/cpp_results.csv` (current run) and `report/results/2026-12-21-local/matlab_results_local.csv` (MATLAB local rerun). Reproduce the C++ run from WSL with `cd /mnt/d/Temp/Computational-mathematics/ROPTLIB && bash benchmark.sh`.
