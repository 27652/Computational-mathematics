#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p benchmark-build
sources=(Manifolds/Element.cpp Manifolds/Manifold.cpp Manifolds/Stiefel.cpp Manifolds/SphereTx.cpp Manifolds/SmartSpace.cpp Others/BlasLapackCppWrapper.cpp Others/ForDebug.cpp Others/randgen.cpp Others/Timer.cpp Others/SparseMatrix.cpp Others/SparseBLAS/nist_spblas.cpp Problems/Problem.cpp Problems/StieSPCA.cpp Problems/SphereTxRQ.cpp Solvers/Solvers.cpp Solvers/SolversSM.cpp Solvers/SolversNSM.cpp Solvers/SolversSMTR.cpp Solvers/RTRNewton.cpp Solvers/RPNCG.cpp Solvers/SolversNSMPGLS.cpp Solvers/IRPG.cpp Solvers/IARPG.cpp test/BenchmarkRPNCG.cpp)
flags=(-std=c++11 -O2 -MMD -MP -include cstring -I. -IManifolds -IOthers -IProblems -ISolvers -Itest -Icwrapper -Icwrapper/blas -Icwrapper/lapack)
objects=()
for src in "${sources[@]}"; do
 obj="benchmark-build/${src//\//_}.o"
 dep="${obj%.o}.d"
 rebuild=false
 if [[ ! -f "$obj" || ! -f "$dep" || "$src" -nt "$obj" || "$0" -nt "$obj" ]]; then
   rebuild=true
 else
   # -MMD dependency files contain only project headers (no paths with spaces).
   for header in $(sed -e ':a' -e '/\\$/N; s/\\\n/ /; ta' "$dep" | head -n 1 | cut -d: -f2-); do
     if [[ ! -f "$header" || "$header" -nt "$obj" ]]; then rebuild=true; break; fi
   done
 fi
 if "$rebuild"; then
    g++ "${flags[@]}" -w -c "$src" -o "$obj"
 fi
 objects+=("$obj")
done
g++ "${objects[@]}" -Wl,-l:liblapack.so.3 -Wl,-l:libblas.so.3 -o benchmark-build/benchmark
cd benchmark-build
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./benchmark
