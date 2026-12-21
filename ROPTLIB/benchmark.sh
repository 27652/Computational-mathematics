#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p benchmark-build
sources=(Manifolds/Element.cpp Manifolds/Manifold.cpp Manifolds/Stiefel.cpp Manifolds/SphereTx.cpp Manifolds/SmartSpace.cpp Others/BlasLapackCppWrapper.cpp Others/ForDebug.cpp Others/randgen.cpp Others/Timer.cpp Others/SparseMatrix.cpp Others/SparseBLAS/nist_spblas.cpp Problems/Problem.cpp Problems/StieSPCA.cpp Problems/SphereTxRQ.cpp Solvers/Solvers.cpp Solvers/SolversSM.cpp Solvers/SolversNSM.cpp Solvers/SolversSMTR.cpp Solvers/RTRNewton.cpp Solvers/RPNCG.cpp Solvers/SolversNSMPGLS.cpp Solvers/IRPG.cpp Solvers/IARPG.cpp test/BenchmarkRPNCG.cpp)
flags=(-std=c++11 -O2 -include cstring -I. -IManifolds -IOthers -IProblems -ISolvers -Itest -Icwrapper -Icwrapper/blas -Icwrapper/lapack)
for src in "${sources[@]}"; do
 obj="benchmark-build/${src//\//_}.o"
 if [[ ! -f "$obj" || "$src" -nt "$obj" ]]; then
   g++ "${flags[@]}" -w -c "$src" -o "$obj"
 fi
done
g++ benchmark-build/*.o -Wl,-l:liblapack.so.3 -Wl,-l:libblas.so.3 -o benchmark-build/benchmark
cd benchmark-build
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ./benchmark
