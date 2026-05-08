#!/usr/bin/env bash
# 用法: ./run.sh [nProc]
#   nProc  MPI 进程数，默认 1

nProc=${1:-1}

export STDLIB=/home/xiasy/codes/symPIC/SymPIC_PSCMC-my/stdlib.scm
export OMP_NUM_THREADS=1

mpirun -n "$nProc" ../../../sympic test.ss > run.log
