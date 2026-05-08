RUNTIME   := CUDA
PREFIX    := cuda_
FILEEXT   := cu
D_FILEEXT   := cu
D_CC      := echo
H_CC      := nvcc -arch=sm_75
CC        := nvcc -arch=sm_75
D_CFLAGS    := 
H_CFLAGS    := -O3 -c -I/usr/local/cuda/include

