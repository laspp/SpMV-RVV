#!/bin/bash

# Run the spmv_x86
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/dwt_512.mtx vELL 32 32 1 1
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/dwt_512.mtx ELL 16 16 1 1
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/test.mtx  vELL 2 2 1 1
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/dia4.mtx vDIA 8 8 1 1
spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/matrix_128k_mm_upper.mtx vCSR 32 32 1 0

#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/test.mtx vCSR 2 2 1 1  
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/test.mtx  CSR 2 2 1 


#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/dwt_512.mtx CSR 16 16 1 1 > spmv_x86.log
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/dwt_512.mtx vCSR 16 16 1 1 > spmv_rvv.log
