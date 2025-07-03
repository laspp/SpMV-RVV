#!/bin/bash

# Run the spmv_x86
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/dwt_512.mtx vELL 1 32 32
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/dwt_512.mtx ELL 1 16 16
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/test.mtx  vELL 1 2 2 
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/dia4.mtx vDIA 1 8 8
spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/matrix_128k_mm_upper.mtx vCSR 0 32 32

#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/test.mtx vCSR 1 2 2  
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/test.mtx  CSR 1 2 2 


#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/dwt_512.mtx CSR 1 16 16 > spmv_x86.log
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/dwt_512.mtx vCSR 1 16 16 > spmv_rvv.log
