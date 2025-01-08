#!/bin/bash

# Run the spmv_x86
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/dwt_512.mtx vELL 1 16 16 > spmv_rvv.log
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/dwt_512.mtx vCSR 1 16 16

#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/test.mtx vCSR 1 2 2  
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/test.mtx  CSR 1 2 2 


spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk ../build/spmv_rvv ../data/dwt_512.mtx CSR 1 16 16 > spmv_x86.log
spike --isa=rv64gcv --varch=vlen:4096,elen:64  pk ../build/spmv_rvv ../data/dwt_512.mtx vCSR 1 16 16 > spmv_rvv.log
