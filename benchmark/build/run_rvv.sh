#!/bin/bash

# Run the spmv_x86
spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/dwt_512.mtx CSR 0 16 16
#spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/test.mtx ELL 1 2 2
