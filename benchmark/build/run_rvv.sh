#!/bin/bash

# Run the spmv_x86
spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/test.mtx vCSR 1 2 2
spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk spmv_rvv ../data/test.mtx CSR 1 2 2
