#!/bin/bash

# Run the spmv_x86
#./spmv_x86 ../data/test2.mtx CSR 1 3 3
./spmv_x86 ../data/dwt_512.mtx ECSR 0 16 16 > x86_output.txt