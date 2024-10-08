#!/bin/bash


#something is wrong with the output file, it is not being created
./spmv_arm ../data/test.mtx CSR  1 2 2 > arm_output.txt
./spmv_arm ../data/test.mtx vCSR 1 2 2 > arm_output.txt
