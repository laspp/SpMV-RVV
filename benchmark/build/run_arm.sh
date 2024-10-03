#!/bin/bash

# Run the arm version 

#something is wrong with the output file, it is not being created
./spmv_arm ../data/dwt_512.mtx ELL 0 2 2 > arm_output.txt
./spmv_arm ../data/dwt_512.mtx VELL 0 2 2 > arm_output.txt
