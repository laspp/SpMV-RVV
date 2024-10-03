#!/bin/bash

# Run the arm version 


./spmv_arm ../data/dwt_512.mtx ELL 0 2 2 > arm_output.txt
./spmv_arm ../data/dwt_512.mtx VELL 0 2 2 > arm_output.txt