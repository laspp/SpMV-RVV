#!/bin/bash


#something is wrong with the output file, it is not being created
./spmv_arm ../data/dwt_512.mtx ELL  1 2 2 
./spmv_arm ../data/dwt_512.mtx vELL 1 2 2 
