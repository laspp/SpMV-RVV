#!/bin/bash
DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
# Run the spmv_x86
#$DIR/spmv_x86 $DIR/../data/pwtk.mtx SCALAR 64 64 5 0
#$DIR/spmv_x86 $DIR/../data/dwt_512.mtx ECSR 0 16 16 > $DIR/x86_output.out
# Run the spmv_rvv
$DIR/spmv_x86 $DIR/../data/matrix_128k_full.mtx COO $1 $1 10 0
