#!/bin/bash
DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
# Run the spmv_rvv
$DIR/spmv_rvv $DIR/../data/denormal.mtx ALL $1 $1 100 0
#$DIR/spmv_rvv $DIR/../data/test.mtx COO $1 $1 1 1 > orangepi_output.txt
#$DIR/spmv_x86 $DIR/../data/dwt_512.mtx ECSR 0 16 16 > $DIR/x86_output.out