#!/bin/bash
DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
# Run the spmv_x86
$DIR/spmv_x86 $DIR/../data/dwt_512.mtx SCALAR 64 64 1 0
#$DIR/spmv_x86 $DIR/../data/dwt_512.mtx ECSR 0 16 16 > $DIR/x86_output.out