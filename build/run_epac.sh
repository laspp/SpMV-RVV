#!/bin/bash
#module load sdv_trace
#module load llvm/EPI-0.7-development

DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
# Run the spmv_rvv
$DIR/spmv_rvv $DIR/../data/denormal.mtx VECTOR $1 $1 1 0
