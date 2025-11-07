#!/bin/bash
#module load sdv_trace
#module load llvm/EPI-0.7-development

DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
# Run the spmv_rvv


$DIR/spmv_rvv $DIR/../data/matrix_128k_full.mtx ALL $1 $1 10 0
