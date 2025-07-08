#!/bin/bash
DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
# Run the spmv_rvv
spike --varch=vlen:4096,elen:64 --isa=rv64gcv pk $DIR/spmv_rvv $DIR/../data/dwt_512.mtx vCSRMG $1 $1 10 1
