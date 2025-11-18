#!/bin/bash
DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
# Check if the folder path argument is provided
DATA_FOLDER=$DIR/../../benchmark_v2
# Check if the folder exists
if [ ! -d "$DATA_FOLDER" ]; then
    echo "Error: '$DATA_FOLDER' is not a directory."
    exit 1
fi
# Loop through all .mtx files in subdirectories of the given folder
for BLOCK_SIZE in 4 8 16 32; do #FLOAT
#for BLOCK_SIZE in 2 4 8; do       #DOUBLE
    echo "------BLOCK SIZE: $BLOCK_SIZE------"
    echo
    find "$DATA_FOLDER" -maxdepth 2 -type f -name "*.mtx" | while read -r file; do
        echo $file
        $DIR/spmv_rvv "$file" ALL $BLOCK_SIZE $BLOCK_SIZE 10 0
    done
done
