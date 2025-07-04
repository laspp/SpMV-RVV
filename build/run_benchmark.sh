#!/bin/bash
DIR=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
# Check if the folder path argument is provided
DATA_FOLDER=$DIR/../data/
# Check if the folder exists
if [ ! -d "$DATA_FOLDER" ]; then
    echo "Error: '$DATA_FOLDER' is not a directory."
    exit 1
fi

# Loop through all .mtx files in subdirectories of the given folder
find "$DATA_FOLDER" -maxdepth 1 -type f -name "*.mtx" | while read -r file; do
    $DIR/spmv_x86 "$file" COO 64 64 1 0
done
