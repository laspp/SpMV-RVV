ROOT_DIR=../
ARCH=rv64imacv
PROG=program.out 
TILE=$ROOT_DIR/tiles/comp_tile_0.cs
ORIG_TILE=$ROOT_DIR/tiles/orig_tile_0.csv
COMP_TILE=$ROOT_DIR/tiles/comp_tile_0.csv
BIT_VECTOR=$ROOT_DIR/tiles/bitvector_0.csv
PROGRAM=./program.out



spike --isa=$ARCH pk $PROGRAM $ORIG_TILE $COMP_TILE $BIT_VECTOR