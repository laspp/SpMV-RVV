CC = gcc
#CC = riscv64-unknown-elf-gcc 
CFLAGS = -Wall -Wextra
ROOT_DIR = ./
BUILD_DIR = ${ROOT_DIR}/build
MYLIB_H = ${ROOT_DIR}/inc/spmv_lib.h
MYLIB_C	= ${ROOT_DIR}/src/spmv_lib.c
#MAIN_FUN = ${ROOT_DIR}/test/test_lib.c
MAIN_FUN = ${ROOT_DIR}/test/compare_matv_prod.c

all: $(BUILD_DIR)/libspmvlib.so $(BUILD_DIR)/main.out

$(BUILD_DIR)/libspmvlib.so: $(BUILD_DIR)/spmvlib.o
	$(CC) -shared -o $@ $<

$(BUILD_DIR)/spmvlib.o: ${MYLIB_C} ${MYLIB_H}
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/main.out: ${MAIN_FUN} $(BUILD_DIR)/libspmvlib.so
	ls ${BUILD_DIR}
	$(CC) $(CFLAGS) $< -L${BUILD_DIR} -lspmvlib -o $@ 

clean:
	rm -f $(BUILD_DIR)/*.o $(BUILD_DIR)/*.so $(BUILD_DIR)/main.out