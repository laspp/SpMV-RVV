
#CC = gcc
CC = riscv64-unknown-elf-gcc 
CFLAGS = -Wall -Wextra
ROOT_DIR = # define
BUILD_DIR = ${ROOT_DIR}/build

MYLIB_H = ${ROOT_DIR}/inc/spmv_lib.h
MYLIB_C	= ${ROOT_DIR}/src/spmv_lib.c

MYKER_H = ${ROOT_DIR}/inc/kernel_rvv.h
MYKER_C	= ${ROOT_DIR}/src/kernel_rvv.c
#MAIN_FUN = ${ROOT_DIR}/test/test_lib.c
MAIN_FUN = ${ROOT_DIR}/test/compare_matv_prod.c
ARCH = rv64imacv
all: mylib.o program.out

program.out: $(MAIN_FUN) ./mylib.o ./mykernel.o
	$(CC) $(CFLAGS) -o program.out $(MAIN_FUN) mylib.o ./mykernel.o -march=$(ARCH)

mylib.o: ${MYLIB_C} ${MYLIB_H}
	$(CC) $(CFLAGS) -c ${MYLIB_C} -o mylib.o -march=$(ARCH)

mykernel.o: ${MYKER_C} ${MYKER_H}
	$(CC) $(CFLAGS) -c ${MYKER_C} -o mykernel.o -march=$(ARCH)



clean:
	rm -f program.out mylib.o mykernel.o