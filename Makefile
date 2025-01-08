#Build dir
BUILD_DIR = ./build
#Source dir
SRC_DIR = ./src
# RISC-V 64-bit
CCrisc = riscv64-unknown-elf-gcc 
#ARCH = rv64imacv
ARCH = rv64gcv
# Drvv=1 enables compilation of the RVV version of the code
# DDEBUG=1 enables debug prints 
CFLAGSrisc = -Wall -Wextra -O3 -std=gnu99 -Drvv=1 -DDEBUG=1 -march=$(ARCH)
TARGET_RVV = $(BUILD_DIR)/spmv_rvv
LDFLAGS =

# x86
CCx86 = gcc
CFLAGSx86 = -Wall -Wextra -g -std=gnu99
TARGET_X86 = $(BUILD_DIR)/spmv_x86

SRCS = $(wildcard $(SRC_DIR)/*.c)
OBJS_RISCV64 = $(SRCS:.c=.risc.o)
OBJS_x86 = $(SRCS:.c=.x86.o)


.PHONY: all clean

riscv64: $(TARGET_RVV)
x86: $(TARGET_X86)

all: $(TARGET_x86) $(TARGET_RVV)

$(TARGET_X86): $(OBJS_x86)
	$(CCx86) $(LDFLAGS) $^ -o $@

$(TARGET_RVV): $(OBJS_RISCV64)
	$(CCrisc) $(LDFLAGS) $^ -o $@


%.risc.o: %.c
	$(CCrisc)  $(CFLAGSrisc) -c $< -o $@

%.x86.o: %.c
	$(CCx86) $(CFLAGSx86) -c $< -o $@

clean:
	rm -f $(OBJS_x86) $(OBJS_RISCV64) $(TARGET_X86) $(TARGET_RVV)