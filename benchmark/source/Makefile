#Build dir
BUILD_DIR = ../build
# RISC-V 64-bit
#RVV_PATH=/home/epac/Desktop/epac1.5-workshop/etc_tools/etc_tools-master/software/compiler/llvm-EPI-0.7-development-toolchain-cross/bin
RVV_PATH=/home/epac/Desktop/rvv_compiler_0.7.1/rv0.7.1_compiler/bin
CCrisc = $(RVV_PATH)/riscv64-unknown-linux-gnu-gcc
ARCH = rv64gcv0p7
#ARCH = rv64gcv
#CFLAGSrisc = -Wall -Wextra -O3 -std=gnu99 -Drvv -march=$(ARCH) -DIFDEBUG=1
CFLAGSrisc = -Wall -Wextra -O0 -Drvv -march=$(ARCH) -DIFDEBUG=1

TARGET_RVV = $(BUILD_DIR)/spmv_rvv
LDFLAGS =


# x86
CCx86 = gcc
CFLAGSx86 = -Wall -Wextra -g -std=gnu99
TARGET_X86 = $(BUILD_DIR)/spmv_x86

SRCS = $(wildcard *.c)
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