#Build dir
#Great work !! You have successfully compiled the code.
BUILD_DIR = ../build
# ARM 64-bit with SVE on grace hopper node on FRIDA cluster
CCarm = gcc
ARCH = armv8-a+sve #SVE support	
CFLAGSarm = -Wall -Wextra -O1 -std=gnu99 -Drvv -march=$(ARCH) -DIFDEBUG=1
CFLAGSarm += -fno-tree-vectorize
TARGET_ARM64 = $(BUILD_DIR)/spmv_arm
LDFLAGS =

# x86
CCx86 = gcc
CFLAGSx86 = -Wall -Wextra -g -std=gnu99
TARGET_X86 = $(BUILD_DIR)/spmv_x86

SRCS = $(wildcard *.c)
OBJS_ARM64 = $(SRCS:.c=.arm.o)
OBJS_x86 = $(SRCS:.c=.x86.o)


.PHONY: all clean

arm64: $(TARGET_ARM64)
x86: $(TARGET_X86)

all: $(TARGET_x86) $(TARGET_ARM64)

$(TARGET_X86): $(OBJS_x86)
	$(CCx86) $(LDFLAGS) $^ -o $@

$(TARGET_ARM64): $(OBJS_ARM64)
	$(CCarm) $(LDFLAGS) $^ -o $@


%.arm.o: %.c
	$(CCarm)  $(CFLAGSarm) -c $< -o $@

%.x86.o: %.c
	$(CCx86) $(CFLAGSx86) -c $< -o $@

clean:
	rm -f $(OBJS_x86) $(OBJS_ARM64) $(TARGET_X86) $(TARGET_ARM64)
