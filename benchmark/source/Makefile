CC = riscv64-unknown-elf-gcc 
ARCH = rv64imacv
CFLAGS = -Wall -Wextra -O3 -std=gnu99 -march=$(ARCH) -DIFDEBUG=1
LDFLAGS =

SRCS = $(wildcard *.c)
OBJS = $(SRCS:.c=.o)
TARGET = spmv

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(LDFLAGS) $^ -o $@

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET)