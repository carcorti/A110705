# Makefile for prp42 -- PRP verification of the 84318-digit candidate
#
# Targets:
#   make            build optimized binary
#   make run        build + run on the default candidate (E=42158, 32 MR rounds)
#   make clean      remove artifacts
#
# Carlo's standard: the build log must be 100% clean (no warning is tolerated).

CC      := gcc
CSTD    := -std=c17
WARN    := -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wcast-qual \
           -Wstrict-prototypes -Wmissing-prototypes
OPT     := -O3 -march=native -funroll-loops
OMP     := -fopenmp
CFLAGS  := $(CSTD) $(WARN) $(OPT) $(OMP)
LDFLAGS := $(OMP)
LDLIBS  := -lgmp

TARGET  := prp42
SRC     := prp42.c

.PHONY: all run clean

all: $(TARGET)

$(TARGET): $(SRC)
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS) $(LDLIBS)

run: $(TARGET)
	OMP_NUM_THREADS=$${OMP_NUM_THREADS:-16} ./$(TARGET)

clean:
	rm -f $(TARGET)
