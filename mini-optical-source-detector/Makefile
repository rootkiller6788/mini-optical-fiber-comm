# Makefile for mini-optical-source-detector
# Optical Source & Detector Physics Library
# Reference: Agrawal (2021), Coldren et al. (2012), Keiser (2021)
CC      := gcc
CFLAGS  := -Wall -Wextra -std=c11 -O2 -I./include
LDFLAGS := -lm

SRC_FILES := $(wildcard src/*.c)
OBJ_FILES := $(SRC_FILES:.c=.o)
TEST_SRC  := tests/test_optical_source_detector.c
TEST_BIN  := test_optical_source_detector

.PHONY: all test clean

all: $(OBJ_FILES)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJ_FILES) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ_FILES) -o $(TEST_BIN) $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

clean:
	rm -f src/*.o $(TEST_BIN)
