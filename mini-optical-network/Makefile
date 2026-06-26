CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -g
INCLUDES = -Iinclude
LDFLAGS = -lm

SRC = $(wildcard src/*.c)
OBJ = $(SRC:.c=.o)
HDR = $(wildcard include/*.h)

.PHONY: all clean test examples

all: libopticalnet.a

libopticalnet.a: $(OBJ)
	ar rcs $@ $^

src/%.o: src/%.c $(HDR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

test: tests/test_core.c libopticalnet.a
	$(CC) $(CFLAGS) $(INCLUDES) $< -L. -lopticalnet $(LDFLAGS) -o test_core
	./test_core

examples: example_network example_pon

example_network: examples/example_network.c libopticalnet.a
	$(CC) $(CFLAGS) $(INCLUDES) $< -L. -lopticalnet $(LDFLAGS) -o example_network
	./example_network

example_pon: examples/example_pon.c libopticalnet.a
	$(CC) $(CFLAGS) $(INCLUDES) $< -L. -lopticalnet $(LDFLAGS) -o example_pon
	./example_pon

clean:
	rm -f src/*.o test_core example_network example_pon libopticalnet.a

check: test
	@echo "All checks passed"
