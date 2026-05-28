CC = gcc
CFLAGS = -O2 -Wall -Wextra -std=c99 -D_GNU_SOURCE
LDFLAGS = -lm

all: test_basic test_chords

test_basic: test_basic.c conservation_spectral.h
	$(CC) $(CFLAGS) -DCS_IMPLEMENTATION -o test_basic test_basic.c $(LDFLAGS)

test_chords: test_chords.c conservation_spectral.h
	$(CC) $(CFLAGS) -DCS_IMPLEMENTATION -o test_chords test_chords.c $(LDFLAGS)

test: test_basic test_chords
	@echo ""
	@echo "=== Running test_basic ==="
	./test_basic
	@echo ""
	@echo "=== Running test_chords ==="
	./test_chords

clean:
	rm -f test_basic test_chords

.PHONY: all test clean
