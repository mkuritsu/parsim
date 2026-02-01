CC := gcc
CFLAGS := -O2 -Wall -DNDEBUG
CFLAGS_DEBUG := -O2 -Wall -g -DDEBUG

parsim: parsim.o
	$(CC) $(CFLAGS) -o $@ $^ -fopenmp -lm

parsim.o: parsim.c
	$(CC) $(CFLAGS) -c $^ -fopenmp -lm

.PHONY: debug
debug:
	$(CC) $(CFLAGS_DEBUG) -o parsim-debug parsim.c -fopenmp -lm

.PHONY: debug-prints
debug-prints:
	$(CC) $(CFLAGS) -DDEBUG -o parsim-debug-prints parsim.c -fopenmp -lm

.PHONY: clean
clean:
	rm -f parsim.o
	rm -f parsim
	rm -f parsim-debug
