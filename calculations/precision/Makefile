CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

definition: definition.c
	$(CC) $(CFLAGS) definition.c -o definition $(LIBS) -lm

singular: singular.c
	$(CC) $(CFLAGS) singular.c -o singular $(LIBS) -lm

case: case.c
	$(CC) $(CFLAGS) case.c -o case $(LIBS) -lm

clean:
	rm -f definition
	rm -f singular
	rm -f case

.PHONY: clean
