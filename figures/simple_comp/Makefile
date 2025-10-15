CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

simple: simple.c
	$(CC) $(CFLAGS) simple.c -o simple $(LIBS) -lm

run: 
	./simple
	gnuplot err.gnu
clean:
	rm -f simple
	rm -f *.dat
	rm -f *.png

.PHONY: clean
