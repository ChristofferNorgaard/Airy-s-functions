CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

reference: reference.c
	$(CC) $(CFLAGS) reference.c -o reference $(LIBS) -lm

run: 
	./reference
	gnuplot err.gnu
clean:
	rm -f reference
	rm -f *.dat
	rm -f *.png
	rm -f *.tex
	rm -f *.eps

.PHONY: clean
