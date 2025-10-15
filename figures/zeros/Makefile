CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

zeros: zeros.c
	$(CC) $(CFLAGS) zeros.c -o zeros $(LIBS) -lm

run: 
	./zeros
	gnuplot err.gnu
clean:
	rm -f zeros
	rm -f *.dat
	rm -f *.png
	rm -f *.tex
	rm -f *.eps

.PHONY: clean
