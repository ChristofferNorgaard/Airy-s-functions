CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

bisection: bisection.c
	$(CC) $(CFLAGS) bisection.c -o bisection $(LIBS) -lm

run: 
	./bisection
	gnuplot err.gnu
clean:
	rm -f bisection
	rm -f *.dat
	rm -f *.png
	rm -f *.tex
	rm -f *.eps

.PHONY: clean
