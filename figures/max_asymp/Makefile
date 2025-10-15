CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

max_asymp: max_asymp.c
	$(CC) $(CFLAGS) max_asymp.c -o max_asymp $(LIBS) -lm

run: 
	./max_asymp
	gnuplot err.gnu
clean:
	rm -f max_asymp
	rm -f *.dat
	rm -f *.png
	rm -f *.tex
	rm -f *.eps

.PHONY: clean
