CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

optim: optim.c
	$(CC) $(CFLAGS) optim.c -o optim $(LIBS) -lm

run: 
	./optim
	gnuplot err.gnu
clean:
	rm -f optim
	rm -f *.dat
	rm -f *.png
	rm -f *.tex
	rm -f *.eps

.PHONY: clean
