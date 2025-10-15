CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

time: time.c
	$(CC) $(CFLAGS) time.c -o time $(LIBS) -lm

run: 
	./time
	gnuplot err.gnu
clean:
	rm -f time
	rm -f *.dat
	rm -f *.png
	rm -f *.tex
	rm -f *.eps

.PHONY: clean
