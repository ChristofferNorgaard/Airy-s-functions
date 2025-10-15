CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

extended: extended.c
	$(CC) $(CFLAGS) extended.c -o extended $(LIBS) -lm

run: 
	./extended
	gnuplot err.gnu
clean:
	rm -f extended
	rm -f *.dat
	rm -f *.png

.PHONY: clean
