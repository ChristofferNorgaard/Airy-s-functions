CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

n_of_asymp_el: n_of_asymp_el.c
	$(CC) $(CFLAGS) n_of_asymp_el.c -o n_of_asymp_el $(LIBS) -lm

run: 
	./n_of_asymp_el
	gnuplot err.gnu
clean:
	rm -f n_of_asymp_el
	rm -f *.dat
	rm -f *.png
	rm -f *.tex
	rm -f *.eps

.PHONY: clean
