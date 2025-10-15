CC = gcc -g
CFLAGS = $(shell pkg-config --cflags flint)
LIBS = $(shell pkg-config --libs flint)

mac_num: mac_num.c
	$(CC) $(CFLAGS) mac_num.c -o mac_num $(LIBS) -lm

run: 
	./mac_num
	gnuplot err.gnu
clean:
	rm -f mac_num
	rm -f *.dat
	rm -f *.png

.PHONY: clean
