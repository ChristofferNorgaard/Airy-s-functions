# Plot for Ai function errors
# set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
# set terminal epslatex size 14cm,10cm
set terminal epslatex size 14cm,10cm 
set output 'n_of_asymp.tex'
set datafile separator ","

set title 'Število členov asimptotske vrste do minimalne napake' font 'Verdana,14'
set xlabel 'x'
set ylabel 'število členov' 
set grid

set key off

plot 'err.dat' using 1:2 with lines
