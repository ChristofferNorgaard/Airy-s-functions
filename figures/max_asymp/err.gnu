# Plot for Ai function errors

if(ARG1 eq "png") {
    set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
    set output 'max_asymp.png'
}
else {
    set terminal epslatex size 14cm,10cm 
    set output 'max_asymp.tex'
}
# set terminal epslatex size 14cm,10cm 
set datafile separator ","

set title 'Primerjava napake asimptotske vrste glede na število členov' font 'Verdana,14'
set xlabel 'število členov'
set ylabel 'Absolutna napaka' 
set logscale y
set grid

set key on
set key outside below

plot 'err10.dat' using 1:2 with points title 'x=-10', \
     'err20.dat' using 1:2 with points title 'x=-20'
