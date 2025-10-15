# Plot for Ai function errors
# set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
# set terminal epslatex size 14cm,10cm
if(ARG1 eq "png") {
    set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
    set output 'zeros_bis.png'
}
else {
    set terminal epslatex size 14cm,10cm
    set output 'zeros_bis.tex'
}
set datafile separator ","

set title 'Absolutna napaka z bisekcijo izboljšane vrste za določanje ničel Airyjevih funkcij' font 'Verdana,14'
set xlabel 'zaporedna ničla'
set ylabel 'Napaka' 
set logscale y
set grid

set key on
set key outside below

plot 'zeros_bis.dat' using 1:2 with points title 'ničle Ai(x)',\
     'zeros_bis.dat' using 1:3 with points title 'ničle Bi(x)'

