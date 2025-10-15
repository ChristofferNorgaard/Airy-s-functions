# Plot for Ai function errors
# set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
# set terminal epslatex size 14cm,10cm
if(ARG1 eq "png") {
    set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
    set output 'zeros.png'
}
else {
    set terminal epslatex size 14cm,10cm
    set output 'zeros.tex'
}
set datafile separator ","

set title 'Absolutna napaka vrste za določanje ničel Airyjevih funkcij' font 'Verdana,14'
set xlabel 'zaporedna ničla'
set ylabel 'Napaka' 
set logscale y
set grid

set key on
set key outside below

plot 'zeros.dat' using ($1):(abs($2 - $4)) with points title 'ničle Ai(x)',\
     'zeros.dat' using ($1):(abs($3 - $5)) with points title 'ničle Bi(x)'

