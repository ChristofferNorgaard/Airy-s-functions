if(ARG1 eq "png") {
    set terminal pngcairo size 1600,1200 enhanced font 'Verdana,10'
    set output 'optim.png'
}
else {
    set terminal epslatex size 14cm,10cm
    set output 'optim.tex'
}

set datafile separator ","

set title 'Število členov asimptotske vrste do minimalne napake' font 'Verdana,14'
set xlabel 'x'
set ylabel 'število členov' 
set grid

set key on

plot 'err.dat' using 1:2 with lines title "Najmanjši člen", \
     'err.dat' using 1:3 with lines title "Najmanjša napaka Ai", \
     'err.dat' using 1:4 with lines title "Najmanjša napaka Bi"
