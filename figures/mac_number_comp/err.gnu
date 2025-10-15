# Plot for Ai function errors
# set terminal epslatex size 14cm,10cm
set terminal epslatex size 25cm,10cm 
#set terminal pngcairo size 1600,600 enhanced font 'Verdana,10'
set output 'mac_num_.tex'
set multiplot layout 1,2 rowsfirst
set datafile separator ","

# Magma palette
set style line  1 lt 1 lw 2 lc rgb '#000004' # black
set style line  2 lt 1 lw 2 lc rgb '#1c1044' # dark blue
set style line  3 lt 1 lw 2 lc rgb '#4f127b' # dark purple
set style line  4 lt 1 lw 2 lc rgb '#812581' # purple
set style line  5 lt 1 lw 2 lc rgb '#b5367a' # magenta
set style line  6 lt 1 lw 2 lc rgb '#e55964' # light red
set style line  7 lt 1 lw 2 lc rgb '#fb8761' # orange
set style line  8 lt 1 lw 2 lc rgb '#fec287' # light orange
set style line  9 lt 1 lw 2 lc rgb '#fbfdbf' # light yellow

set title 'Airyjeva funkcija Ai: Primerjava napak različno dolgih vrst' font 'Verdana,14'
set xlabel 'x'
set ylabel 'Absolutna napaka' 
set logscale y
set grid

set key off
plot 'err.dat' using 1:2 with lines ls 3 title 'Maclaurinova vrsta 50 členov', \
     'err.dat' using 1:3 with lines ls 5 title 'Maclaurinova vrsta 100 členov', \
     'err.dat' using 1:4 with lines ls 6 title 'Maclaurinova vrsta 200 članоv', \
     'err.dat' using 1:5 with lines ls 7 title 'Maclaurinova vrsta 1000 členov', \
     'err.dat' using 1:6 with lines ls 1 title 'Asimptotska vrsta'

# Plot for Bi function errors
set title 'Airyjeva funkcija Bi: Primerjava napak različno dolgih vrst' font 'Verdana,14'

set key on

set key right 
plot 'err.dat' using 1:7 with lines ls 3 title 'Maclaurinova vrsta 50 členov', \
     'err.dat' using 1:8 with lines ls 5 title 'Maclaurinova vrsta 100 členov', \
     'err.dat' using 1:9 with lines ls 6 title 'Maclaurinova vrsta 200 členov', \
     'err.dat' using 1:10 with lines ls 7 title 'Maclaurinova vrsta 1000 členov', \
     'err.dat' using 1:11 with lines ls 1 title 'Asimptotska vrsta'

