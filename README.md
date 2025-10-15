# Airy's functions

The repository contains the implementations of Airy's functions using the stitching of Maclaurin and asymptotic series. The code was part of a report made for the course "Mafijski praktikum" at FMF. 

The code uses `FLINT` (see https://flintlib.org/) library. To compile the programs you will have to install it, the provided `flake.nix` works for development using `nix` package manager. 

Most of the code is organized in 2 folders - calculations perform simple calculations that do not output graphs, while figures contain code that produces data and figures. Figures are made using `gnuplot`. 

`defintions.c` is just an example how the functions are implemented. 
