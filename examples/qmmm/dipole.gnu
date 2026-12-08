# Dipole of the QM water in the box and in vacuum along the run:
# grep -E '^ +[0-9]+ +[0-9.]+ ' run1ps.log > dipole.dat; gnuplot dipole.gnu
set terminal pngcairo size 2400,1500 enhanced font 'Helvetica,30'
set output 'dipole.png'

set xrange[0:1]
set yrange[1.9:3.3]
set xlabel "Time (ps)" offset 0, -0.6
set ylabel "Dipole of the QM water (D)" offset -1.5, 0
set grid
set key top left

set style line 1 lt 1 lc rgb "blue"
set style line 2 lt 1 lc rgb "orange"

plot 'dipole.dat' u 2:10 w l ls 1 linewidth 5.0 title "in AMOEBA water (QM/MM)", \
     'dipole.dat' u 2:11 w l ls 2 linewidth 5.0 title "in vacuum, same geometry"
set output
