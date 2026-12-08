set encoding iso_8859_1

set terminal pngcairo size 2400,1500 enhanced font 'Helvetica,30'
set output 'Time_distance.png'

set key spacing 2.0
set key top left box
set key width 5
set xrange[0:2000]
set yrange[0:25]
set ylabel "COM displacement along n (\305)" offset -1.5, 0
set xlabel'Time (ps)' offset 0, -0.6
set grid
set xlabel font "Helvetica,30"
set ylabel font "Helvetica,30"
set xtics font "Helvetica,30"
set ytics font "Helvetica,30"

set style line 1 lt 1 lc rgb "red" 
set style line 2 lt 1 lc rgb "green" 

f(x) = 0.01*x 
xCOM = -7.879
yCOM = 5.403
zCOM = 1.177
xdir = -0.628
ydir = 0.717
zdir = -0.302
plot 'SMD_output.dat' u 2:(xdir*($3-xCOM)+ydir*($4-yCOM)+zdir*($5-zCOM)) w l ls 1 linewidth 5.0 title 'COM of the benzene', \
     f(x) w l ls 2 linewidth 5.0 title 'Dummy point'
set output


