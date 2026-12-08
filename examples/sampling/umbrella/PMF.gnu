set encoding iso_8859_1

set terminal pngcairo size 2400,1500 enhanced font 'Helvetica,30'
set output 'PMF.png'

set xrange[2.2:5.2]
set yrange[-0.5:6.5]
set ylabel "PMF (kcal/mol)" offset -1.5, 0
set xlabel "N-O distance d (\305)" offset 0, -0.6
set grid
set xlabel font "Helvetica,30"
set ylabel font "Helvetica,30"
set xtics font "Helvetica,30"
set ytics font "Helvetica,30"

set style line 1 lt 1 lc rgb "blue"

plot 'pmf' w l ls 1 linewidth 5.0 notitle
set output
