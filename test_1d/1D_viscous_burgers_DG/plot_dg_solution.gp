reset

set terminal pdfcairo enhanced color font "Times New Roman,14" size 7in,5in
set output 'dg_solver_single_plot.pdf'

set border lw 2

set lmargin 12
set bmargin 5
set rmargin 5
set tmargin 2

set grid

set xlabel "Position {/Times-New-Roman:Italic x}" font "Times New Roman,25" offset 0, -0.8
set ylabel "Solution {/Times-New-Roman:Italic u}" font "Times New Roman,25" offset -2.5, 0

set xrange [0.0:1.0]
set yrange [-1.1:1.1]

set tics font "Times New Roman,22"

set key top right
#set key top left
set key box lw 1
set key spacing 1.2
set key samplen 2
#set key at graph 0.7, graph 0.25
set key font "Times New Roman,20"

set style line 1 lc rgb "#005AFF" lw 3

# 修正1: 改行せず1行にまとめるか、行末に \ をつける
set style line 10 lc rgb "black" lw 1.5 pt 6 ps 0.8

set title "DG Solution at Shock Formation" font "Times New Roman,22"

# 修正2: rgb の前に lc を追加し、行末の \ を確認
plot \
    'list/unifp3_re500/initial/output_initial_N50_p3.dat' using 1:2 with lines lw 5 title 'Initial Condition' ,\
    'list/unifp3_re500/1quarter/output_1quarter_N50_p3.dat' using 1:2 with lines lw 5 title '{/Times-New-Roman:Italic t =} 0.25' ,\
    'list/unifp3_re500/end/output_end_N50_p3.dat' using 1:2 with lines lw 5 title '{/Times-New-Roman:Italic t =} 1.00' ,\
    'list/unifp3_re500/initial/output_initial_N50_p3.dat' using 1:3 with points ps 0.5 lc rgb "black" notitle  ,\
    'list/unifp3_re500/1quarter/output_1quarter_N50_p3.dat' using 1:3 with points ps 0.5 lc rgb "black" notitle  ,\
    'list/unifp3_re500/end/output_end_N50_p3.dat' using 1:3 with points ps 0.5 lc rgb "black" notitle

set output