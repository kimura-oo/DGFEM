reset

set terminal pdfcairo enhanced color font "Times New Roman,14" size 7in,5in
set output 'L2-Error_history.pdf'

set border lw 2

set lmargin 14
set bmargin 5
set rmargin 5
set tmargin 2

set grid

set logscale y
set format y "10^{%L}"

set xlabel "time [sec]" font "Times New Roman,25" offset 0, -0.8
set ylabel "{/Times-New-Roman:Italic L^2} Error" font "Times New Roman,25" offset -2.5, 0

set xrange [-0.05:1.05]
#set yrange [10**(-11):10**5]
set yrange [10**(-4):10**5]


set tics font "Times New Roman,22"

set key top right
set key box lw 1
set key spacing 1.2
set key samplen 2
set key at graph 0.35, graph 0.3
set key font "Times New Roman,20"
set style line 1 lc rgb "#005AFF" 
set style line 2 lc rgb "#FF4B00" 
set style line 3 lc rgb "#03AF7A" 
set style line 1 lc rgb "#005AFF" lw 3
set style line 10 lc rgb "black" lw 1.5 pt 6 ps 0.8

set title "DG Solution at Shock Formation" font "Times New Roman,22"

plot \
    'list/adaptive_re500/Error/L2_error_history_N50.dat' using 1:2 with points lc rgb 'black' pt 6 ps 0.1 lw 5 notitle,\
    keyentry with points lc rgb 'black' pt 6 ps 0.5 lw 5 title "{/Times-New-Roman:Italic p}-Adaptive",\
#    'list/unifp1_re500/Error/L2_error_history_N50.dat' using 1:2 with points lc rgb "#005AFF" pt 6 ps 0.1 lw 5 notitle,\
#    keyentry with points lc rgb "#005AFF" pt 6 ps 0.5 lw 5 title "Uniform {/Times-New-Roman:Italic p = 1}",\
#    'list/unifp2_re500/Error/L2_error_history_N50.dat' using 1:2 with points lc rgb "#FF4B00" pt 6 ps 0.1 lw 5 notitle,\
#    keyentry with points lc rgb "#FF4B00" pt 6 ps 0.5 lw 5 title "Uniform {/Times-New-Roman:Italic p = 2}",\
    'list/unifp3_re500/Error/L2_error_history_N50.dat' using 1:2 with points lc rgb "#03AF7A" pt 6 ps 0.1 lw 5 notitle,\
    keyentry with points lc rgb "#03AF7A" pt 6 ps 0.5 lw 5 title "Uniform {/Times-New-Roman:Italic p = 3}"
set output