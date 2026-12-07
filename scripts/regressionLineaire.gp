reset
# Se place à la racine du projet, d'où que gnuplot soit lancé :
# les chemins ci-dessous sont relatifs à la racine.
cd system("dirname '".ARG0."'")."/.."

set terminal pngcairo size 1920,1080 font "arial,20"
set output "sorties/regression_cars.png"
set datafile separator ","
set decimalsign "."

set xtics 5
set ytics 5


set title "Distance de freinage"
set key left box
set xlabel "vitesse (mph)"; set ylabel "distance (ft)"
set grid
set autoscale noextend
set offsets graph 0.05, 2, 2, 2
# Vérification indépendante : gnuplot fait sa propre régression par moindres
# carrés. Sa droite (pointillés) doit se superposer à celle de MiniNumPy.
set fit quiet
set fit logfile "/dev/null"
f(x) = a*x + b
fit f(x) "data/cars.csv" using 2:3 via a, b
print sprintf("fit gnuplot : y = %.6g x %+.6g", a, b)

plot "data/cars.csv" using 2:3 title "Données" with points pt 7 ps 1.2, \
     "sorties/regressionLineaire.csv" using 2:3 title "Régression MiniNumPy" with lines lw 4, \
     f(x) title "fit gnuplot" with lines dashtype 2 lw 2 lc rgb "black"

unset output
