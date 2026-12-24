reset
# Se place à la racine du projet, d'où que gnuplot soit lancé :
# les chemins ci-dessous sont relatifs à la racine.
cd system("dirname '".ARG0."'")."/.."

set terminal pngcairo size 1920,1080 font "arial,20"
set output "sorties/regression_polynomiale_cars.png"
set datafile separator ","
set decimalsign "."

set xtics 5
set ytics 20

set title "Distance de freinage : régression par descente de gradient"
set key left box
set xlabel "vitesse (mph)"; set ylabel "distance (ft)"
set grid
set autoscale noextend
set offsets graph 0.05, 2, 2, 2
# Vérification indépendante : gnuplot ajuste lui-même la droite et la parabole
# par moindres carrés. Ses courbes (pointillés) doivent se superposer à celles
# de la descente de gradient.
set fit quiet
set fit logfile "/dev/null"
f(x) = a*x + b
fit f(x) "data/cars.csv" using 2:3 via a, b
print sprintf("fit gnuplot, droite   : y = %.6g x %+.6g", a, b)
g(x) = c*x**2 + d*x + e
fit g(x) "data/cars.csv" using 2:3 via c, d, e
print sprintf("fit gnuplot, parabole : y = %.6g x² %+.6g x %+.6g", c, d, e)

# Colonnes du CSV : index, x, droite, parabole
courbes = "sorties/regressionPolynomiale.csv"
plot "data/cars.csv" using 2:3 title "Données" with points pt 7 ps 1.2, \
     courbes using 2:3 title "Droite (descente)" with lines lw 4, \
     courbes using 2:4 title "Parabole (descente)" with lines lw 4, \
     f(x) title "fit gnuplot" with lines dashtype 2 lw 2 lc rgb "black", \
     g(x) notitle with lines dashtype 2 lw 2 lc rgb "black"

unset output
