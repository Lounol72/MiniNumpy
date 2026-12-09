reset
# MSE en fonction du degré du polynôme, sur le jeu d'ajustement et sur le
# jeu de test (une ligne sur 3 de cars.csv, jamais vue par moindresCarres).
#
# À lancer après ./build-release/surapprentissage (ou ./build/...) :
#   gnuplot scripts/surapprentissage.gp   -> sorties/surapprentissage.png
#
# Colonnes de sorties/surapprentissage.csv (matrixToCsv ajoute l'en-tête et
# une colonne d'index) : 1 index, 2 degré, 3 MSE ajustement, 4 MSE test.

# Se place à la racine du projet, d'où que gnuplot soit lancé :
# les chemins ci-dessous sont relatifs à la racine.
cd system("dirname '".ARG0."'")."/.."

set terminal pngcairo size 1920,1080 font "arial,20"
set output "sorties/surapprentissage.png"
set datafile separator ","
set decimalsign "."
set key autotitle columnhead   # saute la ligne d'en-tête du CSV
set key bottom left box opaque

set title "Surapprentissage : erreur en fonction du degré (cars.csv)"
set xlabel "degré du polynôme"
set ylabel "MSE (ft²)"
set grid
set xtics 1              # le degré est entier : une graduation par degré
set mxtics 1
set xrange [0.6:10.4]

# Degré où la MSE de test est minimale : le meilleur compromis sur ce jeu.
stats "sorties/surapprentissage.csv" using 4 name "TEST" nooutput
stats "sorties/surapprentissage.csv" using ($4 == TEST_min ? $2 : NaN) name "BEST" nooutput
set arrow from BEST_min, graph 0 to BEST_min, graph 1 nohead dashtype 3 lw 2 lc rgb "gray40"
set label sprintf("min. test : degré %d", BEST_min) at BEST_min, graph 0.95 offset 0.6, 0 left tc rgb "gray30"

plot "sorties/surapprentissage.csv" using 2:3 title "MSE ajustement (points vus)" \
         with linespoints lw 4 pt 7 ps 1.8 lc rgb "#1f77b4", \
     ""                             using 2:4 title "MSE test (points jamais vus)" \
         with linespoints lw 4 pt 5 ps 1.8 lc rgb "#d62728"

unset output
