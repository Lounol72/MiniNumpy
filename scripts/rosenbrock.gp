reset
# Trajectoires de la descente de gradient à pas fixe sur les lignes de niveau
# de la fonction de Rosenbrock f(x, y) = (1 − x)² + 100(y − x²)², pour quatre
# pas a, depuis (−1,2 ; 1).
#
# À lancer après ./build-release/rosenbrock (ou ./build/...) :
#   gnuplot scripts/rosenbrock.gp   -> sorties/rosenbrock.png
#
# Colonnes de sorties/rosenbrock.csv (matrixToCsv ajoute l'en-tête et une
# colonne d'index) : 1 index, 2 pas a, 3 x, 4 y.

# Se place à la racine du projet, d'où que gnuplot soit lancé :
# les chemins ci-dessous sont relatifs à la racine.
cd system("dirname '".ARG0."'")."/.."

FICHIER = "sorties/rosenbrock.csv"
f(x, y) = (1 - x)**2 + 100 * (y - x**2)**2

set xrange [-1.5:1.5]
set yrange [-0.5:2]

# Lignes de niveau calculées une fois et gardées dans $NIVEAUX.
# Avant set datafile separator : $NIVEAUX est séparé par des espaces.
# Niveaux à peu près géométriques : f varie de 0 à plusieurs centaines.
set contour base
unset surface
set isosamples 300, 300
set cntrparam levels discrete 0.25, 1, 3, 10, 30, 100, 300
set table $NIVEAUX
splot f(x, y)
unset table
unset contour

set terminal pngcairo size 1920,1200 font "arial,20"
set output "sorties/rosenbrock.png"
set decimalsign "."
set xlabel "x"
set ylabel "y"
set grid lc rgb "gray90"
unset key

# Le minimum (1, 1), en croix, et le départ (−1,2 ; 1), en rond
set label 1 "" at 1, 1 point pt 2 ps 3 lw 3 lc rgb "black" front
set label 2 "" at -1.2, 1 point pt 6 ps 2.5 lw 3 lc rgb "black" front

# Seulement les lignes du CSV qui correspondent au pas voulu
garde(a, pas, v) = (abs(a - pas) < 1e-12 ? v : NaN)

PAS = "0.0002 0.001 0.0019 0.0021"
TITRES = "'converge, très lentement' 'converge' 'juste sous la limite : converge' 'au-delà de la limite : oscille'"

set multiplot layout 2,2 title "Descente de gradient sur Rosenbrock, depuis (−1,2 ; 1) : le fond de la vallée suit y = x² (pointillés)"
do for [i = 1:4] {
  pas = real(word(PAS, i))
  set title sprintf("a = %g : %s", pas, word(TITRES, i))
  set datafile separator whitespace
  plot $NIVEAUX using 1:2 with lines lw 1.5 lc rgb "gray60", \
       x**2 with lines dt 2 lw 2 lc rgb "gray40", \
       "< tail -n +2 ".FICHIER." | tr ',' ' '" \
         using (garde($2, pas, $3)):4 \
         with linespoints lw 2.5 pt 7 ps 0.6 lc rgb "#d62728"
}
unset multiplot

unset output
