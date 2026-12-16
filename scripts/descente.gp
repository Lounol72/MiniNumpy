reset
# Trajectoires de la descente de gradient à pas fixe sur les lignes de niveau
# de f(x, y) = (x − 3)² + 10(y + 1)², pour quatre pas η.
#
# À lancer après ./build-release/descente (ou ./build/...) :
#   gnuplot scripts/descente.gp   -> sorties/descente.png
#
# Colonnes de sorties/descente.csv (matrixToCsv ajoute l'en-tête et une
# colonne d'index) : 1 index, 2 pas η, 3 x, 4 y.

# Se place à la racine du projet, d'où que gnuplot soit lancé :
# les chemins ci-dessous sont relatifs à la racine.
cd system("dirname '".ARG0."'")."/.."

FICHIER = "sorties/descente.csv"
f(x, y) = (x - 3)**2 + 10 * (y + 1)**2

set xrange [-1:5]
set yrange [-3:1]

# Lignes de niveau calculées une fois et gardées dans $NIVEAUX.
# Avant set datafile separator : $NIVEAUX est séparé par des espaces.
set contour base
unset surface
set isosamples 200, 200
set cntrparam levels discrete 0.5, 2, 5, 10, 19, 30, 45
set table $NIVEAUX
splot f(x, y)
unset table
unset contour

set terminal pngcairo size 1920,1200 font "arial,20"
set output "sorties/descente.png"
set decimalsign "."
set xlabel "x"
set ylabel "y"
set grid lc rgb "gray90"
unset key

# Le minimum (3, −1), en croix
set label 1 "" at 3, -1 point pt 2 ps 3 lw 3 lc rgb "black" front

# Seulement les lignes du CSV qui correspondent au pas voulu
garde(eta, pas, v) = (abs(eta - pas) < 1e-9 ? v : NaN)

PAS = "0.01 0.05 0.09 0.11"
TITRES = "'pas petit : lent, sans zigzag' 'y arrive en un pas' 'zigzague, mais converge' 'diverge'"

set multiplot layout 2,2 title "Descente de gradient sur f(x, y) = (x − 3)² + 10(y + 1)², depuis (0, 0)"
do for [i = 1:4] {
  pas = real(word(PAS, i))
  set title sprintf("η = %.2f : %s", pas, word(TITRES, i))
  set datafile separator whitespace
  plot $NIVEAUX using 1:2 with lines lw 1.5 lc rgb "gray60", \
       "< tail -n +2 ".FICHIER." | tr ',' ' '" \
         using (garde($2, pas, $3)):4 \
         with linespoints lw 2.5 pt 7 ps 1 lc rgb "#d62728"
}
unset multiplot

unset output
