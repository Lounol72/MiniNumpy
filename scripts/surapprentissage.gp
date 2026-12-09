reset
# MSE en fonction du degré du polynôme : sur tous les points (ajustement) et
# (hors test final) et par validation croisée en 3 découpages (moyenne ± écart-type des MSE sur
# les points jamais vus par moindresCarres).
#
# À lancer après ./build-release/surapprentissage (ou ./build/...) :
#   gnuplot scripts/surapprentissage.gp   -> sorties/surapprentissage.png
#
# Colonnes de sorties/surapprentissage.csv (matrixToCsv ajoute l'en-tête et
# une colonne d'index) : 1 index, 2 degré, 3 MSE ajustement,
# 4 MSE de validation moyenne, 5 écart-type des MSE de validation.

# Se place à la racine du projet, d'où que gnuplot soit lancé :
# les chemins ci-dessous sont relatifs à la racine.
cd system("dirname '".ARG0."'")."/.."

set terminal pngcairo size 1920,1080 font "arial,20"
set output "sorties/surapprentissage.png"
set datafile separator ","
set decimalsign "."
set key autotitle columnhead   # saute la ligne d'en-tête du CSV
set key top left box opaque

# Degré où la MSE de validation moyenne est minimale : le degré choisi.
# Avant les set xrange / yrange : stats filtre ses valeurs avec ces bornes.
stats "sorties/surapprentissage.csv" using 4 name "VALID" nooutput
stats "sorties/surapprentissage.csv" using ($4 == VALID_min ? $2 : NaN) name "BEST" nooutput

set title "Surapprentissage : erreur en fonction du degré (cars.csv, validation croisée k = 3)"
set xlabel "degré du polynôme"
set ylabel "MSE (ft², échelle log)"
set grid
set xtics 1              # le degré est entier : une graduation par degré
set mxtics 1
set xrange [0.6:10.4]
# Échelle log : au degré 10, la MSE de validation est 30 fois celle du
# degré 2 ; en échelle linéaire, le creux des petits degrés disparaît.
set logscale y
YMIN = 150
set yrange [YMIN:*]

set arrow from BEST_min, graph 0 to BEST_min, graph 1 nohead dashtype 3 lw 2 lc rgb "gray40"
set label sprintf("min. validation : degré %d", BEST_min) at BEST_min, graph 0.80 offset 0.6, 0 left tc rgb "gray30"

# Barre d'erreur de moyenne − écart-type à moyenne + écart-type ; le bas est
# ramené à YMIN quand il passe sous zéro (impossible à placer en échelle log).
bas(m, e) = (m - e > YMIN ? m - e : YMIN)

plot "sorties/surapprentissage.csv" using 2:3 title "MSE ajustement (40 points, hors test final)" \
         with linespoints lw 4 pt 7 ps 1.8 lc rgb "#1f77b4", \
     ""                             using 2:4:(bas($4, $5)):($4 + $5) \
         title "MSE validation : moyenne ± écart-type" \
         with yerrorlines lw 4 pt 5 ps 1.8 lc rgb "#d62728"

unset output
