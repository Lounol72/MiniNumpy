reset
# Histogramme normalisé de 100 000 tirages de N(0, 1), superposé à la
# densité théorique φ(x) = e^(−x²/2) / √(2π).
#
# À lancer après ./build-release/histogramme (ou ./build/...) :
#   gnuplot scripts/histogramme.gp   -> sorties/histogramme.png
#
# Colonnes de sorties/histogramme.csv (matrixToCsv ajoute l'en-tête et une
# colonne d'index) : 1 index, 2 centre de l'intervalle, 3 densité mesurée
# (compte / (N × largeur)), 4 densité théorique au centre.

# Se place à la racine du projet, d'où que gnuplot soit lancé :
# les chemins ci-dessous sont relatifs à la racine.
cd system("dirname '".ARG0."'")."/.."

FICHIER = "sorties/histogramme.csv"

set terminal pngcairo size 1920,1080 font "arial,20"
set output "sorties/histogramme.png"
set datafile separator ","
set decimalsign "."
set key autotitle columnhead   # saute la ligne d'en-tête du CSV
set key top left box opaque

# Largeur des barres : l'écart entre deux centres successifs.
# Avant set xrange : stats filtre ses valeurs avec ces bornes.
stats FICHIER using 2 name "CENTRE" nooutput
LARGEUR = (CENTRE_max - CENTRE_min) / (CENTRE_records - 1)

set title "Histogramme de 100 000 tirages de N(0, 1) et densité théorique"
set xlabel "x"
set ylabel "densité"
set grid
set xrange [-4.5:4.5]
set yrange [0:0.45]
set xtics 1
set style fill solid 0.5 border lc rgb "#1f77b4"
set boxwidth LARGEUR

phi(x) = exp(-x**2 / 2) / sqrt(2 * pi)

set label "pic théorique 1/√(2π) ≈ 0,399" at 0.3, phi(0) + 0.012 left tc rgb "gray20"

plot FICHIER using 2:3 title "densité mesurée (compte / (N × largeur))" \
         with boxes lc rgb "#1f77b4", \
     phi(x) title "densité de N(0, 1)" with lines lw 4 lc rgb "#d62728"

unset output
