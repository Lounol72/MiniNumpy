reset
# Erreur de l'estimation de π par Monte Carlo en fonction du nombre de points
# n, en échelle log-log. Si l'erreur décroît en C/√n, alors
# log(erreur) = log(C) − ½ log(n) : une droite de pente −1/2.
#
# À lancer après ./build-release/MonteCarlo (ou ./build/...) :
#   gnuplot scripts/monte_carlo.gp   -> sorties/monte_carlo.png
#
# Colonnes de sorties/monte_carlo.csv (matrixToCsv ajoute l'en-tête et une
# colonne d'index) : 1 index, 2 n, 3 estimation (1re exécution),
# 4 demi-largeur de son IC à 95 %, 5 erreur moyenne |est − π| sur les
# exécutions, 6 écart-type théorique de l'estimation, 7 proportion des
# exécutions dont l'IC contient π.

# Se place à la racine du projet, d'où que gnuplot soit lancé :
# les chemins ci-dessous sont relatifs à la racine.
cd system("dirname '".ARG0."'")."/.."

FICHIER = "sorties/monte_carlo.csv"

set terminal pngcairo size 1920,1080 font "arial,20"
set output "sorties/monte_carlo.png"
set datafile separator ","
set decimalsign "."
set key autotitle columnhead   # saute la ligne d'en-tête du CSV
set key bottom left box opaque

# Pente mesurée : régression de log10(erreur moyenne) sur log10(n).
# Avant set logscale, pour que fit travaille sur les valeurs telles quelles.
set fit quiet nolog
droite(x) = PENTE * x + ORIGINE
PENTE = -0.5
ORIGINE = 0.1   # fit refuse une valeur initiale nulle
fit droite(x) FICHIER using (log10($2)):(log10($5)) via PENTE, ORIGINE

set title "Monte Carlo pour π : l'erreur décroît en 1/√n"
set xlabel "nombre de points n (échelle log)"
set ylabel "erreur |estimation − π| (échelle log)"
set grid xtics ytics mxtics mytics
set logscale xy
set format x "10^{%L}"
set format y "10^{%L}"
set xrange [5:2e7]

set label sprintf("pente mesurée : %.3f (attendue : −0,5)", PENTE) \
    at graph 0.97, graph 0.92 right tc rgb "gray20"

# Erreur moyenne attendue : l'erreur suit à peu près N(0, σ²) (théorème
# central limite), et la moyenne de |X| pour X ~ N(0, σ²) vaut σ·√(2/π).
plot FICHIER using 2:5 title "erreur moyenne mesurée" \
         with linespoints lw 4 pt 7 ps 2 lc rgb "#d62728", \
     ""      using 2:($6 * sqrt(2 / pi)) title "erreur moyenne théorique σ·√(2/π)" \
         with lines lw 3 dashtype 2 lc rgb "#1f77b4", \
     ""      using 2:4 title "demi-largeur de l'IC à 95 % (1,96 σ estimé)" \
         with linespoints lw 3 pt 5 ps 1.5 lc rgb "#2ca02c"

unset output
