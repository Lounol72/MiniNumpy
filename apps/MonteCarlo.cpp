#include "mnp/Csv.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Random.hpp"
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

// Le but de monte carlo est de prouver pi
// Nous allons le démontrer en tirant des points dans un ensemble [0;1]²
// puis nous allons regarder quelle proportion des points tombent dans le quart
// du rayon du cercle ayant comme centre 0,0 et comme rayon 1
static inline double estimerPi(int n, mnp::Random &rng) {
  double in = 0;
  for (int i = 0; i < n; i++) {
    double x = rng.uniforme(0, 1);
    double y = rng.uniforme(0, 1);
    if ((x * x) + (y * y) <= 1) {
      in++;
    }
  }
  double estimation = (in / n) * 4;
  return estimation;
}
// Demi-largeur de l'intervalle de confiance à 95 % autour d'une estimation
// de π faite sur n points.
// Chaque point est une Bernoulli de paramètre q = π/4 (dedans ou pas) :
// variance q(1 − q). La proportion p sur n points a donc pour écart-type
// √(q(1 − q)/n), et l'estimation 4p un écart-type 4 fois plus grand. q est
// inconnu (c'est ce qu'on cherche) : on le remplace par p = estimation / 4.
// Intervalle : estimation ± 1,96 × cet écart-type.
static double demiLargeurIC95(double estimation, int n) {
  const double p = estimation / 4;
  return 1.96 * 4 * std::sqrt(p * (1 - p) / n);
}

int main() {

  mnp::Random r1 = mnp::Random::graine(42);
  // n = 10, 100, ..., 10⁷ comme le demande le guide
  std::vector<int> tab = {10, 100, 1000, 10000, 100000, 1000000, 10000000};
  // Une seule exécution par n est très bruitée : pour la courbe log-log, on
  // fait la moyenne de l'erreur sur REPETITIONS exécutions indépendantes.
  const int REPETITIONS = 20;
  const double PI = std::numbers::pi;
  const std::string sortie = "sorties/monte_carlo.csv";

  // Résultats pour gnuplot, une ligne par n : (n, estimation de la première
  // exécution, demi-largeur de son IC, erreur moyenne sur les REPETITIONS
  // exécutions, écart-type théorique de l'estimation, proportion des
  // exécutions dont l'IC contient π).
  mnp::Matrix resultats(static_cast<int>(tab.size()), 6);

  // En-tête du tableau. Texte fixe plutôt que setw : setw compte des octets,
  // et « │ » ou « π » en prennent plusieurs en UTF-8.
  std::cout << "Estimation de π par Monte Carlo (graine " << r1.getGraine()
            << ", " << REPETITIONS << " exécutions par n)\n\n"
            << "         n │  estimation │      intervalle à 95 %     │ "
               "erreur moy. │ π dans l'IC\n"
            << "───────────┼─────────────┼────────────────────────────┼─"
               "────────────┼────────────\n";

  for (int i = 0; i < static_cast<int>(tab.size()); i++) {
    const int n = tab[i];
    double mean = 0; // estimation de la première exécution
    double demi = 0; // demi-largeur de son IC
    double somme_erreurs = 0;
    int dans_ic = 0; // exécutions dont l'IC contient π
    for (int r = 0; r < REPETITIONS; r++) {
      const double est = estimerPi(n, r1);
      const double d = demiLargeurIC95(est, n);
      if (r == 0) {
        mean = est;
        demi = d;
      }
      somme_erreurs += std::abs(est - PI);
      dans_ic += std::abs(est - PI) <= d;
    }
    const double erreur_moyenne = somme_erreurs / REPETITIONS;
    // écart-type théorique de l'estimation, avec la vraie valeur q = π/4
    const double q = PI / 4;
    const double ecart_type = 4 * std::sqrt(q * (1 - q) / n);

    resultats(i, 0) = n;
    resultats(i, 1) = mean;
    resultats(i, 2) = demi;
    resultats(i, 3) = erreur_moyenne;
    resultats(i, 4) = ecart_type;
    resultats(i, 5) = static_cast<double>(dans_ic) / REPETITIONS;

    // une ligne par n : 6 décimales pour voir à partir de quel chiffre
    // l'estimation s'écarte de π, l'erreur en notation scientifique car elle
    // varie de plusieurs ordres de grandeur
    std::cout << std::setw(10) << n << " │" << std::fixed
              << std::setprecision(6) << std::setw(12) << mean << " │ ["
              << std::setw(11) << mean - demi << " ;" << std::setw(11)
              << mean + demi << " ] │" << std::scientific
              << std::setprecision(2) << std::setw(12) << erreur_moyenne << " │"
              << std::setw(8) << dans_ic << "/" << REPETITIONS << '\n';
  }
  std::cout << "\nπ = " << std::fixed << std::setprecision(6) << PI << '\n';

  // Sorties séparées des données d'entrée ; sorties/ est créé au besoin.
  std::filesystem::create_directories("sorties");
  mnp::Csv::matrixToCsv(sortie, resultats);
  std::cout << "Résultats écrits dans " << sortie
            << " (gnuplot scripts/monte_carlo.gp)\n";
  return 0;
}
