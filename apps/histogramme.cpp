// Histogramme de 100 000 tirages de N(0, 1), comparé à la densité théorique
//   φ(x) = e^(−x²/2) / √(2π)
//
// Pour que l'histogramme et la densité soient comparables, il faut qu'ils
// aient la même aire, 1. Une barre de largeur h qui compte c tirages sur N a
// pour aire c·h si on trace c : l'aire totale vaut N·h. On trace donc la
// hauteur c / (N·h), la densité mesurée.
//
// Sortie : sorties/histogramme.csv, puis gnuplot scripts/histogramme.gp
#include "mnp/Csv.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Random.hpp"
#include "mnp/Utils.hpp"
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

// Densité de la loi normale centrée réduite N(0, 1)
static double densiteNormale(double x) {
  return std::exp(-x * x / 2) / std::sqrt(2 * std::numbers::pi);
}

int main() {
  const int N = 100000;
  // 60 intervalles de largeur 0,2 sur [−6, 6[ : au-delà de 6σ, la probabilité
  // vaut environ 2 sur 10⁹, aucun tirage n'est censé tomber dehors.
  const double MIN = -6;
  const double MAX = 6;
  const int NB_INTERVALLES = 60;
  const double LARGEUR = (MAX - MIN) / NB_INTERVALLES;
  const std::string sortie = "sorties/histogramme.csv";

  mnp::Random rng = mnp::Random::graine(42);

  std::vector<double> tirages;
  tirages.reserve(N);
  for (int i = 0; i < N; i++)
    tirages.push_back(rng.normale(0, 1));

  // Comptage : la case de x est ⌊(x − MIN) / LARGEUR⌋. Les valeurs hors de
  // [MIN, MAX[ sont comptées à part, pour ne pas les perdre sans le savoir.
  std::vector<int> comptes(NB_INTERVALLES, 0);
  int dehors = 0;
  for (double x : tirages) {
    const int k = static_cast<int>(std::floor((x - MIN) / LARGEUR));
    if (k < 0 || k >= NB_INTERVALLES)
      dehors++;
    else
      comptes[k]++;
  }

  // Une ligne par intervalle : (centre, densité mesurée, densité théorique au
  // centre). Somme des densités mesurées × LARGEUR = proportion des tirages
  // rangés, 1 si aucun n'est dehors.
  mnp::Matrix resultats(NB_INTERVALLES, 3);
  double aire = 0;
  double ecart_max = 0;
  for (int k = 0; k < NB_INTERVALLES; k++) {
    const double centre = MIN + (k + 0.5) * LARGEUR;
    const double densite = comptes[k] / (N * LARGEUR);
    resultats(k, 0) = centre;
    resultats(k, 1) = densite;
    resultats(k, 2) = densiteNormale(centre);
    aire += densite * LARGEUR;
    ecart_max = std::max(ecart_max, std::abs(densite - densiteNormale(centre)));
  }

  // Moyenne et variance empiriques : la variance avec 1/n (ecartType) et
  // avec 1/(n − 1) (correction de Bessel). Sur 10⁵ tirages, elles ne
  // diffèrent qu'au 5e chiffre.
  const double moyenne = mnp::moyenne(tirages);
  const double variance_n = std::pow(mnp::ecartType(tirages), 2);
  const double variance_n1 = variance_n * N / (N - 1);

  std::cout << "Histogramme de " << N << " tirages de N(0, 1) (graine "
            << rng.getGraine() << ")\n"
            << NB_INTERVALLES << " intervalles de largeur " << LARGEUR
            << " sur [" << MIN << ", " << MAX << "[, " << dehors
            << " tirage(s) en dehors\n\n"
            << std::fixed << std::setprecision(5)
            << "moyenne              " << std::setw(9) << moyenne
            << "   (attendu 0, écart-type de la moyenne 1/√N ≈ "
            << 1 / std::sqrt(N) << ")\n"
            << "variance (1/n)       " << std::setw(9) << variance_n
            << "   (attendu 1)\n"
            << "variance (1/(n − 1)) " << std::setw(9) << variance_n1 << "\n"
            << "aire de l'histogramme" << std::setw(9) << aire
            << "   (attendu 1)\n"
            << "plus grand écart à la densité théorique : " << ecart_max
            << " (pic théorique " << densiteNormale(0) << ")\n";

  // Sorties séparées des données d'entrée ; sorties/ est créé au besoin.
  std::filesystem::create_directories("sorties");
  mnp::Csv::matrixToCsv(sortie, resultats);
  std::cout << "\nRésultats écrits dans " << sortie
            << " (gnuplot scripts/histogramme.gp)\n";
  return 0;
}
