// Démo de l'étape 6 : la régression de l'étape 4, refaite par descente de
// gradient, sur le jeu « cars » (vitesse en mph, distance de freinage en
// pieds). Le résultat est comparé à la solution exacte (moindresCarres).
//
// À lancer depuis la racine du projet :
//   ./build-release/regressionPolynomiale
//   gnuplot scripts/regressionPolynomiale.gp
//       -> sorties/regression_polynomiale_cars.png
#include "mnp/Csv.hpp"
#include "mnp/Linalg.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Optimisation.hpp"
#include "mnp/Regression.hpp"
#include "mnp/Vector.hpp"
#include <algorithm>
#include <cmath>
#include <exception>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

// Corps de la démo ; main() se charge seulement des erreurs.
static void demo() {
  const std::string entree = "data/cars.csv";
  const std::string sortie = "sorties/regressionPolynomiale.csv";

  const mnp::Matrix m_dataset = mnp::Csv::csvToMatrix(entree);
  const std::vector<double> x = m_dataset.getColonne(0);
  const int N = m_dataset.nbLignes();

  // Normalisation : z = (x − moyenne) / écart-type. Avec les x bruts, le pas
  // doit être minuscule, et il faut près de 30 000 pas pour la droite.
  double moyenne = 0;
  for (double x_i : x)
    moyenne += x_i;
  moyenne /= N;
  double variance = 0;
  for (double x_i : x)
    variance += (x_i - moyenne) * (x_i - moyenne);
  const double ecartType = std::sqrt(variance / N);

  mnp::Matrix normalise = m_dataset; // seule la colonne des x change
  for (int i = 0; i < N; i++)
    normalise(i, 0) = (m_dataset(i, 0) - moyenne) / ecartType;

  // Descente de gradient contre solution exacte, sur les mêmes points.
  std::vector<mnp::Vector> modeles;
  for (int degre : {1, 2}) {
    int nbPas = 0;
    auto compter = [&nbPas](int i, const mnp::Vector &, double) { nbPas = i; };
    const mnp::Vector theta = mnp::ajusterParDescente(
        normalise, degre, 0.1, mnp::NB_MAX_ITERATION, compter);
    const mnp::Vector exact(
        mnp::moindresCarres(mnp::matriceVandermonde(normalise, degre),
                            normalise.getColonne(1)));
    std::cout << "Degré " << degre << ", " << nbPas << " pas\n"
              << "  descente : " << theta << "\n"
              << "  exact    : " << exact << "\n"
              << "  écart    : " << (theta - exact).norme() << "\n";
    modeles.push_back(theta);
  }

  // Retour aux unités de départ, pour la droite : on remplace z par
  // (x − moyenne) / écart-type dans y = α·z + β.
  const double a = modeles[0][0] / ecartType;
  const double b = modeles[0][1] - a * moyenne;
  std::cout << "Droite en x : y = " << a << " x " << (b < 0 ? "- " : "+ ")
            << std::abs(b) << "\n";

  // Les courbes ne sont tracées que sur l'étendue des mesures.
  // Colonnes : x, droite, parabole.
  const double min_x = *std::min_element(x.begin(), x.end());
  const double max_x = *std::max_element(x.begin(), x.end());
  const int n = 100;
  const double ecart = (max_x - min_x) / (n - 1);
  std::vector<double> z(n);
  mnp::Matrix courbes(n, 3);
  for (int i = 0; i < n; i++) {
    courbes(i, 0) = min_x + i * ecart;
    z[i] = (courbes(i, 0) - moyenne) / ecartType;
  }
  for (int m = 0; m < 2; m++) {
    const std::vector<double> y = mnp::Horner(z, modeles[m].toVec());
    for (int i = 0; i < n; i++)
      courbes(i, m + 1) = y[i];
  }

  // Sorties séparées des données d'entrée ; sorties/ est créé au besoin.
  std::filesystem::create_directories("sorties");
  mnp::Csv::matrixToCsv(sortie, courbes);
  std::cout << "Courbes écrites dans " << sortie << " (" << n << " points)\n";
}

int main(void) {
  // Toutes les erreurs possibles dérivent de std::exception, y compris
  // Divergence et NonConvergence (descente).
  try {
    demo();
  } catch (const std::exception &e) {
    std::cerr << "regressionPolynomiale : " << e.what() << "\n";
    return 1; // un script qui lance la démo voit l'échec
  }
  return 0;
}
