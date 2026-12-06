// Démo de l'étape 4 : régression linéaire sur le jeu « cars » (vitesse en
// mph, distance de freinage en pieds).
//
// À lancer depuis la racine du projet :
//   ./build-release/regressionLineaire
//   gnuplot scripts/regressionLineaire.gp   -> sorties/regression_cars.png
#include "mnp/Csv.hpp"
#include "mnp/Linalg.hpp"
#include "mnp/Matrix.hpp"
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
  const std::string sortie = "sorties/regressionLineaire.csv";

  const mnp::Matrix m_dataset = mnp::Csv::csvToMatrix(entree);
  const std::vector<double> ab = mnp::regressionLineaire(m_dataset);
  const double a = ab[0], b = ab[1];

  std::cout << "Régression sur " << m_dataset.nbLignes() << " points : y = "
            << a << " x " << (b < 0 ? "- " : "+ ") << std::abs(b) << "\n";

  // La droite n'est tracée que sur l'étendue des mesures : en dehors, le
  // modèle n'a rien appris (à x = 0, il prédirait un freinage négatif).
  const std::vector<double> x = m_dataset.getColonne(0);
  const double min_x = *std::min_element(x.begin(), x.end());
  const double max_x = *std::max_element(x.begin(), x.end());

  // n points régulièrement espacés : n - 1 intervalles entre min_x et max_x,
  // donc le dernier tombe exactement sur max_x. Il en faut au moins 2.
  const int n = 100;
  const double pas = (max_x - min_x) / (n - 1);
  mnp::Matrix m_droite(n, 2);
  for (int i = 0; i < n; i++) {
    const double x_i = min_x + i * pas;
    m_droite(i, 0) = x_i;
    m_droite(i, 1) = a * x_i + b;
  }

  // Sorties séparées des données d'entrée ; sorties/ est créé au besoin.
  std::filesystem::create_directories("sorties");
  mnp::Csv::matrixToCsv(sortie, m_droite);
  std::cout << "Droite écrite dans " << sortie << " (" << n << " points)\n";
}

int main(void) {
  // Toutes les erreurs possibles dérivent de std::exception :
  // ios_base::failure (fichier), invalid_argument (CSV mal formé),
  // domain_error (régression impossible), filesystem_error (sorties/).
  try {
    demo();
  } catch (const std::exception &e) {
    std::cerr << "regressionLineaire : " << e.what() << "\n";
    return 1; // un script qui lance la démo voit l'échec
  }
  return 0;
}
