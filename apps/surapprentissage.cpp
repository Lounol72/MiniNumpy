#include "mnp/Csv.hpp"
#include "mnp/Utils.hpp"
#include "mnp/Linalg.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Regression.hpp"
#include <cmath>
#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static void demo(void) {
  constexpr int D = 10; // degrés 1 à D
  constexpr int K = 3;  // nombre de découpages de la validation croisée
  const std::string entree = "data/cars.csv";
  const std::string sortie = "sorties/surapprentissage.csv";

  const mnp::Matrix m_dataset = mnp::Csv::csvToMatrix(entree);
  const std::vector<double> x = m_dataset.getColonne(0);
  const std::vector<double> y = m_dataset.getColonne(1);

  // En-tête du tableau : une ligne par degré. Texte fixe plutôt que setw :
  // setw compte des octets, et « é » ou « │ » en prennent plusieurs en UTF-8.
  std::cout
      << m_dataset.nbLignes() << " points, validation croisée en " << K
      << " découpages (une ligne sur " << K << " en test)\n\n"
      << "degré │   MSE ajust │  MSE valid. │  écart-type │ MSE par découpage\n"
      << "──────┼─────────────┼─────────────┼─────────────┼──────────────────\n";

  // Résultats pour gnuplot : ligne d − 1 = (d, MSE ajustement sur tous les
  // points, moyenne des K MSE de validation, leur écart-type).
  mnp::Matrix resultats(D, 4);
  int meilleur_degre = 1;
  double meilleure_moyenne = 0;

  for (int degre_i = 1; degre_i <= D; degre_i++) {
    // Ajustement sur tous les points : cette MSE baisse toujours avec le
    // degré, elle sert seulement de comparaison sur le graphique.
    const std::vector<double> theta =
        mnp::moindresCarres(mnp::matriceVandermonde(m_dataset, degre_i), y);
    const double erreur_mse_ajust = mnp::mse(y, mnp::Horner(x, theta));

    // Validation croisée : K MSE sur des points jamais vus à l'ajustement.
    const std::vector<double> erreurs =
        mnp::mseValidationCroisee(m_dataset, degre_i, K);
    const double erreur_moyenne = mnp::moyenne(erreurs);
    const double erreur_ecart = mnp::ecartType(erreurs);

    if (degre_i == 1 || erreur_moyenne < meilleure_moyenne) {
      meilleur_degre = degre_i;
      meilleure_moyenne = erreur_moyenne;
    }

    resultats(degre_i - 1, 0) = degre_i;
    resultats(degre_i - 1, 1) = erreur_mse_ajust;
    resultats(degre_i - 1, 2) = erreur_moyenne;
    resultats(degre_i - 1, 3) = erreur_ecart;

    std::cout << std::fixed << std::setprecision(2) << std::setw(5) << degre_i
              << " │" << std::setw(12) << erreur_mse_ajust << " │"
              << std::setw(12) << erreur_moyenne << " │" << std::setw(12)
              << erreur_ecart << " │ {";
    for (size_t d = 0; d < erreurs.size(); d++)
      std::cout << (d == 0 ? "" : ", ") << erreurs[d];
    std::cout << "}\n";
  }

  std::cout << "\nMeilleur degré (MSE de validation moyenne minimale) : "
            << meilleur_degre << "\n";

  // Sorties séparées des données d'entrée ; sorties/ est créé au besoin.
  std::filesystem::create_directories("sorties");
  mnp::Csv::matrixToCsv(sortie, resultats);
  std::cout << "MSE écrites dans " << sortie << " (" << D << " degrés)\n";
}

int main(void) {
  try {
    demo();
  } catch (const std::exception &e) {
    std::cerr << "surapprentissage : " << e.what() << "\n";
    return 1; // un script qui lance la démo voit l'échec
  }
  return 0;
}
