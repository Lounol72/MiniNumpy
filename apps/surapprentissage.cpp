#include "mnp/Csv.hpp"
#include "mnp/Linalg.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Regression.hpp"
#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

static void demo(void) {
  constexpr int D = 10;
  const std::string entree = "data/cars.csv";
  const std::string sortie = "sorties/surapprentissage.csv";

  const mnp::Matrix m_dataset = mnp::Csv::csvToMatrix(entree);

  auto [ajust, test] = mnp::separer(m_dataset, 3);

  std::vector<double> y_ajust = ajust.getColonne(1);
  std::vector<double> x_ajust = ajust.getColonne(0);
  std::vector<double> y_test = test.getColonne(1);
  std::vector<double> x_test = test.getColonne(0);

  // En-tête du tableau : une ligne par degré, θ en fin de ligne car sa
  // longueur grandit avec le degré. Texte fixe plutôt que setw : setw compte
  // des octets, et « é » ou « │ » en prennent plusieurs en UTF-8.
  // Ajustement de la sortie classique (cout) faite par Claude code.
  std::cout
      << "Ajustement sur " << ajust.nbLignes() << " points, test sur "
      << test.nbLignes() << " points\n\n"
      << "degré │   MSE ajust │    MSE test │  ajust-test │ θ (x^d … x 1)\n"
      << "──────┼─────────────┼─────────────┼─────────────┼──────────────\n";

  // Résultats pour gnuplot : ligne d - 1 = (d, MSE ajustement, MSE test).
  // Écriture du CSV faite par Claude Code.
  mnp::Matrix resultats(D, 3);

  for (int degre_i = 1; degre_i <= D; degre_i++) {

    std::vector<double> coeff_polynome_ajust =
        mnp::moindresCarres(mnp::matriceVandermonde(ajust, degre_i), y_ajust);
    std::vector<double> y_pred_ajust =
        mnp::Horner(x_ajust, coeff_polynome_ajust);
    std::vector<double> y_pred_test = mnp::Horner(x_test, coeff_polynome_ajust);

    double erreur_mse_ajust = mnp::mse(y_ajust, y_pred_ajust);
    double erreur_mse_test = mnp::mse(y_test, y_pred_test);
    resultats(degre_i - 1, 0) = degre_i;
    resultats(degre_i - 1, 1) = erreur_mse_ajust;
    resultats(degre_i - 1, 2) = erreur_mse_test;
    std::cout << std::fixed << std::setprecision(2) << std::setw(5) << degre_i
              << " │" << std::setw(12) << erreur_mse_ajust << " │"
              << std::setw(12) << erreur_mse_test << " │" << std::setw(12)
              << erreur_mse_ajust - erreur_mse_test << " │ {";
    // θ en notation courte (4 chiffres significatifs) : les coefficients des
    // grandes puissances deviennent minuscules, les autres restent lisibles.
    std::cout << std::defaultfloat << std::setprecision(4);
    for (size_t k = 0; k < coeff_polynome_ajust.size(); k++)
      std::cout << (k == 0 ? "" : ", ") << coeff_polynome_ajust[k];
    std::cout << "}\n";
  }

  // Sorties séparées des données d'entrée ; sorties/ est créé au besoin.
  std::filesystem::create_directories("sorties");
  mnp::Csv::matrixToCsv(sortie, resultats);
  std::cout << "\nMSE écrites dans " << sortie << " (" << D << " degrés)\n";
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
