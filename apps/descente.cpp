#include "mnp/Csv.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Optimisation.hpp"
#include "mnp/Vector.hpp"
#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

// Descente de gradient à pas fixe sur f(x, y) = (x − 3)² + 10(y + 1)², dont le
// minimum est en (3, −1) : à partir de quel pas η ne converge-t-elle plus ?
//
// Un pas de descente donne y + 1 ← (1 − 20η)(y + 1) : l'écart au minimum en y
// est multiplié par 1 − 20η à chaque pas. Ce facteur est affiché à côté du
// résultat pour comparer la théorie à l'expérience.
//
// Les points visités sont écrits dans sorties/descente.csv, que
// scripts/descente.gp trace sur les lignes de niveau de f.
static void demo() {
  // Points gardés par pas : assez pour voir arriver η = 0,01, et assez peu pour
  // que la descente qui diverge (η = 0,11) n'écrive pas des inf et des NaN.
  constexpr int NB_MAX_POINTS = 300;
  const std::string sortie = "sorties/descente.csv";
  const mnp::Vector x0({0, 0});
  const std::vector<double> pas = {0.01, 0.05, 0.09, 0.11};

  const auto gradient = [](const mnp::Vector &p) {
    return mnp::Vector({2 * (p[0] - 3), 20 * (p[1] + 1)});
  };

  // Un point visité : (η, x, y)
  std::vector<std::vector<double>> points;

  std::cout << "Départ : " << x0 << "\n\n"
            << "   η  │ 1 − 20η │ résultat\n"
            << "──────┼─────────┼─────────────────────\n";

  for (const double eta : pas) {
    std::cout << std::fixed << std::setprecision(2) << std::setw(5) << eta
              << " │ " << std::setw(7) << 1 - 20 * eta << " │ ";

    // gradientPasfixe ne renvoie que le dernier point, mais elle appelle le
    // gradient une fois par pas, au point actuel : cette lambda note le point
    // au passage, puis renvoie la pente.
    int nb_points = 0;
    const auto gradientEspion = [&](const mnp::Vector &p) {
      if (nb_points < NB_MAX_POINTS) {
        points.push_back({eta, p[0], p[1]});
        nb_points++;
      }
      return gradient(p);
    };

    // try DANS la boucle : un pas qui ne converge pas n'empêche pas d'essayer
    // les suivants. Seule runtime_error est attendue ici, toute autre
    // exception remonte jusqu'à main.
    try {
      const mnp::Vector p = mnp::gradientPasfixe(x0, gradientEspion, eta);
      std::cout << std::setprecision(6) << p << "\n";
    } catch (const std::runtime_error &) {
      std::cout << "n'a pas convergé\n";
    }
  }

  mnp::Matrix trajectoires(static_cast<int>(points.size()), 3);
  for (int i = 0; i < trajectoires.nbLignes(); i++)
    for (int j = 0; j < 3; j++)
      trajectoires(i, j) = points[i][j];

  std::filesystem::create_directories("sorties");
  mnp::Csv::matrixToCsv(sortie, trajectoires);
  std::cout << "\nTrajectoires écrites dans " << sortie << " ("
            << points.size() << " points)\n";
}

int main() {
  try {
    demo();
  } catch (const std::exception &e) {
    std::cerr << "descente : " << e.what() << "\n";
    return 1; // un script qui lance la démo voit l'échec
  }
  return 0;
}
