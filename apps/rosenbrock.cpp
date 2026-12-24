#include "mnp/Csv.hpp"
#include "mnp/Erreurs.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Optimisation.hpp"
#include "mnp/Vector.hpp"
#include <cmath>
#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

// Descente de gradient à pas fixe sur la fonction de Rosenbrock
//   f(x, y) = (1 − x)² + 100(y − x²)², minimum en (1, 1),
// au fond d'une vallée longue, courbe et très étroite (le long de y = x²).
//
// Près du minimum, f ressemble à sa forme quadratique de hessienne
//   H = [[802, −400], [−400, 200]].
// Dans la direction propre de valeur propre λ, l'écart au minimum est
// multiplié par 1 − a·λ à chaque pas : la descente diverge si a > 2 / λ_max,
// et la direction de λ_min, la plus lente, fixe le nombre d'itérations.
// La démo compare cette prévision à l'expérience pour plusieurs pas.
//
// Les PAS_TRACE premiers points de chaque descente, puis un sur PAS_TRACE,
// sont écrits dans
// sorties/rosenbrock.csv (colonnes a, x, y), pour tracer les trajectoires.

namespace {

// ∇f(x, y) = (−2 + 2x + 400x³ − 400xy, 200(y − x²))
mnp::Vector gradientRosenbrock(const mnp::Vector &p) {
  const double x = p[0];
  const double y = p[1];
  return mnp::Vector(
      {-2 + 2 * x + 400 * x * x * x - 400 * x * y, 200 * (y - x * x)});
}

// Valeurs propres d'une matrice symétrique 2×2 [[a, b], [b, d]] : racines de
// λ² − tr·λ + det = 0. Renvoie {λ_min, λ_max}.
std::pair<double, double> valeursPropres(double a, double b, double d) {
  const double tr = a + d;
  const double det = a * d - b * b;
  const double racine = std::sqrt(tr * tr - 4 * det);
  return {(tr - racine) / 2, (tr + racine) / 2};
}

void demo() {
  // 10 000 itérations (la valeur par défaut) ne suffisent pas ici : la
  // direction lente, de valeur propre λ_min ≈ 0,4, demande des centaines de
  // milliers de pas pour les petits a.
  constexpr int NB_MAX = 400000;
  // Le début de la descente (la chute vers la vallée) va vite : tous ses
  // points sont gardés. Ensuite, un sur PAS_TRACE suffit pour la suivre.
  constexpr int PAS_TRACE = 200;
  const std::string sortie = "sorties/rosenbrock.csv";
  const mnp::Vector x0({-1.2, 1}); // départ classique, de l'autre côté
  const mnp::Vector minimum({1, 1});

  const auto [lambdaMin, lambdaMax] = valeursPropres(802, -400, 200);
  const double pasLimite = 2 / lambdaMax;

  std::cout << "Hessienne en (1, 1) : λ_min = " << std::setprecision(6)
            << lambdaMin << ", λ_max = " << lambdaMax << " (rapport "
            << std::setprecision(4) << lambdaMax / lambdaMin << ")\n"
            << "Pas limite prévu près du minimum : 2 / λ_max = "
            << std::setprecision(6) << pasLimite << "\n\n";

  // Bien en dessous, juste en dessous et juste au-dessus de la limite.
  const std::vector<double> pas = {0.0002, 0.001, 0.0019, 0.0021};

  std::cout << "    a    │ 1 − a·λ_max │ 1 − a·λ_min │ résultat\n"
            << "─────────┼─────────────┼─────────────┼──────────────────────\n";

  std::vector<std::vector<double>> points;

  for (const double a : pas) {
    std::cout << std::fixed << std::setprecision(4) << std::setw(8) << a
              << " │ " << std::setw(11) << 1 - a * lambdaMax << " │ "
              << std::setprecision(6) << std::setw(11) << 1 - a * lambdaMin
              << " │ ";

    // L'observateur garde le nombre d'itérations, le dernier point et sa
    // pente (gradientPasfixe ne les renvoie pas, surtout quand elle lève une
    // exception), et les points à tracer (voir PAS_TRACE). Les points qui ne
    // sont plus finis (divergence) ne sont pas tracés.
    int nb_iterations = 0;
    mnp::Vector dernier(x0);
    double derniereNorme = 0;
    const auto observateur = [&](int i, const mnp::Vector &p, double norme) {
      nb_iterations = i + 1;
      dernier = p;
      derniereNorme = norme;
      if ((i < PAS_TRACE || i % PAS_TRACE == 0) && std::isfinite(p[0]) &&
          std::isfinite(p[1]))
        points.push_back({a, p[0], p[1]});
    };

    // try DANS la boucle : un pas qui échoue n'empêche pas d'essayer les
    // suivants. Seules Divergence et NonConvergence sont attendues ici,
    // toute autre exception remonte jusqu'à main.
    try {
      const mnp::Vector p =
          mnp::gradientPasfixe(x0, gradientRosenbrock, a, NB_MAX, observateur);
      std::cout << "minimum " << p << " en " << nb_iterations
                << " itérations\n";
    } catch (const mnp::Divergence &) {
      std::cout << "a divergé après " << nb_iterations << " itérations\n";
    } catch (const mnp::NonConvergence &) {
      std::cout << "pas convergé en " << nb_iterations << " itérations : "
                << "à " << std::scientific << std::setprecision(2)
                << (dernier - minimum).norme() << " de (1, 1), pente "
                << derniereNorme << "\n";
    }
  }

  // Combien d'itérations faudrait-il ? Près du minimum, la pente est
  // multipliée par 1 − a·λ_min à chaque pas : pour la faire passer de 1 à
  // PRECISION, il faut n = ln(PRECISION) / ln(1 − a·λ_min) pas.
  std::cout << "\nItérations prévues pour une pente divisée par 10⁹ "
               "(direction lente) :\n";
  for (const double a : pas) {
    std::cout << std::fixed << std::setprecision(4) << std::setw(8) << a
              << " : ";
    // au-delà de la limite, la direction rapide n'est plus contractée : la
    // prévision par λ_min n'a plus de sens
    if (a >= pasLimite) {
      std::cout << "aucune convergence prévue (a > 2 / λ_max)\n";
      continue;
    }
    const double facteur = 1 - a * lambdaMin;
    std::cout << std::setprecision(0) << std::log(1e-9) / std::log(facteur)
              << "  (sur " << NB_MAX << " permises)\n";
  }

  mnp::Matrix trajectoires(static_cast<int>(points.size()), 3);
  for (int i = 0; i < trajectoires.nbLignes(); i++)
    for (int j = 0; j < 3; j++)
      trajectoires(i, j) = points[i][j];

  std::filesystem::create_directories("sorties");
  mnp::Csv::matrixToCsv(sortie, trajectoires);
  std::cout << "\nTrajectoires écrites dans " << sortie << " (" << points.size()
            << " points)\n";
}

} // namespace

int main() {
  try {
    demo();
  } catch (const std::exception &e) {
    std::cerr << "rosenbrock : " << e.what() << "\n";
    return 1; // un script qui lance la démo voit l'échec
  }
  return 0;
}
