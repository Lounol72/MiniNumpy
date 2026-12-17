#include "outils.hpp"

#include "mnp/Erreurs.hpp"
#include "mnp/Optimisation.hpp"

// Tous les appels n'utilisent que trois arguments (x0, gradient, pas) : les
// paramètres d'arrêt éventuels doivent donc avoir des valeurs par défaut.

namespace {

// f(x, y) = (x - 3)² + 10(y + 1)², minimum en (3, -1)
mnp::Vector gradientExemple(const mnp::Vector &p) {
  return mnp::Vector({2 * (p[0] - 3), 20 * (p[1] + 1)});
}

// Distance euclidienne entre le point obtenu et le minimum attendu
double distance(const mnp::Vector &a, const mnp::Vector &b) {
  return (a - b).norme();
}

} // namespace

TEST_SUITE("Optimisation") {

TEST_CASE("Descente à pas fixe : f(x, y) = (x - 3)² + 10(y + 1)²") {
  const mnp::Vector minimum({3, -1});

  SUBCASE("depuis (0, 0)") {
    const mnp::Vector p =
        mnp::gradientPasfixe(mnp::Vector({0, 0}), gradientExemple, 0.05);
    REQUIRE(p.size() == 2);
    CHECK(distance(p, minimum) < 1e-6);
  }
  SUBCASE("depuis un point éloigné, de l'autre côté du minimum") {
    const mnp::Vector p =
        mnp::gradientPasfixe(mnp::Vector({50, 20}), gradientExemple, 0.05);
    CHECK(distance(p, minimum) < 1e-6);
  }
  SUBCASE("avec un pas plus petit : plus lent, mais même minimum") {
    const mnp::Vector p =
        mnp::gradientPasfixe(mnp::Vector({0, 0}), gradientExemple, 0.02);
    CHECK(distance(p, minimum) < 1e-6);
  }
  SUBCASE("en partant du minimum, on n'en bouge pas") {
    const mnp::Vector p =
        mnp::gradientPasfixe(minimum, gradientExemple, 0.05);
    CHECK(distance(p, minimum) < 1e-12);
  }
}

TEST_CASE("Descente à pas fixe : la dimension est celle de x0") {
  SUBCASE("1D : g(x) = (x - 3)²") {
    const auto gradient = [](const mnp::Vector &p) {
      return mnp::Vector({2 * (p[0] - 3)});
    };
    const mnp::Vector p =
        mnp::gradientPasfixe(mnp::Vector({0}), gradient, 0.1);
    REQUIRE(p.size() == 1);
    CHECK(distance(p, mnp::Vector({3})) < 1e-6);
  }
  SUBCASE("3D : somme des (x_i - c_i)²") {
    const mnp::Vector c({1, -2, 0.5});
    const auto gradient = [&c](const mnp::Vector &p) { return 2 * (p - c); };
    const mnp::Vector p =
        mnp::gradientPasfixe(mnp::Vector::zeros(3), gradient, 0.1);
    REQUIRE(p.size() == 3);
    CHECK(distance(p, c) < 1e-6);
  }
}

TEST_CASE("Descente à pas fixe : pas invalide") {
  const mnp::Vector x0({0, 0});
  CHECK_THROWS_AS(mnp::gradientPasfixe(x0, gradientExemple, 0),
                  std::invalid_argument);
  CHECK_THROWS_AS(mnp::gradientPasfixe(x0, gradientExemple, -0.05),
                  std::invalid_argument);
}

TEST_CASE("Descente à pas fixe : nombre maximal d'itérations") {
  const mnp::Vector x0({0, 0});
  const mnp::Vector minimum({3, -1});

  SUBCASE("nul ou négatif : invalid_argument") {
    CHECK_THROWS_AS(mnp::gradientPasfixe(x0, gradientExemple, 0.05, 0),
                    std::invalid_argument);
    CHECK_THROWS_AS(mnp::gradientPasfixe(x0, gradientExemple, 0.05, -1),
                    std::invalid_argument);
  }
  SUBCASE("trop petit : NonConvergence, alors que la descente converge") {
    // à 0,05, il faut 215 itérations depuis (0, 0) (voir apps/descente.cpp)
    CHECK_THROWS_AS(mnp::gradientPasfixe(x0, gradientExemple, 0.05, 100),
                    mnp::NonConvergence);
    const mnp::Vector p = mnp::gradientPasfixe(x0, gradientExemple, 0.05, 215);
    CHECK(distance(p, minimum) < 1e-6);
  }
  SUBCASE("un seul appel suffit si on part du minimum") {
    const mnp::Vector p =
        mnp::gradientPasfixe(minimum, gradientExemple, 0.05, 1);
    CHECK(distance(p, minimum) < 1e-12);
  }
  SUBCASE("plus grand que la valeur par défaut : Rosenbrock converge") {
    // f(x, y) = (1 − x)² + 100(y − x²)², minimum en (1, 1), vallée étroite :
    // 10 000 itérations ne suffisent pas avec ce pas (voir apps/rosenbrock.cpp)
    const auto gradientRosenbrock = [](const mnp::Vector &p) {
      const double x = p[0];
      const double y = p[1];
      return mnp::Vector(
          {-2 + 2 * x + 400 * x * x * x - 400 * x * y, 200 * (y - x * x)});
    };
    const mnp::Vector depart({-1.2, 1});
    CHECK_THROWS_AS(mnp::gradientPasfixe(depart, gradientRosenbrock, 0.0019),
                    mnp::NonConvergence);
    const mnp::Vector p =
        mnp::gradientPasfixe(depart, gradientRosenbrock, 0.0019, 100000);
    CHECK(distance(p, mnp::Vector({1, 1})) < 1e-6);
  }
}

// Le pas est un argument valide (> 0), mais la descente n'atteint jamais une
// pente presque nulle : Divergence ou NonConvergence, et non invalid_argument.
TEST_CASE("Descente à pas fixe : pas trop grand, pas de convergence") {
  SUBCASE("le point s'éloigne de plus en plus, jusqu'à inf : Divergence") {
    // en y, chaque pas multiplie l'écart au minimum par 1 − 20·0,2 = −3
    CHECK_THROWS_AS(
        mnp::gradientPasfixe(mnp::Vector({0, 0}), gradientExemple, 0.2),
        mnp::Divergence);
  }
  SUBCASE("|1 − 20a| = 2 : divergence bien avant NB_MAX_ITERATION") {
    CHECK_THROWS_AS(
        mnp::gradientPasfixe(mnp::Vector({0, 0}), gradientExemple, 0.15),
        mnp::Divergence);
  }
  SUBCASE("le point oscille sans fin entre 0 et 6 : NonConvergence") {
    const auto gradient = [](const mnp::Vector &p) {
      return mnp::Vector({2 * (p[0] - 3)});
    };
    // les valeurs restent finies : ce n'est pas une Divergence
    CHECK_THROWS_AS(mnp::gradientPasfixe(mnp::Vector({0}), gradient, 1),
                    mnp::NonConvergence);
  }
}

// L'observateur reçoit (i, x, ‖∇f(x)‖) à chaque itération, avant les tests
// d'arrêt : il voit x0, le point renvoyé, et le point où la descente diverge.
TEST_CASE("Descente à pas fixe : observateur") {
  struct Appel {
    int i;
    mnp::Vector x;
    double norme;
  };
  std::vector<Appel> appels;
  const auto noter = [&appels](int i, const mnp::Vector &x, double norme) {
    appels.push_back({i, x, norme});
  };

  SUBCASE("en partant du minimum : un seul appel, i = 0, pente nulle") {
    const mnp::Vector minimum({3, -1});
    mnp::gradientPasfixe(minimum, gradientExemple, 0.05, mnp::NB_MAX_ITERATION,
                         noter);
    REQUIRE(appels.size() == 1);
    CHECK(appels[0].i == 0);
    CHECK(distance(appels[0].x, minimum) < 1e-12);
    CHECK(appels[0].norme < mnp::PRECISION);
  }

  SUBCASE("depuis (0, 0) : du départ jusqu'au point renvoyé") {
    const mnp::Vector x0({0, 0});
    const mnp::Vector p =
        mnp::gradientPasfixe(x0, gradientExemple, 0.05, mnp::NB_MAX_ITERATION,
                             noter);
    REQUIRE(appels.size() >= 2);

    // les numéros se suivent sans trou, à partir de 0
    for (size_t k = 0; k < appels.size(); k++)
      CHECK(appels[k].i == static_cast<int>(k));

    // premier appel : x0 et sa pente ; dernier : le point renvoyé
    CHECK(distance(appels.front().x, x0) < 1e-12);
    CHECK(appels.front().norme == doctest::Approx(gradientExemple(x0).norme()));
    CHECK(distance(appels.back().x, p) < 1e-12);

    // la norme reçue est celle du point reçu, pas celle du point d'avant
    for (const Appel &a : appels)
      CHECK(a.norme == doctest::Approx(gradientExemple(a.x).norme()));

    // seul le dernier point passe sous PRECISION : c'est lui qui arrête
    CHECK(appels.back().norme < mnp::PRECISION);
    for (size_t k = 0; k + 1 < appels.size(); k++)
      CHECK(appels[k].norme >= mnp::PRECISION);
  }

  SUBCASE("divergence : appelé jusqu'au point qui diverge, puis exception") {
    CHECK_THROWS_AS(
        mnp::gradientPasfixe(mnp::Vector({0, 0}), gradientExemple, 0.2,
                             mnp::NB_MAX_ITERATION, noter),
        mnp::Divergence);
    REQUIRE(appels.size() >= 2);
    CHECK_FALSE(std::isfinite(appels.back().norme));
    for (size_t k = 0; k + 1 < appels.size(); k++)
      CHECK(std::isfinite(appels[k].norme));
  }

  SUBCASE("non-convergence : un appel par itération, nbMaxIterations en tout") {
    const auto gradient = [](const mnp::Vector &x) {
      return mnp::Vector({2 * (x[0] - 3)});
    };
    CHECK_THROWS_AS(
        mnp::gradientPasfixe(mnp::Vector({0}), gradient, 1, 50, noter),
        mnp::NonConvergence);
    CHECK(appels.size() == 50);
  }
}

} // TEST_SUITE("Optimisation")
