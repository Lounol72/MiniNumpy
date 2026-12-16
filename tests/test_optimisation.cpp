#include "outils.hpp"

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

// Le pas est un argument valide (> 0), mais la descente n'atteint jamais une
// pente presque nulle : runtime_error, et non invalid_argument.
TEST_CASE("Descente à pas fixe : pas trop grand, pas de convergence") {
  SUBCASE("le point s'éloigne de plus en plus, jusqu'à inf puis NaN") {
    CHECK_THROWS_AS(
        mnp::gradientPasfixe(mnp::Vector({0, 0}), gradientExemple, 0.2),
        std::runtime_error);
  }
  SUBCASE("le point oscille sans fin entre 0 et 6 : g(x) = (x - 3)², pas 1") {
    const auto gradient = [](const mnp::Vector &p) {
      return mnp::Vector({2 * (p[0] - 3)});
    };
    CHECK_THROWS_AS(mnp::gradientPasfixe(mnp::Vector({0}), gradient, 1),
                    std::runtime_error);
  }
}

} // TEST_SUITE("Optimisation")
