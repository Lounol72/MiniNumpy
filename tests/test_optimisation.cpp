#include "outils.hpp"

#include "mnp/Erreurs.hpp"
#include "mnp/Optimisation.hpp"

#include <limits>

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

  SUBCASE("non-convergence : 50 pas, donc 51 points examinés") {
    const auto gradient = [](const mnp::Vector &x) {
      return mnp::Vector({2 * (x[0] - 3)});
    };
    CHECK_THROWS_AS(
        mnp::gradientPasfixe(mnp::Vector({0}), gradient, 1, 50, noter),
        mnp::NonConvergence);
    CHECK(appels.size() == 51);
  }
}

// ---------------------------------------------------------------------------
// Méthode de Newton
// ---------------------------------------------------------------------------

TEST_CASE("Newton : une quadratique est résolue en un seul pas") {
  std::vector<int> iterations;
  const auto noter = [&iterations](int i, const mnp::Vector &, double) {
    iterations.push_back(i);
  };

  SUBCASE("f(x, y) = (x - 3)² + 10(y + 1)², hessienne diag(2, 20)") {
    const auto hessienne = [](const mnp::Vector &) {
      return mnp::Matrix({{2, 0}, {0, 20}});
    };
    const mnp::Vector p =
        mnp::methodeNewton(mnp::Vector({0, 0}), gradientExemple, hessienne, 1,
                           mnp::NB_MAX_ITERATION, noter);
    CHECK(distance(p, mnp::Vector({3, -1})) < 1e-12);
    // i = 0 en x0, i = 1 au minimum : un pas, puis le test d'arrêt
    CHECK(iterations == std::vector<int>({0, 1}));
  }

  SUBCASE("f(x) = ½xᵀAx − bᵀx, A non diagonale : le minimum est A⁻¹b") {
    // A = [[4, 1], [1, 3]], b = (1, 2) : A⁻¹b = (1/11, 7/11)
    const auto gradient = [](const mnp::Vector &x) {
      return mnp::Vector({4 * x[0] + x[1] - 1, x[0] + 3 * x[1] - 2});
    };
    const auto hessienne = [](const mnp::Vector &) {
      return mnp::Matrix({{4, 1}, {1, 3}});
    };
    const mnp::Vector p =
        mnp::methodeNewton(mnp::Vector({10, -10}), gradient, hessienne, 1,
                           mnp::NB_MAX_ITERATION, noter);
    CHECK(distance(p, mnp::Vector({1.0 / 11, 7.0 / 11})) < 1e-12);
    CHECK(iterations.size() == 2);
  }
}

TEST_CASE("Newton : en 1D, la hessienne est une matrice 1×1") {
  SUBCASE("√2 comme zéro de x² − 2 (dérivée 2x)") {
    const auto g = [](const mnp::Vector &x) {
      return mnp::Vector({x[0] * x[0] - 2});
    };
    const auto dg = [](const mnp::Vector &x) {
      return mnp::Matrix({{2 * x[0]}});
    };
    const mnp::Vector p = mnp::methodeNewton(mnp::Vector({1}), g, dg);
    REQUIRE(p.size() == 1);
    CHECK(std::fabs(p[0] - std::sqrt(2.0)) < 1e-9);
  }

  // f(x) = x⁴ : en 0, gradient et hessienne sont nuls tous les deux
  const auto gradient = [](const mnp::Vector &x) {
    return mnp::Vector({4 * x[0] * x[0] * x[0]});
  };
  const auto hessienne = [](const mnp::Vector &x) {
    return mnp::Matrix({{12 * x[0] * x[0]}});
  };

  SUBCASE("x⁴ en partant de 0 : renvoyé sans calculer la hessienne") {
    // la hessienne y est singulière : si elle était résolue avant le test
    // d'arrêt, on aurait une domain_error au lieu de la solution
    int appels = 0;
    const mnp::Vector p = mnp::methodeNewton(
        mnp::Vector({0}), gradient, hessienne, 1, mnp::NB_MAX_ITERATION,
        [&appels](int, const mnp::Vector &, double) { appels++; });
    CHECK(p[0] == 0);
    CHECK(appels == 1);
  }
  SUBCASE("x⁴ en partant de 1 : chaque pas multiplie x par 2/3") {
    // convergence lente (linéaire) : le minimum n'est pas « simple »
    const mnp::Vector p = mnp::methodeNewton(mnp::Vector({1}), gradient,
                                             hessienne);
    CHECK(std::fabs(p[0]) < 1e-3);
  }
}

TEST_CASE("Newton : Rosenbrock, là où la descente à pas fixe peine") {
  const auto gradient = [](const mnp::Vector &p) {
    const double x = p[0];
    const double y = p[1];
    return mnp::Vector(
        {-2 + 2 * x + 400 * x * x * x - 400 * x * y, 200 * (y - x * x)});
  };
  const auto hessienne = [](const mnp::Vector &p) {
    const double x = p[0];
    const double y = p[1];
    return mnp::Matrix(
        {{2 + 1200 * x * x - 400 * y, -400 * x}, {-400 * x, 200}});
  };
  int appels = 0;
  const mnp::Vector p = mnp::methodeNewton(
      mnp::Vector({-1.2, 1}), gradient, hessienne, 1, mnp::NB_MAX_ITERATION,
      [&appels](int, const mnp::Vector &, double) { appels++; });
  CHECK(distance(p, mnp::Vector({1, 1})) < 1e-6);
  // la descente à pas fixe (0,0019) en demande plus de 10 000
  CHECK(appels < 20);
}

TEST_CASE("Newton : cherche ∇f = 0, pas forcément un minimum") {
  // f(x, y) = ln(y + 1) + xy (annale de Maths IA) : un seul point critique,
  // (−1, 0), et c'est un point col (det H = −1 < 0)
  const auto gradient = [](const mnp::Vector &p) {
    return mnp::Vector({p[1], 1 / (p[1] + 1) + p[0]});
  };
  const auto hessienne = [](const mnp::Vector &p) {
    const double u = p[1] + 1;
    return mnp::Matrix({{0, 1}, {1, -1 / (u * u)}});
  };
  const mnp::Vector p =
      mnp::methodeNewton(mnp::Vector({-0.9, 0.1}), gradient, hessienne);
  CHECK(distance(p, mnp::Vector({-1, 0})) < 1e-6);
}

TEST_CASE("Newton amorti : a < 1, plus de pas, même solution") {
  // sur une quadratique, chaque pas d'amortissement a multiplie l'écart
  // à la solution par 1 − a
  const auto hessienne = [](const mnp::Vector &) {
    return mnp::Matrix({{2, 0}, {0, 20}});
  };
  int appels = 0;
  const mnp::Vector p = mnp::methodeNewton(
      mnp::Vector({0, 0}), gradientExemple, hessienne, 0.5,
      mnp::NB_MAX_ITERATION,
      [&appels](int, const mnp::Vector &, double) { appels++; });
  CHECK(distance(p, mnp::Vector({3, -1})) < 1e-6);
  CHECK(appels > 2);
}

TEST_CASE("Newton : arguments invalides") {
  const auto hessienne = [](const mnp::Vector &) {
    return mnp::Matrix({{2, 0}, {0, 20}});
  };
  const mnp::Vector x0({0, 0});

  SUBCASE("a nul ou négatif") {
    CHECK_THROWS_AS(mnp::methodeNewton(x0, gradientExemple, hessienne, 0),
                    std::invalid_argument);
    CHECK_THROWS_AS(mnp::methodeNewton(x0, gradientExemple, hessienne, -1),
                    std::invalid_argument);
  }
  SUBCASE("nombre maximal d'itérations nul ou négatif") {
    CHECK_THROWS_AS(mnp::methodeNewton(x0, gradientExemple, hessienne, 1, 0),
                    std::invalid_argument);
    CHECK_THROWS_AS(mnp::methodeNewton(x0, gradientExemple, hessienne, 1, -1),
                    std::invalid_argument);
  }
  SUBCASE("hessienne qui n'a pas la taille de x") {
    const auto hessienne3 = [](const mnp::Vector &) {
      return mnp::Matrix::identity(3);
    };
    CHECK_THROWS_AS(mnp::methodeNewton(x0, gradientExemple, hessienne3),
                    std::invalid_argument);
  }
  SUBCASE("hessienne non carrée") {
    const auto hessienne23 = [](const mnp::Vector &) {
      return mnp::Matrix::zeros(2, 3);
    };
    CHECK_THROWS_AS(mnp::methodeNewton(x0, gradientExemple, hessienne23),
                    std::invalid_argument);
  }
}

TEST_CASE("Newton : échecs en cours de route") {
  std::vector<double> normes;
  const auto noter = [&normes](int, const mnp::Vector &, double norme) {
    normes.push_back(norme);
  };

  SUBCASE("hessienne singulière avant la solution : domain_error") {
    // f(x, y) = (x − 3)² ne dépend pas de y : H = [[2, 0], [0, 0]], et tout
    // le segment x = 3 est minimum
    const auto gradient = [](const mnp::Vector &p) {
      return mnp::Vector({2 * (p[0] - 3), 0});
    };
    const auto hessienne = [](const mnp::Vector &) {
      return mnp::Matrix({{2, 0}, {0, 0}});
    };
    CHECK_THROWS_AS(mnp::methodeNewton(mnp::Vector({0, 0}), gradient,
                                       hessienne, 1, mnp::NB_MAX_ITERATION,
                                       noter),
                    std::domain_error);
    // l'observateur a vu x0 avant l'exception
    CHECK(normes.size() == 1);
  }

  SUBCASE("gradient NaN : Divergence, vue par l'observateur") {
    // f(x) = x·ln x − x : f′ = ln x, f″ = 1/x, minimum en 1. Depuis 5, le
    // premier pas mène à 5 − 5·ln 5 < 0, où ln n'est pas défini
    const auto gradient = [](const mnp::Vector &x) {
      return mnp::Vector({std::log(x[0])});
    };
    const auto hessienne = [](const mnp::Vector &x) {
      return mnp::Matrix({{1 / x[0]}});
    };
    CHECK_THROWS_AS(mnp::methodeNewton(mnp::Vector({5}), gradient, hessienne,
                                       1, mnp::NB_MAX_ITERATION, noter),
                    mnp::Divergence);
    REQUIRE(normes.size() == 2);
    CHECK(std::isfinite(normes[0]));
    CHECK_FALSE(std::isfinite(normes[1]));

    // depuis 2, le premier pas reste positif : le même Newton converge
    const mnp::Vector p =
        mnp::methodeNewton(mnp::Vector({2}), gradient, hessienne);
    CHECK(std::fabs(p[0] - 1) < 1e-9);
  }

  SUBCASE("trop peu d'itérations : NonConvergence") {
    // amorti à 0,5, l'écart ne fait que diminuer de moitié à chaque pas
    const auto hessienne = [](const mnp::Vector &) {
      return mnp::Matrix({{2, 0}, {0, 20}});
    };
    CHECK_THROWS_AS(mnp::methodeNewton(mnp::Vector({0, 0}), gradientExemple,
                                       hessienne, 0.5, 5, noter),
                    mnp::NonConvergence);
    CHECK(normes.size() == 6); // x0 + un point par pas
  }
}

// Retours de relecture de la PR #19
TEST_CASE("Le point atteint par le dernier pas autorisé est testé") {
  SUBCASE("Newton : une quadratique avec nbMaxIterations = 1") {
    const auto hessienne = [](const mnp::Vector &) {
      return mnp::Matrix({{2, 0}, {0, 20}});
    };
    const mnp::Vector p = mnp::methodeNewton(mnp::Vector({0, 0}),
                                             gradientExemple, hessienne, 1, 1);
    CHECK(distance(p, mnp::Vector({3, -1})) < 1e-12);
  }
  SUBCASE("descente : g(x) = (x − 3)² avec a = 0,5 atteint 3 en un pas") {
    const auto gradient = [](const mnp::Vector &p) {
      return mnp::Vector({2 * (p[0] - 3)});
    };
    const mnp::Vector p =
        mnp::gradientPasfixe(mnp::Vector({0}), gradient, 0.5, 1);
    CHECK(distance(p, mnp::Vector({3})) < 1e-12);
  }
}

TEST_CASE("Un pas NaN est refusé") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const auto hessienne = [](const mnp::Vector &) {
    return mnp::Matrix({{2, 0}, {0, 20}});
  };
  const mnp::Vector x0({0, 0});
  CHECK_THROWS_AS(mnp::gradientPasfixe(x0, gradientExemple, nan),
                  std::invalid_argument);
  CHECK_THROWS_AS(mnp::methodeNewton(x0, gradientExemple, hessienne, nan),
                  std::invalid_argument);
}

TEST_CASE("Un gradient qui n'a pas la taille de x est refusé") {
  const mnp::Vector x0({0, 0});
  // gradient et hessienne cohérents entre eux, mais en 3D pour un x en 2D :
  // la LU ne voit rien, seule la comparaison avec x le détecte
  const auto gradient3 = [](const mnp::Vector &) {
    return mnp::Vector({1, 1, 1});
  };
  const auto hessienne3 = [](const mnp::Vector &) {
    return mnp::Matrix::identity(3);
  };
  const auto gradient1 = [](const mnp::Vector &) {
    return mnp::Vector({1});
  };
  const auto hessienne1 = [](const mnp::Vector &) {
    return mnp::Matrix::identity(1);
  };

  SUBCASE("Newton, gradient trop grand") {
    CHECK_THROWS_AS(mnp::methodeNewton(x0, gradient3, hessienne3),
                    std::invalid_argument);
  }
  SUBCASE("Newton, gradient trop petit") {
    CHECK_THROWS_AS(mnp::methodeNewton(x0, gradient1, hessienne1),
                    std::invalid_argument);
  }
  SUBCASE("descente, gradient trop grand ou trop petit") {
    CHECK_THROWS_AS(mnp::gradientPasfixe(x0, gradient3, 0.1),
                    std::invalid_argument);
    CHECK_THROWS_AS(mnp::gradientPasfixe(x0, gradient1, 0.1),
                    std::invalid_argument);
  }
}

} // TEST_SUITE("Optimisation")
