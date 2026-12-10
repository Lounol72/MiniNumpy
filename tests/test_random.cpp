// Tests : mnp::Random (uniforme, normale, graine) et Matrix::random
//
// Tester de l'aléatoire, c'est soit fixer la graine (même graine -> même
// suite), soit tester des propriétés statistiques. Pour ces dernières, la
// graine est fixée aussi : le test donne toujours le même résultat, et la
// tolérance vaut 5 écarts-types de l'estimateur (un tirage honnête sort de
// cette marge avec une probabilité d'environ 6 sur 10⁷).
#include "mnp/Random.hpp"
#include "mnp/Utils.hpp"
#include "outils.hpp"
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace {
// n tirages uniformes sur [a, b[
std::vector<double> tirerUniforme(mnp::Random &rng, int n, double a, double b) {
  std::vector<double> v;
  v.reserve(n);
  for (int i = 0; i < n; ++i)
    v.push_back(rng.uniforme(a, b));
  return v;
}

// n tirages selon N(mu, sigma²)
std::vector<double> tirerNormale(mnp::Random &rng, int n, double mu,
                                 double sigma) {
  std::vector<double> v;
  v.reserve(n);
  for (int i = 0; i < n; ++i)
    v.push_back(rng.normale(mu, sigma));
  return v;
}
} // namespace

TEST_SUITE("Random") {

  TEST_CASE("Graine et reproductibilité") {
    SUBCASE("même graine -> même suite") {
      auto r1 = mnp::Random::graine(42);
      auto r2 = mnp::Random::graine(42);
      for (int i = 0; i < 1000; ++i)
        CHECK(r1.uniforme(0, 1) == r2.uniforme(0, 1));
    }

    SUBCASE("graines différentes -> suites différentes") {
      auto r1 = mnp::Random::graine(42);
      auto r2 = mnp::Random::graine(43);
      CHECK(tirerUniforme(r1, 10, 0, 1) != tirerUniforme(r2, 10, 0, 1));
    }

    SUBCASE("getGraine renvoie la graine imposée") {
      CHECK(mnp::Random::graine(42).getGraine() == 42u);
      CHECK(mnp::Random::graine(0).getGraine() == 0u);
      // au-delà de 2³¹ − 1 : la graine tient dans un unsigned int
      CHECK(mnp::Random::graine(4000000000u).getGraine() == 4000000000u);
    }

    SUBCASE("getGraine ne change pas au fil des tirages") {
      auto r = mnp::Random::graine(7);
      tirerUniforme(r, 100, 0, 1);
      CHECK(r.getGraine() == 7u);
    }

    SUBCASE("un Random() se rejoue avec graine(getGraine())") {
      mnp::Random r;
      auto rejeu = mnp::Random::graine(r.getGraine());
      CHECK(tirerUniforme(r, 100, 0, 1) == tirerUniforme(rejeu, 100, 0, 1));
    }

    SUBCASE("deux Random() ont des suites différentes") {
      // random_device : deux graines égales arrivent avec une probabilité
      // de 1 sur 2³², négligeable
      mnp::Random r1, r2;
      CHECK(tirerUniforme(r1, 10, 0, 1) != tirerUniforme(r2, 10, 0, 1));
    }

    SUBCASE("uniforme et normale partagent la même suite") {
      // les deux tirent dans le même moteur : intercaler une normale décale
      // la suite des uniformes
      auto r1 = mnp::Random::graine(5);
      auto r2 = mnp::Random::graine(5);
      r1.normale(0, 1);
      CHECK(r1.uniforme(0, 1) != r2.uniforme(0, 1));
    }
  }

  TEST_CASE("Copie interdite, déplacement autorisé") {
    // vérifié à la compilation : si quelqu'un remet la copie, ce fichier ne
    // compile plus
    static_assert(!std::is_copy_constructible_v<mnp::Random>);
    static_assert(!std::is_copy_assignable_v<mnp::Random>);
    static_assert(std::is_move_constructible_v<mnp::Random>);
    static_assert(std::is_move_assignable_v<mnp::Random>);

    SUBCASE("le déplacement garde la graine et la suite") {
      auto source = mnp::Random::graine(42);
      auto temoin = mnp::Random::graine(42);
      mnp::Random deplace = std::move(source);
      CHECK(deplace.getGraine() == 42u);
      CHECK(tirerUniforme(deplace, 10, 0, 1) == tirerUniforme(temoin, 10, 0, 1));
    }

    SUBCASE("réaffecter un générateur par déplacement") {
      auto r = mnp::Random::graine(1);
      r = mnp::Random::graine(2);
      auto temoin = mnp::Random::graine(2);
      CHECK(r.getGraine() == 2u);
      CHECK(r.uniforme(0, 1) == temoin.uniforme(0, 1));
    }
  }

  // U([a, b[) : moyenne (a + b) / 2, variance (b − a)² / 12
  TEST_CASE("Loi uniforme") {
    auto rng = mnp::Random::graine(2026);

    SUBCASE("toutes les valeurs sont dans [a, b[") {
      for (double x : tirerUniforme(rng, 100000, 2, 5)) {
        CHECK(x >= 2);
        CHECK(x < 5);
      }
    }

    SUBCASE("intervalle négatif et très petit") {
      for (double x : tirerUniforme(rng, 1000, -1e-9, 1e-9)) {
        CHECK(x >= -1e-9);
        CHECK(x < 1e-9);
      }
    }

    SUBCASE("moyenne proche de (a + b) / 2") {
      // écart-type de la moyenne : (b − a) / √12 / √n = 3 / √12 / √10⁵
      // ≈ 0,0027 ; tolérance 5 fois plus
      const int n = 100000;
      const double tol = 5 * 3 / std::sqrt(12.0) / std::sqrt(n);
      CHECK(std::abs(mnp::moyenne(tirerUniforme(rng, n, 2, 5)) - 3.5) < tol);
    }

    SUBCASE("écart-type proche de (b − a) / √12") {
      // U([0, 1[) : σ = 1/√12 ≈ 0,2887 ; l'écart-type de l'estimateur est
      // d'environ 0,0006 pour n = 10⁵, la tolérance 0,003 fait 5 fois plus
      const double s = mnp::ecartType(tirerUniforme(rng, 100000, 0, 1));
      CHECK(std::abs(s - 1 / std::sqrt(12.0)) < 0.003);
    }

    SUBCASE("les deux moitiés de l'intervalle sont aussi fréquentes") {
      // nombre de tirages < 0,5 : loi binomiale (n, 1/2), écart-type
      // √n / 2 ≈ 158 pour n = 10⁵
      const int n = 100000;
      int bas = 0;
      for (double x : tirerUniforme(rng, n, 0, 1))
        bas += x < 0.5;
      CHECK(std::abs(bas - n / 2) < 5 * std::sqrt(n) / 2);
    }

    SUBCASE("a >= b : invalid_argument") {
      CHECK_THROWS_AS(rng.uniforme(5, 2), std::invalid_argument);
      CHECK_THROWS_AS(rng.uniforme(3, 3), std::invalid_argument);
    }
  }

  // N(mu, sigma²) : moyenne mu, écart-type sigma
  TEST_CASE("Loi normale") {
    auto rng = mnp::Random::graine(2026);
    const int n = 100000;

    SUBCASE("moyenne proche de mu") {
      // écart-type de la moyenne : sigma / √n = 2 / √10⁵ ≈ 0,0063
      const double tol = 5 * 2 / std::sqrt(n);
      CHECK(std::abs(mnp::moyenne(tirerNormale(rng, n, 10, 2)) - 10) < tol);
    }

    SUBCASE("écart-type proche de sigma") {
      // écart-type de l'estimateur : ≈ sigma / √(2n) ≈ 0,0045
      const double tol = 5 * 2 / std::sqrt(2.0 * n);
      CHECK(std::abs(mnp::ecartType(tirerNormale(rng, n, 10, 2)) - 2) < tol);
    }

    SUBCASE("environ 68 % des valeurs à moins d'un sigma") {
      // P(|X − mu| < sigma) = 0,6827 ; proportion binomiale, écart-type
      // √(p(1 − p) / n) ≈ 0,0015
      int dedans = 0;
      for (double x : tirerNormale(rng, n, 0, 1))
        dedans += std::abs(x) < 1;
      CHECK(std::abs(static_cast<double>(dedans) / n - 0.6827) < 0.0075);
    }

    SUBCASE("symétrique autour de mu") {
      int dessus = 0;
      for (double x : tirerNormale(rng, n, -3, 0.5))
        dessus += x > -3;
      CHECK(std::abs(dessus - n / 2) < 5 * std::sqrt(n) / 2);
    }

    SUBCASE("sigma <= 0 : invalid_argument") {
      CHECK_THROWS_AS(rng.normale(0, 0), std::invalid_argument);
      CHECK_THROWS_AS(rng.normale(0, -1), std::invalid_argument);
    }
  }
}

// Matrix::random et Matrix::normale reçoivent le générateur par référence :
// celui de l'appelant avance d'un appel à l'autre, et tout se rejoue avec
// sa graine.
TEST_SUITE("Matrix::random") {

  TEST_CASE("Matrice uniforme sur [0, 1[") {
    using mnp::Matrix;
    using mnp::Random;

    SUBCASE("bonnes dimensions") {
      auto rng = Random::graine(42);
      auto mat = Matrix::random(3, 5, rng);
      CHECK(mat.nbLignes() == 3);
      CHECK(mat.nbColonne() == 5);
    }

    SUBCASE("une seule ligne ou une seule colonne") {
      auto rng = Random::graine(1);
      CHECK(Matrix::random(1, 4, rng).nbColonne() == 4);
      CHECK(Matrix::random(4, 1, rng).nbLignes() == 4);
    }

    SUBCASE("toutes les valeurs sont dans [0, 1[") {
      auto rng = Random::graine(42);
      auto mat = Matrix::random(50, 40, rng);
      for (double x : mat) {
        CHECK(x >= 0);
        CHECK(x < 1);
      }
    }

    SUBCASE("même graine -> même matrice") {
      auto r1 = Random::graine(42);
      auto r2 = Random::graine(42);
      CHECK(Matrix::random(4, 4, r1) == Matrix::random(4, 4, r2));
    }

    SUBCASE("graines différentes -> matrices différentes") {
      auto r1 = Random::graine(42);
      auto r2 = Random::graine(43);
      CHECK_FALSE(Matrix::random(4, 4, r1) == Matrix::random(4, 4, r2));
    }

    SUBCASE("mêmes valeurs que le générateur, ligne par ligne") {
      // la matrice est remplie dans l'ordre (0,0), (0,1), ..., (1,0), ...
      auto r1 = Random::graine(42);
      auto mat = Matrix::random(2, 3, r1);
      auto r2 = Random::graine(42);
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
          CHECK(mat(i, j) == r2.uniforme(0, 1));
    }

    SUBCASE("même générateur, deux appels : deux matrices différentes") {
      // le générateur de l'appelant avance : les poids de deux couches
      // tirées avec le même rng ne sont pas identiques
      auto rng = Random::graine(42);
      auto w1 = Matrix::random(3, 3, rng);
      auto w2 = Matrix::random(3, 3, rng);
      CHECK_FALSE(w1 == w2);
    }

    SUBCASE("deux appels avec un même rng se rejouent avec la même graine") {
      auto rng = Random::graine(42);
      auto w1 = Matrix::random(3, 3, rng);
      auto w2 = Matrix::random(3, 3, rng);
      auto rejeu = Random::graine(rng.getGraine());
      CHECK(Matrix::random(3, 3, rejeu) == w1);
      CHECK(Matrix::random(3, 3, rejeu) == w2);
    }

    SUBCASE("l'appel avance le générateur de m × n tirages") {
      auto r1 = Random::graine(9);
      auto r2 = Random::graine(9);
      Matrix::random(2, 5, r1);
      for (int k = 0; k < 10; ++k)
        r2.uniforme(0, 1);
      CHECK(r1.uniforme(0, 1) == r2.uniforme(0, 1));
    }

    SUBCASE("moyenne des valeurs proche de 1/2") {
      // 10⁴ valeurs : écart-type de la moyenne 1/√12/100 ≈ 0,0029
      auto rng = Random::graine(7);
      auto mat = Matrix::random(100, 100, rng);
      const std::vector<double> v(mat.begin(), mat.end());
      CHECK(std::abs(mnp::moyenne(v) - 0.5) < 0.015);
    }

    SUBCASE("dimensions invalides : invalid_argument") {
      auto rng = Random::graine(1);
      CHECK_THROWS_AS(Matrix::random(0, 3, rng), std::invalid_argument);
      CHECK_THROWS_AS(Matrix::random(3, -1, rng), std::invalid_argument);
    }
  }
}

// Matrix::normale(m, n, mu, sigma, gen) : chaque case suit N(mu, sigma²)
TEST_SUITE("Matrix::normale") {

  TEST_CASE("Matrice de loi normale") {
    using mnp::Matrix;
    using mnp::Random;

    SUBCASE("bonnes dimensions") {
      auto rng = Random::graine(42);
      auto mat = Matrix::normale(3, 5, 0, 1, rng);
      CHECK(mat.nbLignes() == 3);
      CHECK(mat.nbColonne() == 5);
    }

    SUBCASE("une seule ligne ou une seule colonne") {
      auto rng = Random::graine(1);
      CHECK(Matrix::normale(1, 4, 0, 1, rng).nbColonne() == 4);
      CHECK(Matrix::normale(4, 1, 0, 1, rng).nbLignes() == 4);
    }

    SUBCASE("même graine -> même matrice") {
      auto r1 = Random::graine(42);
      auto r2 = Random::graine(42);
      CHECK(Matrix::normale(4, 4, 10, 2, r1) ==
            Matrix::normale(4, 4, 10, 2, r2));
    }

    SUBCASE("graines différentes -> matrices différentes") {
      auto r1 = Random::graine(42);
      auto r2 = Random::graine(43);
      CHECK_FALSE(Matrix::normale(4, 4, 0, 1, r1) ==
                  Matrix::normale(4, 4, 0, 1, r2));
    }

    SUBCASE("mêmes valeurs que le générateur, ligne par ligne") {
      auto r1 = Random::graine(42);
      auto mat = Matrix::normale(2, 3, 10, 2, r1);
      auto r2 = Random::graine(42);
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
          CHECK(mat(i, j) == r2.normale(10, 2));
    }

    SUBCASE("même générateur, deux appels : deux matrices différentes") {
      auto rng = Random::graine(42);
      auto w1 = Matrix::normale(3, 3, 0, 1, rng);
      auto w2 = Matrix::normale(3, 3, 0, 1, rng);
      CHECK_FALSE(w1 == w2);
    }

    SUBCASE("deux appels avec un même rng se rejouent avec la même graine") {
      auto rng = Random::graine(42);
      auto w1 = Matrix::normale(3, 3, 0, 1, rng);
      auto w2 = Matrix::normale(3, 3, 0, 1, rng);
      auto rejeu = Random::graine(rng.getGraine());
      CHECK(Matrix::normale(3, 3, 0, 1, rejeu) == w1);
      CHECK(Matrix::normale(3, 3, 0, 1, rejeu) == w2);
    }

    SUBCASE("random puis normale avec le même rng : suites enchaînées") {
      // les deux fonctions tirent dans le même générateur, l'une après
      // l'autre : rejouer dans le même ordre redonne les mêmes matrices
      auto r1 = Random::graine(3);
      auto u1 = Matrix::random(2, 2, r1);
      auto n1 = Matrix::normale(2, 2, 0, 1, r1);
      auto r2 = Random::graine(3);
      CHECK(Matrix::random(2, 2, r2) == u1);
      CHECK(Matrix::normale(2, 2, 0, 1, r2) == n1);
    }

    SUBCASE("moyenne proche de mu, écart-type proche de sigma") {
      // 300 × 300 = 9·10⁴ valeurs de N(10, 2²) : écart-type de la moyenne
      // 2/300 ≈ 0,0067, de l'écart-type 2/√(2·9·10⁴) ≈ 0,0047 ; 5 fois plus
      auto rng = Random::graine(2026);
      auto mat = Matrix::normale(300, 300, 10, 2, rng);
      const std::vector<double> v(mat.begin(), mat.end());
      CHECK(std::abs(mnp::moyenne(v) - 10) < 5 * 2.0 / 300);
      CHECK(std::abs(mnp::ecartType(v) - 2) < 5 * 2 / std::sqrt(2 * 9e4));
    }

    SUBCASE("environ 68 % des valeurs à moins d'un sigma") {
      // 10⁴ valeurs : écart-type de la proportion √(0,68 × 0,32 / 10⁴)
      // ≈ 0,0047 ; tolérance 5 fois plus
      auto rng = Random::graine(11);
      auto mat = Matrix::normale(100, 100, -5, 0.5, rng);
      int dedans = 0;
      for (double x : mat)
        dedans += std::abs(x + 5) < 0.5;
      CHECK(std::abs(dedans / 1e4 - 0.6827) < 0.024);
    }

    SUBCASE("initialisation NNFS : 0,01 × N(0, 1) a un écart-type de 0,01") {
      auto rng = Random::graine(0);
      auto poids = Matrix::normale(100, 100, 0, 0.01, rng);
      const std::vector<double> v(poids.begin(), poids.end());
      CHECK(std::abs(mnp::ecartType(v) - 0.01) < 0.0005);
    }

    SUBCASE("sigma <= 0 : invalid_argument") {
      auto rng = Random::graine(1);
      CHECK_THROWS_AS(Matrix::normale(2, 2, 0, 0, rng), std::invalid_argument);
      CHECK_THROWS_AS(Matrix::normale(2, 2, 0, -1, rng), std::invalid_argument);
    }

    SUBCASE("dimensions invalides : invalid_argument") {
      auto rng = Random::graine(1);
      CHECK_THROWS_AS(Matrix::normale(0, 3, 0, 1, rng), std::invalid_argument);
      CHECK_THROWS_AS(Matrix::normale(3, -1, 0, 1, rng), std::invalid_argument);
    }
  }
}
