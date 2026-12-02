// Tests : mnp::solve (par LU) et mnp::pivotDeGauss (élimination directe)
#include "outils.hpp"

TEST_SUITE("Linalg") {

TEST_CASE("Systemes lineaires") {
  const mnp::Matrix systeme({{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}});
  const std::vector<double> vector_equal = {8, -11, -3};
  std::vector<double> v = {2, 3, -1};
  const auto x = mnp::solve(systeme, vector_equal);
  REQUIRE(x.size() == 3);
  CHECK(x[0] == doctest::Approx(2));
  CHECK(x[1] == doctest::Approx(3));
  CHECK(x[2] == doctest::Approx(-1));
}

TEST_CASE("Systemes lineaires : pivot partiel") {
  SUBCASE("pivot nul en (0, 0) : échange de lignes obligatoire") {
    // 0x + y = 1 ; x + y = 2  ->  x = 1, y = 1
    const auto x = mnp::solve(mnp::Matrix({{0, 1}, {1, 1}}), {1, 2});
    REQUIRE(x.size() == 2);
    CHECK(x[0] == doctest::Approx(1));
    CHECK(x[1] == doctest::Approx(1));
  }

  SUBCASE("meilleur pivot négatif : comparaison en valeur absolue") {
    // 0x + 2y = 4 ; -3x + y = -1  ->  x = 1, y = 2
    const auto x = mnp::solve(mnp::Matrix({{0, 2}, {-3, 1}}), {4, -1});
    REQUIRE(x.size() == 2);
    CHECK(x[0] == doctest::Approx(1));
    CHECK(x[1] == doctest::Approx(2));
  }

  SUBCASE("pivotDeGauss : les lignes sont échangées, résultat triangulaire") {
    mnp::Matrix m({{0, 1}, {1, 1}});
    mnp::pivotDeGauss(m); // sur place
    CHECK(m == mnp::Matrix({{1, 1}, {0, 1}}));
  }
}

TEST_CASE("Systemes lineaires : erreurs") {
  SUBCASE("matrice singulière 2x2 (L2 = 2 L1)") {
    CHECK_THROWS_AS(mnp::solve(mnp::Matrix({{1, 2}, {2, 4}}), {1, 2}),
                    std::domain_error);
  }

  SUBCASE("matrice singulière 3x3 : dernier pivot ~1e-16, pas exactement 0") {
    const mnp::Matrix m({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}});
    CHECK_THROWS_AS(mnp::solve(m, {1, 2, 3}), std::domain_error);
  }

  SUBCASE("colonne entièrement nulle") {
    CHECK_THROWS_AS(mnp::solve(mnp::Matrix({{0, 1}, {0, 2}}), {1, 2}),
                    std::domain_error);
  }

  SUBCASE("tailles incompatibles") {
    CHECK_THROWS_AS(mnp::solve(mnp::Matrix({{1, 2}, {3, 4}}), {1, 2, 3}),
                    std::invalid_argument);
    CHECK_THROWS_AS(mnp::solve(mnp::Matrix({{1, 2, 3}, {4, 5, 6}}), {1, 2}),
                    std::invalid_argument);
  }
}

} // TEST_SUITE("Linalg")
