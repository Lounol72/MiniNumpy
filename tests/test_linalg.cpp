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

// regressionLineaire renvoie {a, b} pour la droite y = a x + b.
TEST_CASE("Regression lineaire") {
  SUBCASE("points alignés : on retrouve la droite exacte") {
    // y = 3x - 2
    const auto ab = mnp::regressionLineaire(
        fabriquer({{0, -2}, {1, 1}, {2, 4}, {3, 7}}));
    verifier_solution(ab, {3, -2});
  }

  SUBCASE("points non alignés : valeurs calculées à la main") {
    // x̄ = 1, ȳ = 2/3 ; cov = 1, var = 2  ->  a = 1/2, b = 2/3 - 1/2 = 1/6
    const auto ab =
        mnp::regressionLineaire(fabriquer({{0, 0}, {1, 1}, {2, 1}}));
    verifier_solution(ab, {0.5, 1.0 / 6.0});
  }

  SUBCASE("les 4 points du guide (section 1) : calcul à la main") {
    // Points (0, 1), (1, 3), (2, 4), (3, 4) ; x̄ = 1.5, ȳ = 3
    // Σ(x − x̄)(y − ȳ) = 3 + 0 + 0.5 + 1.5 = 5 ; Σ(x − x̄)² = 5
    // -> pente 5 / 5 = 1, ordonnée à l'origine 3 − 1 × 1.5 = 1.5
    const auto ab = mnp::regressionLineaire(
        fabriquer({{0, 1}, {1, 3}, {2, 4}, {3, 4}}));
    verifier_solution(ab, {1, 1.5});
  }

  SUBCASE("ordre des points sans importance") {
    const auto ab =
        mnp::regressionLineaire(fabriquer({{2, 1}, {0, 0}, {1, 1}}));
    verifier_solution(ab, {0.5, 1.0 / 6.0});
  }

  SUBCASE("droite horizontale : pente nulle") {
    const auto ab =
        mnp::regressionLineaire(fabriquer({{-1, 5}, {0, 5}, {4, 5}}));
    verifier_solution(ab, {0, 5});
  }

  SUBCASE("deux points : la droite passe par les deux") {
    const auto ab = mnp::regressionLineaire(fabriquer({{1, 2}, {3, 8}}));
    verifier_solution(ab, {3, -1});
  }
}

TEST_CASE("Regression lineaire : stabilite numerique") {
  SUBCASE("x très grands (1e9 + i) : E[x²] - E[x]² échouerait ici") {
    // y = 2x + 1 bruité de ±0.1. Décaler x ne change pas la pente :
    // sur x = 0..4 on trouve a = 2, b = 0.98 (calcul exact en fractions).
    std::vector<std::vector<double>> points;
    for (int i = 0; i < 5; i++) {
      const double bruit = (i % 2) ? 0.1 : -0.1;
      points.push_back({1e9 + i, 2.0 * i + 1 + bruit});
    }
    const auto ab = mnp::regressionLineaire(fabriquer(points));
    REQUIRE(ab.size() == 2);
    CHECK(ab[0] == doctest::Approx(2.0));
    // b est l'ordonnée en x = 0, à 1e9 des données : on vérifie plutôt
    // la valeur prédite au milieu des points, x = 1e9 + 2 -> y = 5 - 0.02.
    CHECK(ab[0] * (1e9 + 2) + ab[1] == doctest::Approx(4.98));
  }

  SUBCASE("x très rapprochés mais distincts : pas une droite verticale") {
    // y = 1000x + 1
    const auto ab = mnp::regressionLineaire(
        fabriquer({{0, 1}, {1e-4, 1.1}, {2e-4, 1.2}}));
    verifier_solution(ab, {1000, 1});
  }
}

TEST_CASE("Regression lineaire : erreurs") {
  SUBCASE("tous les x égaux : droite verticale, pas de forme ax + b") {
    CHECK_THROWS_AS(
        mnp::regressionLineaire(fabriquer({{2, 0}, {2, 1}, {2, 5}})),
        std::domain_error);
  }

  SUBCASE("x égaux et non nuls, nombre de points qui rend x̄ inexact") {
    std::vector<std::vector<double>> points;
    for (int i = 0; i < 7; i++)
      points.push_back({0.1, static_cast<double>(i)});
    CHECK_THROWS_AS(mnp::regressionLineaire(fabriquer(points)),
                    std::domain_error);
  }

  SUBCASE("un seul point : une infinité de droites") {
    CHECK_THROWS_AS(mnp::regressionLineaire(fabriquer({{1, 2}})),
                    std::domain_error);
  }

  SUBCASE("mauvais nombre de colonnes") {
    CHECK_THROWS_AS(mnp::regressionLineaire(fabriquer({{1, 2, 3}, {4, 5, 6}})),
                    std::domain_error);
  }
}

// moindresCarres(A, y) résout A^T A θ = A^T y : une colonne de A par
// « ingrédient » de la courbe, une ligne par point.
TEST_CASE("Moindres carres") {
  SUBCASE("droite : même résultat que regressionLineaire (3 points)") {
    // colonnes [x, 1] pour y = a x + b ; a = 1/2, b = 1/6 (carnet, ex. 5.10)
    const auto theta =
        mnp::moindresCarres(fabriquer({{0, 1}, {1, 1}, {2, 1}}), {0, 1, 1});
    verifier_solution(theta, {0.5, 1.0 / 6.0});
  }

  SUBCASE("droite : même résultat que regressionLineaire (points bruités)") {
    const std::vector<double> xs = {-2, -0.5, 1, 3, 4.5, 7};
    const std::vector<double> ys = {-3.1, 0.2, 2.8, 7.3, 9.9, 15.2};
    std::vector<std::vector<double>> points, lignesA;
    for (size_t i = 0; i < xs.size(); i++) {
      points.push_back({xs[i], ys[i]});
      lignesA.push_back({xs[i], 1});
    }
    verifier_solution(mnp::moindresCarres(fabriquer(lignesA), ys),
                      mnp::regressionLineaire(fabriquer(points)));
  }

  SUBCASE("parabole exacte : y = 2x² - x + 1") {
    // colonnes [x², x, 1]
    const auto theta = mnp::moindresCarres(
        fabriquer({{0, 0, 1}, {1, 1, 1}, {4, 2, 1}, {9, 3, 1}}),
        {1, 2, 7, 16});
    verifier_solution(theta, {2, -1, 1});
  }

  SUBCASE("autant de points que d'inconnues : la courbe passe par tous") {
    // 3 points, parabole : système carré, résidus nuls
    // (1,0), (2,3), (3,8) -> y = x² - 1
    const auto theta = mnp::moindresCarres(
        fabriquer({{1, 1, 1}, {4, 2, 1}, {9, 3, 1}}), {0, 3, 8});
    verifier_solution(theta, {1, 0, -1});
  }

  SUBCASE("résidu orthogonal aux colonnes : A^T (y - A θ) = 0") {
    // C'est la définition même des équations normales.
    const mnp::Matrix A = fabriquer({{1, 0}, {1, 1}, {1, 2}, {1, 4}});
    const std::vector<double> y = {1, 2, 2, 5};
    const auto theta = mnp::moindresCarres(A, y);
    for (int j = 0; j < A.nbColonne(); j++) {
      double produit = 0;
      for (int i = 0; i < A.nbLignes(); i++)
        produit += A(i, j) * (y[i] - (A(i, 0) * theta[0] + A(i, 1) * theta[1]));
      CAPTURE(j);
      CHECK(produit == doctest::Approx(0).epsilon(1e-12).scale(1));
    }
  }
}

TEST_CASE("Moindres carres : erreurs") {
  SUBCASE("y de mauvaise taille") {
    CHECK_THROWS_AS(
        mnp::moindresCarres(fabriquer({{0, 1}, {1, 1}, {2, 1}}), {0, 1}),
        std::invalid_argument);
  }

  SUBCASE("deux colonnes identiques : A^T A singulière") {
    CHECK_THROWS_AS(
        mnp::moindresCarres(fabriquer({{1, 1}, {2, 2}, {3, 3}}), {1, 2, 3}),
        std::domain_error);
  }

  SUBCASE("tous les x égaux, colonnes [x, 1] : droite verticale") {
    CHECK_THROWS_AS(
        mnp::moindresCarres(fabriquer({{2, 1}, {2, 1}, {2, 1}}), {0, 1, 5}),
        std::domain_error);
  }

  SUBCASE("moins de points que d'inconnues : une infinité de paraboles") {
    CHECK_THROWS_AS(mnp::moindresCarres(
                        fabriquer({{0, 0, 1}, {1, 1, 1}}), {1, 2}),
                    std::domain_error);
  }
}

} // TEST_SUITE("Linalg")
