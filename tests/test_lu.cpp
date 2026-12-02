// Tests : mnp::LuDecomposition
#include "outils.hpp"

TEST_SUITE("LU") {

// ==========================================================
// LuDecomposition : résolution de Ax = b
// ==========================================================


TEST_CASE("LU : résolution 2x2 avec échange de lignes obligatoire") {
  // Pivot nul en (0,0) : le pivot partiel doit échanger les lignes,
  // donc b doit être permuté avant la descente.
  mnp::LuDecomposition lu(fabriquer({{0, 1}, {1, 1}}));
  CHECK_FALSE(lu.estSinguliere());
  verifier_solution(lu.resoudre({1, 2}), {1, 1});
}

TEST_CASE("LU : résolution 3x3 sans échange, diagonale de U différente de 1") {
  // Le plus grand pivot est déjà sur la diagonale à chaque étape :
  // teste la descente (pas de division) et la remontée (division par U(i,i)).
  mnp::LuDecomposition lu(fabriquer({{4, 1, 2}, {1, 5, 1}, {2, 1, 6}}));
  verifier_solution(lu.resoudre({12, 14, 22}), {1, 2, 3});
}

TEST_CASE("LU : résolution 3x3 avec plusieurs échanges") {
  mnp::LuDecomposition lu(fabriquer({{1, 2, 3}, {4, 5, 6}, {7, 8, 10}}));
  verifier_solution(lu.resoudre({5, 11, 19}), {1, -1, 2});
}

TEST_CASE("LU : identité, la solution est b") {
  mnp::LuDecomposition lu(mnp::Matrix::identity(3));
  verifier_solution(lu.resoudre({7, -2, 0.5}), {7, -2, 0.5});
}

TEST_CASE("LU : A x retrouve b") {
  mnp::Matrix a = fabriquer({{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}});
  std::vector<double> b = {1, 0, 1};
  std::vector<double> x = mnp::LuDecomposition(a).resoudre(b);
  for (int i = 0; i < 3; i++) {
    double ligne = 0;
    for (int j = 0; j < 3; j++)
      ligne += a(i, j) * x[j];
    CAPTURE(i);
    CHECK(ligne == doctest::Approx(b[i]));
  }
}

TEST_CASE("LU : erreurs") {
  SUBCASE("matrice non carrée") {
    CHECK_THROWS_AS(mnp::LuDecomposition(fabriquer({{1, 2, 3}, {4, 5, 6}})),
                    std::invalid_argument);
  }
  SUBCASE("matrice singulière") {
    mnp::LuDecomposition lu(fabriquer({{1, 2}, {2, 4}}));
    CHECK(lu.estSinguliere());
    CHECK_THROWS_AS(lu.resoudre({1, 2}), std::domain_error);
  }
  SUBCASE("b de mauvaise taille") {
    mnp::LuDecomposition lu(fabriquer({{1, 2}, {3, 4}}));
    CHECK_THROWS_AS(lu.resoudre({1, 2, 3}), std::invalid_argument);
  }
}

TEST_CASE("LU : résolution matricielle AX = B") {
  mnp::Matrix a = fabriquer({{1, 2, 3}, {4, 5, 6}, {7, 8, 10}});
  mnp::LuDecomposition lu(a);

  SUBCASE(
      "chaque colonne de resoudre(B) = resoudre(b) sur cette colonne") {
    // K = 2 ≠ n = 3 : vérifie que les boucles parcourent bien les K colonnes
    mnp::Matrix b = fabriquer({{5, 6}, {11, 15}, {19, 25}});
    mnp::Matrix x = lu.resoudre(b);
    REQUIRE(x.nbLignes() == 3);
    REQUIRE(x.nbColonne() == 2);
    for (int k = 0; k < 2; k++) {
      std::vector<double> colonne =
          lu.resoudre(std::vector<double>{b(0, k), b(1, k), b(2, k)});
      for (int i = 0; i < 3; i++) {
        CAPTURE(i);
        CAPTURE(k);
        CHECK(x(i, k) == doctest::Approx(colonne[i]));
      }
    }
    // solutions connues : (1, -1, 2) et (1, 1, 1)
    CHECK(x(0, 0) == doctest::Approx(1));
    CHECK(x(1, 0) == doctest::Approx(-1));
    CHECK(x(2, 0) == doctest::Approx(2));
    CHECK(x(0, 1) == doctest::Approx(1));
    CHECK(x(1, 1) == doctest::Approx(1));
    CHECK(x(2, 1) == doctest::Approx(1));
  }

  SUBCASE("B = I donne l'inverse : A X = I") {
    mnp::Matrix x = lu.resoudre(mnp::Matrix::identity(3));
    CHECK((a * x).isIdentity());
  }

  SUBCASE("B avec plus de colonnes que de lignes (K = 4 > n)") {
    mnp::Matrix b = fabriquer({{5, 6, 1, 0}, {11, 15, 4, 0}, {19, 25, 7, 0}});
    mnp::Matrix x = lu.resoudre(b);
    CHECK(x(0, 2) == doctest::Approx(1)); // A·e0 = 1re colonne de A
    CHECK(x(1, 2) == doctest::Approx(0));
    CHECK(x(2, 2) == doctest::Approx(0));
    CHECK(x(0, 3) == doctest::Approx(0)); // b nul → x nul
  }

  SUBCASE("erreurs") {
    CHECK_THROWS_AS(lu.resoudre(mnp::Matrix(2, 1)), std::invalid_argument);
    mnp::LuDecomposition singuliere(fabriquer({{1, 2}, {2, 4}}));
    CHECK_THROWS_AS(singuliere.resoudre(mnp::Matrix(2, 1)), std::domain_error);
  }
}

// ==========================================================================
// LU : déterminant et inverse
// ==========================================================================


TEST_CASE("LU : déterminant") {
  SUBCASE("det(I) = 1") {
    CHECK(mnp::LuDecomposition(mnp::Matrix::identity(3)).determinant() ==
          doctest::Approx(1));
  }
  SUBCASE("triangulaire supérieure : produit de la diagonale, aucun échange") {
    mnp::LuDecomposition lu(fabriquer({{2, 1, 3}, {0, 3, 1}, {0, 0, 4}}));
    CHECK(lu.determinant() == doctest::Approx(24));
  }
  SUBCASE("un seul échange : le signe change") {
    mnp::LuDecomposition lu(fabriquer({{0, 1}, {1, 0}}));
    CHECK(lu.determinant() == doctest::Approx(-1));
  }
  SUBCASE("triangulaire inférieure : le pivot partiel échange, det inchangé") {
    // det = 1 × 3 × 6 ; le pivot partiel prend 4 puis 5 comme pivots,
    // donc le signe des échanges doit être compensé par la diagonale de U
    mnp::LuDecomposition lu(fabriquer({{1, 0, 0}, {2, 3, 0}, {4, 5, 6}}));
    CHECK(lu.determinant() == doctest::Approx(18));
  }
  SUBCASE("3x3 de la section 11 (deux échanges) : det = 4") {
    mnp::LuDecomposition lu(fabriquer({{2, 1, 1}, {4, 3, 3}, {8, 7, 9}}));
    CHECK(lu.determinant() == doctest::Approx(4));
  }
  SUBCASE("matrice 1x1") {
    CHECK(mnp::LuDecomposition(fabriquer({{-7}})).determinant() ==
          doctest::Approx(-7));
  }
  SUBCASE("matrices singulières : det = 0") {
    CHECK(mnp::LuDecomposition(fabriquer({{1, 2}, {2, 4}})).determinant() ==
          doctest::Approx(0));
    CHECK(mnp::LuDecomposition(fabriquer({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}))
              .determinant() == doctest::Approx(0));
  }
}

TEST_CASE("LU : inverse") {
  SUBCASE("inverse de I = I") {
    verifier_matrice(mnp::LuDecomposition(mnp::Matrix::identity(3)).inverse(),
                     mnp::Matrix::identity(3));
  }
  SUBCASE("2x2 avec échange : valeurs calculées à la main") {
    // A = [[2, 6], [4, 7]], det = -10, A⁻¹ = -1/10 · [[7, -6], [-4, 2]]
    mnp::LuDecomposition lu(fabriquer({{2, 6}, {4, 7}}));
    verifier_matrice(lu.inverse(), fabriquer({{-0.7, 0.6}, {0.4, -0.2}}));
  }
  SUBCASE("3x3 avec deux échanges : A·A⁻¹ = I et A⁻¹·A = I") {
    mnp::Matrix a = fabriquer({{2, 1, 1}, {4, 3, 3}, {8, 7, 9}});
    mnp::Matrix inv = mnp::LuDecomposition(a).inverse();
    CHECK((a * inv).isIdentity());
    CHECK((inv * a).isIdentity());
  }
  SUBCASE("la matrice compacte L\\U n'est pas l'inverse") {
    // garde-fou contre un inverse() qui renverrait l'état interne
    mnp::Matrix a = fabriquer({{4, 3}, {6, 3}});
    mnp::Matrix inv = mnp::LuDecomposition(a).inverse();
    verifier_matrice(inv, fabriquer({{-0.5, 0.5}, {1, -2.0 / 3.0}}));
  }
  SUBCASE("matrices singulières : std::domain_error (choix B)") {
    CHECK_THROWS_AS(mnp::LuDecomposition(fabriquer({{1, 2}, {2, 4}})).inverse(),
                    std::domain_error);
    CHECK_THROWS_AS(
        mnp::LuDecomposition(fabriquer({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}))
            .inverse(),
        std::domain_error);
  }
}

} // TEST_SUITE("LU")
