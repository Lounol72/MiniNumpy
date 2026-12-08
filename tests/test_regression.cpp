// Tests : mnp::matriceVandermonde et mnp::Horner (régression polynomiale)
#include "mnp/Regression.hpp"
#include "outils.hpp"

TEST_SUITE("Regression") {

  // matriceVandermonde(points, d) : une ligne par point (x pris en colonne 0),
  // d + 1 colonnes, puissances décroissantes x^d, ..., x, 1.
  TEST_CASE("Matrice de Vandermonde") {
    SUBCASE("degré 2 : colonnes x², x, 1") {
      const auto m = mnp::matriceVandermonde(fabriquer({{1}, {2}, {3}}), 2);
      verifier_matrice(m, fabriquer({{1, 1, 1}, {4, 2, 1}, {9, 3, 1}}));
    }

    SUBCASE("degré 1 : colonnes x, 1 (la droite)") {
      const auto m = mnp::matriceVandermonde(fabriquer({{-1}, {0}, {2.5}}), 1);
      verifier_matrice(m, fabriquer({{-1, 1}, {0, 1}, {2.5, 1}}));
    }

    SUBCASE("degré 0 : une seule colonne de 1") {
      const auto m = mnp::matriceVandermonde(fabriquer({{5}, {-3}, {7}}), 0);
      verifier_matrice(m, fabriquer({{1}, {1}, {1}}));
    }

    SUBCASE("x = 0 et x négatifs : x^0 vaut 1, les signes alternent") {
      const auto m = mnp::matriceVandermonde(fabriquer({{0}, {-2}}), 3);
      verifier_matrice(m, fabriquer({{0, 0, 0, 1}, {-8, 4, -2, 1}}));
    }

    SUBCASE("seule la colonne 0 compte : les y en colonne 1 sont ignorés") {
      const auto m = mnp::matriceVandermonde(fabriquer({{1, 100}, {2, 200}}), 1);
      verifier_matrice(m, fabriquer({{1, 1}, {2, 1}}));
    }

    SUBCASE("un seul point") {
      const auto m = mnp::matriceVandermonde(fabriquer({{3}}), 2);
      verifier_matrice(m, fabriquer({{9, 3, 1}}));
    }

    SUBCASE("degré négatif : invalid_argument") {
      CHECK_THROWS_AS(mnp::matriceVandermonde(fabriquer({{1}, {2}}), -1),
                      std::invalid_argument);
    }
  }

  // matriceVandermonde + moindresCarres : la chaîne complète de la régression
  // polynomiale, sur des cas dont on connaît la réponse.
  TEST_CASE("Regression polynomiale") {
    SUBCASE("parabole exacte : on retrouve y = 2x² - x + 1") {
      const auto m = mnp::matriceVandermonde(fabriquer({{0}, {1}, {2}, {3}}), 2);
      verifier_solution(mnp::moindresCarres(m, {1, 2, 7, 16}), {2, -1, 1});
    }

    SUBCASE("droite exacte ajustée en degré 2 : le coefficient de x² est nul") {
      // y = 3x - 2 ; une parabole a le droit d'être une droite
      const auto m = mnp::matriceVandermonde(fabriquer({{-1}, {0}, {1}, {2}, {4}}), 2);
      const auto theta = mnp::moindresCarres(m, {-5, -2, 1, 4, 10});
      REQUIRE(theta.size() == 3);
      CHECK(theta[0] == doctest::Approx(0).epsilon(1e-12).scale(1));
      CHECK(theta[1] == doctest::Approx(3));
      CHECK(theta[2] == doctest::Approx(-2));
    }

    SUBCASE("degré 0 : la meilleure constante est la moyenne des y") {
      const auto m = mnp::matriceVandermonde(fabriquer({{1}, {2}, {3}}), 0);
      verifier_solution(mnp::moindresCarres(m, {1, 2, 6}), {3});
    }

    SUBCASE("degré trop grand pour le nombre de points : domain_error") {
      // 2 points, 3 inconnues : M^T M est singulière
      const auto m = mnp::matriceVandermonde(fabriquer({{1}, {2}}), 2);
      CHECK_THROWS_AS(mnp::moindresCarres(m, {1, 2}), std::domain_error);
    }
    SUBCASE("Ordre des degrés") {
      int d = 2;
      const auto m = mnp::matriceVandermonde(fabriquer({{1}, {2}}), d);
      for (int i = 0; i < m.nbLignes(); i++)
        CHECK(m(i,d) == 1);
    }
  }

  // Horner(xs, theta) : évalue le polynôme de coefficients theta (puissances
  // décroissantes, comme matriceVandermonde et moindresCarres) en chaque x de
  // xs. Une valeur de sortie par x. Les tailles de xs et theta diffèrent dans
  // presque tous les cas : une inversion des deux paramètres se verrait.
  TEST_CASE("Evaluation par Horner") {
    SUBCASE("degré 0 : la constante, quel que soit x") {
      verifier_solution(mnp::Horner({-1, 0, 10}, {4}), {4, 4, 4});
    }

    SUBCASE("parabole 2x² - x + 1 en 0, 2 et 3") {
      verifier_solution(mnp::Horner({0, 2, 3}, {2, -1, 1}), {1, 7, 16});
    }

    SUBCASE("x³ - 4x + 2 : un coefficient nul au milieu") {
      // tableau fait à la main : p(2) = 2, p(5) = 107
      verifier_solution(mnp::Horner({2, 5}, {1, 0, -4, 2}), {2, 107});
    }

    SUBCASE("x négatif : les signes alternent") {
      // p(x) = x³ + x² + x + 1 ; p(-2) = -8 + 4 - 2 + 1
      verifier_solution(mnp::Horner({-2}, {1, 1, 1, 1}), {-5});
    }

    SUBCASE("aucun x : sortie vide") {
      CHECK(mnp::Horner({}, {2, -1, 1}).empty());
    }

    SUBCASE("theta vide : invalid_argument") {
      CHECK_THROWS_AS(mnp::Horner({1, 2}, {}), std::invalid_argument);
    }

    SUBCASE("même résultat que le produit M·theta") {
      const auto points = fabriquer({{-1.5}, {0}, {0.5}, {2}, {3}});
      const std::vector<double> theta{0.5, -2, 0, 3};
      const auto attendu =
          (mnp::matriceVandermonde(points, 3) * theta).getColonne(0);
      verifier_solution(mnp::Horner(points.getColonne(0), theta), attendu);
    }

    SUBCASE("aller-retour : ajuster puis prédire un x nouveau") {
      // y = 2x² - x + 1 ajusté sur 0..3, puis évalué en x = 10, hors des données
      const auto m = mnp::matriceVandermonde(fabriquer({{0}, {1}, {2}, {3}}), 2);
      const auto theta = mnp::moindresCarres(m, {1, 2, 7, 16});
      verifier_solution(mnp::Horner({10}, theta), {191});
    }
  }
}
