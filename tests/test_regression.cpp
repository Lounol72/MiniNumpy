// Tests : régression polynomiale (Vandermonde, Horner, MSE, validation
// croisée, descente de gradient)
#include "mnp/Erreurs.hpp"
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
      const auto m =
          mnp::matriceVandermonde(fabriquer({{1, 100}, {2, 200}}), 1);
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
      const auto m =
          mnp::matriceVandermonde(fabriquer({{0}, {1}, {2}, {3}}), 2);
      verifier_solution(mnp::moindresCarres(m, {1, 2, 7, 16}), {2, -1, 1});
    }

    SUBCASE("droite exacte ajustée en degré 2 : le coefficient de x² est nul") {
      // y = 3x - 2 ; une parabole a le droit d'être une droite
      const auto m =
          mnp::matriceVandermonde(fabriquer({{-1}, {0}, {1}, {2}, {4}}), 2);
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
        CHECK(m(i, d) == 1);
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
      // y = 2x² - x + 1 ajusté sur 0..3, puis évalué en x = 10, hors des
      // données
      const auto m =
          mnp::matriceVandermonde(fabriquer({{0}, {1}, {2}, {3}}), 2);
      const auto theta = mnp::moindresCarres(m, {1, 2, 7, 16});
      verifier_solution(mnp::Horner({10}, theta), {191});
    }
  }

  // mse(y, y_p) : (1/N) Σ (y_i − ŷ_i)², la moyenne des carrés des écarts.
  // Symétrique : l'ordre des deux paramètres ne change pas le résultat.
  TEST_CASE("Erreur quadratique moyenne") {
    SUBCASE("prédiction parfaite : 0") {
      CHECK(mnp::mse({1, -2, 3.5}, {1, -2, 3.5}) == 0);
    }

    SUBCASE("cas à la main : un seul écart de 2 sur 3 points") {
      // (0² + 0² + 2²) / 3
      CHECK(mnp::mse({1, 2, 3}, {1, 2, 5}) == doctest::Approx(4.0 / 3.0));
    }

    SUBCASE("les écarts négatifs ne compensent pas les positifs") {
      // écarts +1 et −1 : la moyenne des écarts vaut 0, pas celle des carrés
      CHECK(mnp::mse({0, 0}, {1, -1}) == doctest::Approx(1));
    }

    SUBCASE("symétrie : mse(a, b) == mse(b, a)") {
      const std::vector<double> a{1, 4, -2, 0.5};
      const std::vector<double> b{2, 1, 3, 0.5};
      CHECK(mnp::mse(a, b) == doctest::Approx(mnp::mse(b, a)));
    }

    SUBCASE("tailles différentes : invalid_argument") {
      CHECK_THROWS_AS(mnp::mse({1, 2, 3}, {1, 2}), std::invalid_argument);
      CHECK_THROWS_AS(mnp::mse({1}, {1, 2}), std::invalid_argument);
    }

    SUBCASE("vecteurs vides : invalid_argument") {
      CHECK_THROWS_AS(mnp::mse({}, {}), std::invalid_argument);
    }

    SUBCASE("chaîne complète : droite exacte, MSE nulle à ε près") {
      // y = 3x − 2 : ajuster en degré 1, prédire avec Horner, mesurer
      const auto points = fabriquer({{-1}, {0}, {1}, {2}, {4}});
      const std::vector<double> y{-5, -2, 1, 4, 10};
      const auto theta =
          mnp::moindresCarres(mnp::matriceVandermonde(points, 1), y);
      const auto y_p = mnp::Horner(points.getColonne(0), theta);
      CHECK(mnp::mse(y, y_p) == doctest::Approx(0).epsilon(1e-12).scale(1));
    }

    SUBCASE("degré 0 : la MSE de la moyenne est la variance des y") {
      // moyenne de {1, 2, 6} = 3 ; (4 + 1 + 9) / 3 = 14/3
      const auto points = fabriquer({{1}, {2}, {3}});
      const std::vector<double> y{1, 2, 6};
      const auto theta =
          mnp::moindresCarres(mnp::matriceVandermonde(points, 0), y);
      const auto y_p = mnp::Horner(points.getColonne(0), theta);
      CHECK(mnp::mse(y, y_p) == doctest::Approx(14.0 / 3.0));
    }

    SUBCASE("les moindres carrés minimisent la MSE : bouger θ l'augmente") {
      // points bruités : aucune droite ne passe par tous
      const auto points = fabriquer({{0}, {1}, {2}, {3}, {4}});
      const std::vector<double> y{1.1, 2.9, 5.2, 6.8, 9.1};
      const auto x = points.getColonne(0);
      const auto theta =
          mnp::moindresCarres(mnp::matriceVandermonde(points, 1), y);
      const double optimum = mnp::mse(y, mnp::Horner(x, theta));
      CHECK(optimum > 0);
      for (size_t k = 0; k < theta.size(); k++)
        for (double delta : {-0.1, 0.1}) {
          CAPTURE(k);
          CAPTURE(delta);
          auto autre = theta;
          autre[k] += delta;
          CHECK(mnp::mse(y, mnp::Horner(x, autre)) > optimum);
        }
    }
  }

  // separer(donnees, k) : une ligne sur k (indices 0, k, 2k, ...) part dans le
  // jeu de test, les autres dans le jeu d'ajustement, sans changer leur ordre.
  // Retour : first = ajustement, second = test.
  TEST_CASE("Séparation ajustement / test") {
    // Ligne i = (i, 10 i) : la valeur en colonne 0 dit d'où vient la ligne, et
    // la colonne 1 vérifie que x et y voyagent ensemble.
    const auto numerotees = [](int n) {
      mnp::Matrix m(n, 2);
      for (int i = 0; i < n; i++) {
        m(i, 0) = i;
        m(i, 1) = 10 * i;
      }
      return m;
    };
    const auto lignes_attendues = [](const std::vector<double> &origines) {
      std::vector<std::vector<double>> v;
      for (double i : origines)
        v.push_back({i, 10 * i});
      return fabriquer(v);
    };

    SUBCASE("n = 7, k = 3 : test 0, 3, 6 ; ajustement 1, 2, 4, 5") {
      const auto [ajust, test] = mnp::separer(numerotees(7), 3);
      verifier_matrice(test, lignes_attendues({0, 3, 6}));
      verifier_matrice(ajust, lignes_attendues({1, 2, 4, 5}));
    }

    SUBCASE("n = 6, k = 3 : n multiple de k") {
      const auto [ajust, test] = mnp::separer(numerotees(6), 3);
      verifier_matrice(test, lignes_attendues({0, 3}));
      verifier_matrice(ajust, lignes_attendues({1, 2, 4, 5}));
    }

    SUBCASE("k = 2 : une ligne sur deux") {
      const auto [ajust, test] = mnp::separer(numerotees(5), 2);
      verifier_matrice(test, lignes_attendues({0, 2, 4}));
      verifier_matrice(ajust, lignes_attendues({1, 3}));
    }

    SUBCASE("k plus grand que n : seule la ligne 0 part en test") {
      const auto [ajust, test] = mnp::separer(numerotees(2), 5);
      verifier_matrice(test, lignes_attendues({0}));
      verifier_matrice(ajust, lignes_attendues({1}));
    }

    SUBCASE("toutes les tailles : chaque ligne part une fois et une seule") {
      for (int n = 2; n <= 12; n++)
        for (int k = 2; k <= 5; k++) {
          CAPTURE(n);
          CAPTURE(k);
          const auto [ajust, test] = mnp::separer(numerotees(n), k);
          CHECK(test.nbLignes() == (n + k - 1) / k);
          CHECK(ajust.nbLignes() + test.nbLignes() == n);
          CHECK(ajust.nbColonne() == 2);
          CHECK(test.nbColonne() == 2);
          std::vector<int> vues(n, 0);
          for (const auto *jeu : {&ajust, &test})
            for (int i = 0; i < jeu->nbLignes(); i++)
              vues[static_cast<int>((*jeu)(i, 0))]++;
          CHECK(std::all_of(vues.begin(), vues.end(),
                            [](int c) { return c == 1; }));
        }
    }

    SUBCASE("k ≤ 1 : invalid_argument") {
      // k = 1 mettrait tout en test, k = 0 diviserait par zéro
      for (int k : {1, 0, -3}) {
        CAPTURE(k);
        CHECK_THROWS_AS(mnp::separer(numerotees(6), k), std::invalid_argument);
      }
    }

    SUBCASE("une seule ligne : rien à ajuster, invalid_argument") {
      CHECK_THROWS_AS(mnp::separer(numerotees(1), 3), std::invalid_argument);
    }

    // Avec un décalage d : les lignes d, d + k, d + 2k, ... partent en test.
    SUBCASE("décalage 0 explicite : même résultat que sans décalage") {
      const auto [ajust, test] = mnp::separer(numerotees(7), 3, 0);
      verifier_matrice(test, lignes_attendues({0, 3, 6}));
      verifier_matrice(ajust, lignes_attendues({1, 2, 4, 5}));
    }

    SUBCASE("n = 7, k = 3, décalage 1 : test 1, 4 ; ajustement 0, 2, 3, 5, 6") {
      const auto [ajust, test] = mnp::separer(numerotees(7), 3, 1);
      verifier_matrice(test, lignes_attendues({1, 4}));
      verifier_matrice(ajust, lignes_attendues({0, 2, 3, 5, 6}));
    }

    SUBCASE("n = 7, k = 3, décalage 2 : test 2, 5 ; ajustement 0, 1, 3, 4, 6") {
      const auto [ajust, test] = mnp::separer(numerotees(7), 3, 2);
      verifier_matrice(test, lignes_attendues({2, 5}));
      verifier_matrice(ajust, lignes_attendues({0, 1, 3, 4, 6}));
    }

    SUBCASE("décalage = k − 1 sur n multiple de k : la dernière ligne en test") {
      const auto [ajust, test] = mnp::separer(numerotees(6), 3, 2);
      verifier_matrice(test, lignes_attendues({2, 5}));
      verifier_matrice(ajust, lignes_attendues({0, 1, 3, 4}));
    }

    SUBCASE("validation croisée : les k décalages mettent chaque ligne une "
            "fois en test") {
      for (int n = 2; n <= 12; n++)
        for (int k = 2; k <= 5; k++) {
          std::vector<int> en_test(n, 0);
          for (int d = 0; d < k && d < n; d++) {
            CAPTURE(n);
            CAPTURE(k);
            CAPTURE(d);
            const auto [ajust, test] = mnp::separer(numerotees(n), k, d);
            // taille : une ligne sur k parmi les n − d dernières
            CHECK(test.nbLignes() == (n - d + k - 1) / k);
            CHECK(ajust.nbLignes() + test.nbLignes() == n);
            // chaque ligne de test a bien le reste d
            for (int i = 0; i < test.nbLignes(); i++) {
              const int origine = static_cast<int>(test(i, 0));
              CHECK(origine % k == d);
              en_test[origine]++;
            }
            // aucune ligne d'ajustement n'a le reste d
            for (int i = 0; i < ajust.nbLignes(); i++)
              CHECK(static_cast<int>(ajust(i, 0)) % k != d);
          }
          CAPTURE(n);
          CAPTURE(k);
          CHECK(std::all_of(en_test.begin(), en_test.end(),
                            [](int c) { return c == 1; }));
        }
    }

    SUBCASE("décalage hors de [0, k) : invalid_argument") {
      // aucun indice n'a un reste négatif ou ≥ k : le test serait vide
      for (int d : {-1, -5, 3, 4, 10}) {
        CAPTURE(d);
        CHECK_THROWS_AS(mnp::separer(numerotees(7), 3, d),
                        std::invalid_argument);
      }
    }

    SUBCASE("décalage ≥ n : aucune ligne en test, invalid_argument") {
      // k = 5 permet d = 3, mais avec n = 3 il n'y a pas de ligne 3
      CHECK_THROWS_AS(mnp::separer(numerotees(3), 5, 3), std::invalid_argument);
      CHECK_THROWS_AS(mnp::separer(numerotees(2), 5, 4), std::invalid_argument);
    }
  }

  // mseValidationCroisee(donnees, degre, k) : pour chaque décalage d de 0 à
  // k − 1, ajuste un polynôme de degré `degre` sur le jeu d'ajustement de
  // separer(donnees, k, d) et renvoie la MSE sur le jeu de test.
  // donnees : x en colonne 0, y en colonne 1.
  TEST_CASE("Validation croisée : MSE de test par décalage") {
    // n points (x, f(x)) pour x = 0, 1, ..., n − 1
    const auto points = [](int n, double (*f)(double)) {
      mnp::Matrix m(n, 2);
      for (int i = 0; i < n; i++) {
        m(i, 0) = i;
        m(i, 1) = f(i);
      }
      return m;
    };
    // points bruités : une droite plus un écart irrégulier, aucun polynôme de
    // petit degré ne passe par tous
    const auto bruites = fabriquer({{0, 1.3},
                                    {1, 2.1},
                                    {2, 5.6},
                                    {3, 6.2},
                                    {4, 9.9},
                                    {5, 10.4},
                                    {6, 13.8},
                                    {7, 14.1},
                                    {8, 17.7},
                                    {9, 19.2},
                                    {10, 20.5},
                                    {11, 23.9}});

    SUBCASE("k par défaut = 2 : deux MSE") {
      CHECK(mnp::mseValidationCroisee(bruites, 1).size() == 2);
    }

    SUBCASE("une MSE par décalage : k valeurs") {
      for (int k : {2, 3, 4, 5}) {
        CAPTURE(k);
        CHECK(mnp::mseValidationCroisee(bruites, 1, k).size() ==
              static_cast<size_t>(k));
      }
    }

    SUBCASE("droite exacte en degré 1 : toutes les MSE sont nulles") {
      const auto droite = points(10, [](double x) { return 3 * x - 2; });
      for (int k : {2, 3, 5}) {
        CAPTURE(k);
        for (double e : mnp::mseValidationCroisee(droite, 1, k))
          CHECK(e == doctest::Approx(0).epsilon(1e-12).scale(1));
      }
    }

    SUBCASE("parabole exacte en degré 2 : toutes les MSE sont nulles") {
      const auto parabole =
          points(12, [](double x) { return 2 * x * x - x + 1; });
      for (int k : {2, 3, 5}) {
        CAPTURE(k);
        for (double e : mnp::mseValidationCroisee(parabole, 2, k))
          CHECK(e == doctest::Approx(0).epsilon(1e-12).scale(1));
      }
    }

    SUBCASE("parabole en degré 1 : une droite ne suffit pas, MSE > 0") {
      const auto parabole =
          points(12, [](double x) { return 2 * x * x - x + 1; });
      for (double e : mnp::mseValidationCroisee(parabole, 1, 3))
        CHECK(e > 1);
    }

    SUBCASE("chaque MSE est celle du découpage d fait à la main") {
      for (int k : {2, 3, 4}) {
        for (int degre : {0, 1, 2}) {
          CAPTURE(k);
          CAPTURE(degre);
          const auto obtenues = mnp::mseValidationCroisee(bruites, degre, k);
          REQUIRE(obtenues.size() == static_cast<size_t>(k));
          for (int d = 0; d < k; d++) {
            CAPTURE(d);
            const auto [ajust, test] = mnp::separer(bruites, k, d);
            const auto theta = mnp::moindresCarres(
                mnp::matriceVandermonde(ajust, degre), ajust.getColonne(1));
            const double attendue = mnp::mse(
                test.getColonne(1), mnp::Horner(test.getColonne(0), theta));
            CHECK(obtenues[d] == doctest::Approx(attendue));
          }
        }
      }
    }

    SUBCASE("déterministe : deux appels donnent le même vecteur") {
      const auto a = mnp::mseValidationCroisee(bruites, 2, 3);
      const auto b = mnp::mseValidationCroisee(bruites, 2, 3);
      REQUIRE(a.size() == b.size());
      for (size_t i = 0; i < a.size(); i++)
        CHECK(a[i] == b[i]);
    }

    SUBCASE("les MSE sont positives ou nulles") {
      for (int degre = 0; degre <= 3; degre++) {
        CAPTURE(degre);
        for (double e : mnp::mseValidationCroisee(bruites, degre, 3))
          CHECK(e >= 0);
      }
    }

    SUBCASE("k ≤ 1 : invalid_argument") {
      for (int k : {1, 0, -2}) {
        CAPTURE(k);
        CHECK_THROWS_AS(mnp::mseValidationCroisee(bruites, 1, k),
                        std::invalid_argument);
      }
    }

    SUBCASE("k > n : un décalage n'a aucune ligne, invalid_argument") {
      const auto trois = fabriquer({{0, 1}, {1, 2}, {2, 4}});
      CHECK_THROWS_AS(mnp::mseValidationCroisee(trois, 0, 5),
                      std::invalid_argument);
    }

    SUBCASE("une seule ligne : invalid_argument") {
      CHECK_THROWS_AS(mnp::mseValidationCroisee(fabriquer({{1, 2}}), 0),
                      std::invalid_argument);
    }

    SUBCASE("pas exactement 2 colonnes : invalid_argument") {
      const auto une = fabriquer({{0}, {1}, {2}, {3}});
      const auto trois = fabriquer({{0, 1, 9}, {1, 2, 9}, {2, 4, 9}, {3, 8, 9}});
      CHECK_THROWS_AS(mnp::mseValidationCroisee(une, 1),
                      std::invalid_argument);
      CHECK_THROWS_AS(mnp::mseValidationCroisee(trois, 1),
                      std::invalid_argument);
    }

    SUBCASE("degré ≥ nombre de points : invalid_argument") {
      const auto quatre = fabriquer({{0, 1}, {1, 2}, {2, 4}, {3, 8}});
      CHECK_THROWS_AS(mnp::mseValidationCroisee(quatre, 4),
                      std::invalid_argument);
      CHECK_THROWS_AS(mnp::mseValidationCroisee(quatre, 7),
                      std::invalid_argument);
    }

    SUBCASE("jeu d'ajustement trop petit pour le degré : exception") {
      // n = 7, k = 2, décalage 0 : 3 points d'ajustement pour 6 coefficients.
      // Le degré 5 < 7 passe la vérification sur n ; le type d'exception
      // dépend de ton choix (vérifier avant, ou laisser moindresCarres lever).
      const auto sept = points(7, [](double x) { return x * x; });
      CHECK_THROWS(mnp::mseValidationCroisee(sept, 5, 2));
    }
  }

  // ajusterParDescente : même θ que moindresCarres, trouvé pas à pas.
  TEST_CASE("Régression par descente de gradient") {
    // Des points bruités (aucune courbe ne passe par tous), x déjà centrés.
    const auto bruites = fabriquer(
        {{-1.5, 2}, {-1, -1}, {-0.5, 1.5}, {0, 0.5}, {0.5, 4}, {1, 3}, {1.5, 7}});

    SUBCASE("même solution que moindresCarres, degrés 0 à 2") {
      for (int degre : {0, 1, 2}) {
        CAPTURE(degre);
        const auto exact = mnp::moindresCarres(
            mnp::matriceVandermonde(bruites, degre), bruites.getColonne(1));
        const auto theta = mnp::ajusterParDescente(bruites, degre).toVec();
        REQUIRE(theta.size() == exact.size());
        // La descente s'arrête quand la pente est presque nulle, pas nulle :
        // on accepte un petit écart avec la solution exacte.
        for (size_t i = 0; i < exact.size(); i++) {
          CAPTURE(i);
          CHECK(std::abs(theta[i] - exact[i]) < 1e-6);
        }
      }
    }

    SUBCASE("droite exacte : on retrouve y = x + 1") {
      const auto theta =
          mnp::ajusterParDescente(fabriquer({{1, 2}, {2, 3}}), 1);
      verifier_solution(theta.toVec(), {1, 1});
    }

    SUBCASE("gradient au départ, calculé à la main") {
      // Points (1, 2) et (2, 3), θ = (0, 0) : erreurs −2 et −3, donc
      // ∇E = (2/2)·(−2·1 − 3·2, −2 − 3) = (−8, −5).
      // Le premier pas mène alors à θ = −0,1·∇E = (0,8 ; 0,5).
      std::vector<mnp::Vector> trajet;
      mnp::ajusterParDescente(
          fabriquer({{1, 2}, {2, 3}}), 1, 0.1, mnp::NB_MAX_ITERATION,
          [&](int, const mnp::Vector &theta, double) { trajet.push_back(theta); });
      REQUIRE(trajet.size() >= 2);
      verifier_solution(trajet[0].toVec(), {0, 0});
      verifier_solution(trajet[1].toVec(), {0.8, 0.5});
    }

    SUBCASE("grands x non normalisés : Divergence") {
      const auto grands = fabriquer({{10, 1}, {20, 2}, {30, 4}});
      CHECK_THROWS_AS(mnp::ajusterParDescente(grands, 1), mnp::Divergence);
    }

    SUBCASE("trop peu de pas : NonConvergence") {
      CHECK_THROWS_AS(mnp::ajusterParDescente(bruites, 1, 0.1, 2),
                      mnp::NonConvergence);
    }

    SUBCASE("arguments invalides : invalid_argument") {
      CHECK_THROWS_AS(mnp::ajusterParDescente(fabriquer({{1}, {2}}), 1),
                      std::invalid_argument);
      CHECK_THROWS_AS(mnp::ajusterParDescente(bruites, -1),
                      std::invalid_argument);
      CHECK_THROWS_AS(mnp::ajusterParDescente(bruites, 1, 0),
                      std::invalid_argument);
    }
  }
}
