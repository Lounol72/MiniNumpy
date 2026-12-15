// Tests : mnp::Vector
#include "outils.hpp"

TEST_SUITE("Vector") {

TEST_CASE("Vérifications des opérations vectorielles :  +, +=, -= et -") {
  mnp::Vector u({3, 0, 4});
  mnp::Vector v({1, 2, 2});
  mnp::Vector w({1, 2});
  CHECK_MESSAGE((u + v) == mnp::Vector({4, 2, 6}),
                "L'addition vectorielle n'est pas correcte");
  CHECK_MESSAGE((u + v) == (v + u),
                "L'addition vectorielle est sensée être commutative");
  CHECK_THROWS_AS(u + w, std::invalid_argument);
  mnp::Vector somme((u + v));
  u += v;
  CHECK_MESSAGE(somme == u, "L'addition vectorielle n'est pas correcte");
  CHECK_MESSAGE((u -= v) == mnp::Vector({3, 0, 4}),
                "La soustraction vectorielle n'est pas correcte");
  CHECK_MESSAGE((u += v) == mnp::Vector({4, 2, 6}),
                "L'addition vectorielle n'est pas correcte");
  CHECK_MESSAGE((u -= v) == mnp::Vector({3, 0, 4}),
                "La soustraction vectorielle n'est pas correcte");
  CHECK_MESSAGE((u - v) == mnp::Vector({2, -2, 2}),
                "La soustraction vectorielle n'est pas correcte");
}

TEST_CASE("Vérifications des opérations vectorielles : produit scalaire, "
          "produit par un scalaire, norme, normalisation") {
  mnp::Vector u({3, 0, 4});
  mnp::Vector v({1, 2, 2});
  mnp::Vector w({1, 2});
  CHECK_MESSAGE((u * v) == mnp::Vector({3, 0, 8}),
                "Le produit élément par élément n'est pas correct");
  CHECK_MESSAGE((u * v) == (v * u),
                "Le produit élément par élément doit être commutatif");
  CHECK_MESSAGE((2.0 * u) == mnp::Vector({6, 0, 8}),
                "La produit par scalaire n'est pas correct");
  CHECK_MESSAGE((u * 2.0) == (2.0 * u),
                "La produit par scalaire n'est pas correct");
  CHECK_MESSAGE((u.norme()) == 5.0f, "La norme n'est pas correct");
  CHECK_MESSAGE((u.norme()) == std::sqrt(u.scalaire_analytique(u)),
                "La norme n'est pas correct");
  CHECK_MESSAGE((u.normalisation()) == mnp::Vector({0.6, 0, 0.8}),
                "La normalisation n'est pas correcte");
  CHECK_MESSAGE((u.normalisation().norme()) == 1.0f,
                "La normalisation n'est pas correct");
  // cos θ = u·v / (‖u‖‖v‖) = 11 / (5 × 3)
  CHECK_MESSAGE(u.angle(v) == doctest::Approx(std::acos(11.0 / 15.0)),
                "L'angle n'est pas correct");
  CHECK(u.angle(v) == doctest::Approx(v.angle(u)));
}

TEST_CASE("Vecteur : angle, cas limites") {
  mnp::Vector e1({1, 0});
  mnp::Vector e2({0, 1});
  CHECK(e1.angle(e2) == doctest::Approx(std::numbers::pi / 2));
  CHECK(e1.angle(-e1) == doctest::Approx(std::numbers::pi));
  // Colinéaires : cos θ peut dépasser 1 à cause des arrondis, acos donnerait
  // NaN
  mnp::Vector u({0.1, 0.2, 0.3});
  CHECK_FALSE(std::isnan(u.angle(u * 3.0)));
  CHECK(u.angle(u * 3.0) == doctest::Approx(0.0));
  mnp::Vector nul({0, 0});
  CHECK_THROWS_AS(e1.angle(nul), std::invalid_argument);
  CHECK(e1.scalaire_geometrique(nul) == 0.0);
}

TEST_CASE("Vecteur : taille et accès [i]") {
  mnp::Vector u({3, 0, 4});
  CHECK(u.size() == 3);
  CHECK(u[0] == 3);
  CHECK(u[2] == 4);
  u[1] = 7;
  CHECK_MESSAGE(u == mnp::Vector({3, 7, 4}), "u[1] = 7 doit modifier u");
  CHECK_THROWS_AS(u[-1], std::out_of_range);
  CHECK_THROWS_AS(u[3], std::out_of_range);

  const mnp::Vector cu({1, 2});
  CHECK(cu[1] == 2);
  CHECK_THROWS_AS(cu[2], std::out_of_range);
}

TEST_CASE("Vecteur : tailles incompatibles") {
  mnp::Vector u({3, 0, 4});
  mnp::Vector w({1, 2});
  CHECK_THROWS_AS(u - w, std::invalid_argument);
  CHECK_THROWS_AS(u * w, std::invalid_argument);
  CHECK_THROWS_AS(u += w, std::invalid_argument);
  CHECK_THROWS_AS(u -= w, std::invalid_argument);
  CHECK_FALSE_MESSAGE(u == w,
                      "Deux tailles différentes : pas égaux, sans exception");
  CHECK_THROWS_AS(u.scalaire_analytique(w), std::invalid_argument);
  CHECK_THROWS_AS(u.scalaire_geometrique(w), std::invalid_argument);
}

TEST_CASE("Vecteur : opérateurs unaires") {
  mnp::Vector u({3, -1, 0});
  CHECK(+u == mnp::Vector({3, -1, 0}));
  CHECK(-u == mnp::Vector({-3, 1, 0}));
  CHECK_MESSAGE(-(-u) == u, "-(-u) doit valoir u");
  CHECK_MESSAGE(u == mnp::Vector({3, -1, 0}), "-u ne doit pas modifier u");
  CHECK(u + (-u) == mnp::Vector({0, 0, 0}));
}

TEST_CASE("Vecteur : division par un scalaire") {
  mnp::Vector u({3, 0, 4});
  CHECK(u / 2.0 == mnp::Vector({1.5, 0, 2}));
  CHECK_MESSAGE((u * 2.0) / 2.0 == u, "(u * 2) / 2 doit valoir u");
  mnp::Vector v({1, 2, 4});
  CHECK_MESSAGE(
      4.0 / v == mnp::Vector({4, 2, 1}),
      "a / v doit calculer a / v_i pour chaque élément (comme NumPy)");
}

TEST_CASE("Vecteur : produit scalaire analytique") {
  mnp::Vector u({3, 0, 4});
  mnp::Vector v({1, 2, 2});
  CHECK(u.scalaire_analytique(v) == doctest::Approx(11.0));
  CHECK_MESSAGE(u.scalaire_analytique(v) == v.scalaire_analytique(u),
                "Le produit scalaire doit être symétrique");
  CHECK(u.scalaire_analytique(u) == doctest::Approx(25.0));
  mnp::Vector e1({1, 0});
  mnp::Vector e2({0, 1});
  CHECK_MESSAGE(e1.scalaire_analytique(e2) == doctest::Approx(0.0),
                "Deux vecteurs orthogonaux ont un produit scalaire nul");
}

TEST_CASE("Vecteur : produit scalaire géométrique") {
  mnp::Vector u({3, 0, 4});
  mnp::Vector v({1, 2, 2});
  CHECK_MESSAGE(u.scalaire_geometrique(v) ==
                    doctest::Approx(u.scalaire_analytique(v)),
                "||u||·||v||·cos(θ) doit donner le même résultat que la "
                "formule analytique");
  mnp::Vector e1({1, 0});
  mnp::Vector e2({0, 1});
  CHECK(e1.scalaire_geometrique(e2) == doctest::Approx(0.0));
}

TEST_CASE("Vecteur : norme et normalisation, cas limites") {
  mnp::Vector nul({0, 0, 0});
  CHECK(nul.norme() == 0.0);
  CHECK_THROWS_AS(nul.normalisation(), std::invalid_argument);
  mnp::Vector u({-3, 0, -4});
  CHECK_MESSAGE(u.norme() == doctest::Approx(5.0),
                "La norme ne dépend pas du signe");
  CHECK(u.normalisation() == mnp::Vector({-0.6, 0, -0.8}));
}

TEST_CASE("Vecteur : affichage <<") {
  std::ostringstream os;
  os << mnp::Vector({1, 2.5, -3});
  CHECK(os.str() == "{1, 2.5, -3}");
  std::ostringstream un;
  un << mnp::Vector({4});
  CHECK(un.str() == "{4}");
}

TEST_CASE("Vecteur : opérateurs composés *= et /=") {
  mnp::Vector u({3, 0, 4});
  u *= 2.0;
  CHECK(u == mnp::Vector({6, 0, 8}));
  u /= 2.0;
  CHECK(u == mnp::Vector({3, 0, 4}));
  u *= mnp::Vector({1, 2, 3});
  CHECK(u == mnp::Vector({3, 0, 12}));
  CHECK_THROWS_AS(u *= mnp::Vector({1, 2}), std::invalid_argument);
}

// ==========================================================================
// Itérateurs
// ==========================================================================

TEST_CASE("Vecteur : itérateurs et boucle for") {
  mnp::Vector u({3, 0, 4});

  double somme = 0.0;
  for (double x : u)
    somme += x;
  CHECK(somme == doctest::Approx(7.0));

  CHECK(std::distance(u.begin(), u.end()) == 3);
  CHECK(*u.begin() == 3);
  CHECK(*std::max_element(u.begin(), u.end()) == 4);
  CHECK(std::accumulate(u.begin(), u.end(), 0.0) == doctest::Approx(7.0));

  SUBCASE("Modifier les éléments par référence") {
    for (double &x : u)
      x *= 2;
    CHECK(u == mnp::Vector({6, 0, 8}));
  }

  SUBCASE("Un algorithme standard qui écrit dans le vecteur") {
    std::fill(u.begin(), u.end(), 1.0);
    CHECK(u == mnp::Vector({1, 1, 1}));
  }
}

TEST_CASE("Vecteur : itérateurs sur un vecteur const ou à un élément") {
  const mnp::Vector cu({1, 2, 2});
  double somme = 0.0;
  for (double x : cu)
    somme += x;
  CHECK(somme == doctest::Approx(5.0));
  CHECK(std::count(cu.begin(), cu.end(), 2.0) == 2);

  const mnp::Vector un({7});
  CHECK(std::next(un.begin()) == un.end());
  CHECK(*un.begin() == 7.0);
}

TEST_CASE("Vecteur : ajouter") {
  mnp::Vector u({3, 0});
  u.push(4);
  CHECK(u.size() == 3);
  CHECK(u == mnp::Vector({3, 0, 4}));
  CHECK(u.norme() == doctest::Approx(5.0));

  // Pas de vecteur vide : on construit en partant du premier élément
  mnp::Vector v({1.5});
  v.push(2);
  CHECK(v == mnp::Vector({1.5, 2}));

  // Après ajouter(), on reprend des itérateurs neufs : les anciens sont
  // invalides
  double somme = 0.0;
  for (double x : u)
    somme += x;
  CHECK(somme == doctest::Approx(7.0));
}

// ==========================================================
// Fabriques statiques : zeros et ones
// ==========================================================

TEST_CASE("Vecteur : fabriques zeros et ones") {
  SUBCASE("zeros : taille et contenu") {
    mnp::Vector z = mnp::Vector::zeros(4);
    CHECK(z.size() == 4);
    CHECK(z == mnp::Vector({0, 0, 0, 0}));
    CHECK(z.norme() == doctest::Approx(0.0));
  }
  SUBCASE("ones : taille et contenu") {
    mnp::Vector u = mnp::Vector::ones(3);
    CHECK(u.size() == 3);
    CHECK(u == mnp::Vector({1, 1, 1}));
    CHECK_MESSAGE(u.norme() == doctest::Approx(std::sqrt(3.0)),
                  "‖(1, 1, 1)‖ = √3");
  }
  SUBCASE("le piège que la fabrique évite") {
    // Vector({3}) est le vecteur (3), de taille 1 ;
    // zeros(3) est le vecteur nul de taille 3
    CHECK(mnp::Vector({3}).size() == 1);
    CHECK(mnp::Vector::zeros(3).size() == 3);
  }
  SUBCASE("zeros + ones = ones") {
    CHECK(mnp::Vector::zeros(5) + mnp::Vector::ones(5) == mnp::Vector::ones(5));
  }
  SUBCASE("taille négative refusée") {
    CHECK_THROWS_AS(mnp::Vector::zeros(-1), std::invalid_argument);
    CHECK_THROWS_AS(mnp::Vector::ones(-1), std::invalid_argument);
  }
}

TEST_CASE("Vecteur : conversion toVec vers std::vector<double>") {
  const mnp::Vector u({3, 0, 4});

  SUBCASE("mêmes composantes, dans le même ordre") {
    const std::vector<double> v = u.toVec();
    REQUIRE(v.size() == u.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
      CHECK(v[i] == u[static_cast<int>(i)]);
    }
  }
  SUBCASE("aller-retour Vector → std::vector → Vector") {
    CHECK(mnp::Vector(u.toVec()) == u);
  }
  SUBCASE("aller-retour std::vector → Vector → std::vector") {
    const std::vector<double> v = {-1.5, 2.25, 1e-12, 7};
    CHECK(mnp::Vector(v).toVec() == v); // copie exacte : == est sûr ici
  }
  SUBCASE("c'est une copie : la modifier ne change pas le Vector") {
    std::vector<double> v = u.toVec();
    v[0] = 99;
    v.push_back(1);
    CHECK(u == mnp::Vector({3, 0, 4}));
    CHECK(u.size() == 3);
  }
  SUBCASE("la copie survit au Vector d'origine") {
    std::vector<double> v;
    {
      mnp::Vector temporaire({1, 2});
      v = temporaire.toVec();
    }
    CHECK(v == std::vector<double>{1, 2});
  }
  SUBCASE("vecteur à une composante") {
    CHECK(mnp::Vector({5}).toVec() == std::vector<double>{5});
  }
}

} // TEST_SUITE("Vector")
