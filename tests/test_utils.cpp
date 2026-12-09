// Tests : mnp::moyenne et mnp::ecartType (Utils)
#include "mnp/Utils.hpp"
#include "outils.hpp"
#include <cmath>
#include <stdexcept>
#include <vector>

TEST_SUITE("Utils") {

  // moyenne(v) = (1/n) Σ v_i
  TEST_CASE("Moyenne") {
    SUBCASE("cas à la main") {
      CHECK(mnp::moyenne({2, 4, 4, 4, 5, 5, 7, 9}) == doctest::Approx(5));
      CHECK(mnp::moyenne({1, 2}) == doctest::Approx(1.5));
    }

    SUBCASE("un seul élément : lui-même") {
      CHECK(mnp::moyenne({-3.5}) == doctest::Approx(-3.5));
    }

    SUBCASE("valeurs négatives qui se compensent : 0") {
      CHECK(mnp::moyenne({-2, 2, -5, 5}) == doctest::Approx(0).scale(1));
    }

    SUBCASE("l'ordre des valeurs ne change rien") {
      CHECK(mnp::moyenne({9, 1, 5}) == doctest::Approx(mnp::moyenne({1, 5, 9})));
    }

    SUBCASE("vecteur vide : invalid_argument") {
      CHECK_THROWS_AS(mnp::moyenne({}), std::invalid_argument);
    }
  }

  // ecartType(v) = √((1/n) Σ (v_i − moyenne)²) : division par n (écart-type
  // « population », comme numpy.std par défaut), pas par n − 1.
  TEST_CASE("Écart-type") {
    SUBCASE("cas à la main : {2, 4, 4, 4, 5, 5, 7, 9} -> 2") {
      // moyenne 5 ; écarts² 9, 1, 1, 1, 0, 0, 4, 16 ; somme 32 ; 32 / 8 = 4
      CHECK(mnp::ecartType({2, 4, 4, 4, 5, 5, 7, 9}) == doctest::Approx(2));
    }

    SUBCASE("division par n et non par n − 1") {
      // {0, 2} : moyenne 1, écarts² 1 et 1 ; √(2 / 2) = 1 (par n − 1 : √2)
      CHECK(mnp::ecartType({0, 2}) == doctest::Approx(1));
    }

    SUBCASE("vecteur constant : 0") {
      CHECK(mnp::ecartType({3, 3, 3, 3}) == doctest::Approx(0).scale(1));
    }

    SUBCASE("un seul élément : 0") {
      CHECK(mnp::ecartType({42}) == doctest::Approx(0).scale(1));
    }

    SUBCASE("décaler toutes les valeurs ne change rien") {
      const std::vector<double> v{1, 4, -2, 7.5};
      std::vector<double> decale;
      for (double x : v)
        decale.push_back(x + 1000);
      CHECK(mnp::ecartType(decale) == doctest::Approx(mnp::ecartType(v)));
    }

    SUBCASE("multiplier par c multiplie l'écart-type par |c|") {
      const std::vector<double> v{1, 4, -2, 7.5};
      for (double c : {3.0, -2.0, 0.5}) {
        CAPTURE(c);
        std::vector<double> fois;
        for (double x : v)
          fois.push_back(c * x);
        CHECK(mnp::ecartType(fois) ==
              doctest::Approx(std::abs(c) * mnp::ecartType(v)));
      }
    }

    SUBCASE("toujours ≥ 0") {
      CHECK(mnp::ecartType({-10, -20, -30}) >= 0);
    }

    SUBCASE("vecteur vide : invalid_argument") {
      CHECK_THROWS_AS(mnp::ecartType({}), std::invalid_argument);
    }
  }

} // TEST_SUITE("Utils")
