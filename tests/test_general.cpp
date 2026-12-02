// Tests : version et approx_equal
#include "outils.hpp"

TEST_SUITE("Général") {

TEST_CASE("vérification de version") {
  CHECK_MESSAGE(mnp::version() == "0.0.1", "La version doit suivre le tag git");
}

TEST_CASE("approx_equal : tolérance relative") {
  CHECK(mnp::approx_equal(1.0, 1.0 + 1e-12));
  CHECK_FALSE(mnp::approx_equal(1.0, 1.0 + 1e-6));
  CHECK(mnp::approx_equal(0.0, 1e-12));
  // En absolu, 1e12 et 1e12 + 1 diffèrent de 1 >> 1e-9 ; en relatif, égaux
  CHECK(mnp::approx_equal(1e12, 1e12 + 1));
  CHECK(mnp::Vector({1e12}) == mnp::Vector({1e12 + 1}));
}

} // TEST_SUITE("Général")
