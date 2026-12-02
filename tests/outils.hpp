// Outils communs à tous les fichiers de tests.
// Les fonctions sont « inline » : définies dans un en-tête inclus par plusieurs
// .cpp, elles seraient sinon définies plusieurs fois (erreur de l'éditeur de
// liens, règle de la définition unique).
#pragma once

#include "doctest/doctest.h"
#include "mnp/Linalg.hpp"
#include "mnp/LuDecomposition.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Precision.hpp"
#include "mnp/Vector.hpp"
#include "mnp/version.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numbers>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

// Construit une matrice élément par élément via operator(), pour que les tests
// ne dépendent pas du constructeur vector<vector<double>>.
inline mnp::Matrix fabriquer(const std::vector<std::vector<double>> &valeurs) {
  const int lignes = static_cast<int>(valeurs.size());
  const int colonnes = static_cast<int>(valeurs[0].size());
  mnp::Matrix m(lignes, colonnes);
  for (int i = 0; i < lignes; i++)
    for (int j = 0; j < colonnes; j++)
      m(i, j) = valeurs[i][j];
  return m;
}

inline void verifier_solution(const std::vector<double> &obtenu,
                       const std::vector<double> &attendu) {
  REQUIRE(obtenu.size() == attendu.size());
  for (size_t i = 0; i < attendu.size(); i++) {
    CAPTURE(i);
    CHECK(obtenu[i] == doctest::Approx(attendu[i]));
  }
}

inline void verifier_matrice(const mnp::Matrix &obtenu, const mnp::Matrix &attendu) {
  REQUIRE(obtenu.nbLignes() == attendu.nbLignes());
  REQUIRE(obtenu.nbColonne() == attendu.nbColonne());
  for (int i = 0; i < attendu.nbLignes(); i++)
    for (int j = 0; j < attendu.nbColonne(); j++) {
      CAPTURE(i);
      CAPTURE(j);
      CHECK(obtenu(i, j) == doctest::Approx(attendu(i, j)));
    }
}
