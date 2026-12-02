#include "mnp/Linalg.hpp"
#include "mnp/LuDecomposition.hpp"
#include "mnp/Matrix.hpp"
#include "mnp/Precision.hpp"
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

std::vector<double> mnp::solve(const mnp::Matrix &m,
                               const std::vector<double> &v) {
  return mnp::LuDecomposition(m).resoudre(v);
}

void mnp::pivotDeGauss(mnp::Matrix &m_x) {
  for (int i = 0; i < m_x.nbLignes(); i++) {
    int lignePivot = i;
    double pivot = m_x(i, i);
    // Trouver le plus grand pivot
    for (int y = i + 1; y < m_x.nbLignes(); y++) {
      if (std::fabs(m_x(y, i)) > std::fabs(pivot)) {
        lignePivot = y;
        pivot = m_x(y, i);
      }
    }
    if (lignePivot != i) {
      // swap lignes
      for (int y = 0; y < m_x.nbColonne(); y++)
        std::swap(m_x(i, y), m_x(lignePivot, y));
    }
    // Vérification de matrice singulière
    if (approx_equal(pivot, 0)) {
      throw std::domain_error(
          "Matrice Singulière : pas de pivot non nul en colonne <" +
          std::to_string(i) + ">");
    }
    for (int y = i + 1; y < m_x.nbLignes(); y++) {
      double facteur = (m_x(y, i) / pivot);
      for (int j = i; j < m_x.nbColonne(); j++)
        m_x(y, j) = m_x(y, j) - (facteur * m_x(i, j));
    }
  }
}

std::vector<double> mnp::remontee(const mnp::Matrix &m) {
  std::vector<double> res(m.nbColonne() - 1);

  // Boucle pour l'accès aux valeurs
  for (int i = static_cast<int>(res.size()) - 1; i >= 0; i--) {
    double intermediaire = 0;
    for (int j = i + 1; j < static_cast<int>(res.size()); j++)
      intermediaire -= m(i, j) * res.at(j);

    res.at(i) = (m(i, static_cast<int>(res.size())) +
                 intermediaire) / // derniere colonne
                m(i, i);          // valeur dans la matrice
  }

  return res;
}

// carnet: debutRegression
std::vector<double> mnp::regressionLineaire(const mnp::Matrix &m) {
  // 2 colonnes (x, y) et au moins 2 points : par un seul point passent une
  // infinité de droites
  if (m.nbColonne() != 2 || m.nbLignes() < 2) {
    throw std::domain_error("Calculer les moindres carrés est impossible avec "
                            "cette matrice de points");
  }
  // Calcul des moyennes
  double moy_x = 0, moy_y = 0;
  for (int i = 0; i < m.nbLignes(); i++) {
    moy_x += m(i, 0);
    moy_y += m(i, 1);
  }
  moy_x /= m.nbLignes();
  moy_y /= m.nbLignes();
  // Sommes centrées : covariance de x et y, variance de x
  double cov_xy = 0, var_x = 0, sum_x2 = 0;
  for (int i = 0; i < m.nbLignes(); i++) {
    cov_xy += (m(i, 0) - moy_x) * (m(i, 1) - moy_y);
    var_x += (m(i, 0) - moy_x) * (m(i, 0) - moy_x);
    sum_x2 += m(i, 0) * m(i, 0);
  }
  if (var_x <= PRECISION_MOINDRE_CARRE * sum_x2) {
    throw std::domain_error("Fonction verticale");
  }
  double a = cov_xy / var_x;
  return std::vector<double>({a, moy_y - a * moy_x});
}
// carnet: finRegression

std::vector<double> mnp::moindresCarres(const mnp::Matrix &m,
                                        const std::vector<double> &v) {
  mnp::Matrix aT = m.transpose();
  return mnp::solve(aT * m, (aT * v).getColonne(0));
}
