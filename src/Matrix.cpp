#include "mnp/Matrix.hpp"

#include "mnp/LuDecomposition.hpp"
#include "mnp/Random.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <execution>
#include <iomanip>
#include <ranges>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace mnp {

// ==========================================================================
// Constructeurs
// ==========================================================================

Matrix::Matrix(int i, int j) : ligne(i), colonne(j) {
  if (ligne <= 0 || colonne <= 0)
    throw std::invalid_argument("Error: empty matrix");

  m_values = std::vector<double>(ligne * colonne, 0.0);
}

Matrix::Matrix(const std::vector<std::vector<double>> &vect)
    : ligne(vect.size()), colonne(vect.empty() ? 0 : vect[0].size()) {
  if (ligne <= 0 || colonne <= 0)
    throw std::invalid_argument("Error: empty matrix");

  m_values = std::vector<double>(ligne * colonne, 0.0);

  for (int i = 0; i < ligne; i++) {
    if (static_cast<int>(vect[i].size()) != colonne)
      throw std::invalid_argument("Error: all lines must have the same length");
    for (int j = 0; j < colonne; j++)
      m_values[idx(i, j)] = vect[i][j];
  }
}

Matrix Matrix::identity(int n) {
  Matrix m(n, n);
  for (int i = 0; i < n; i++)
    m.m_values[m.idx(i, i)] = 1.0;
  return m;
}

Matrix Matrix::zeros(int m, int n) {
  Matrix mat(m, n);
  return mat;
}
Matrix Matrix::ones(int m, int n) {
  Matrix mat(m, n);
  std::for_each(mat.begin(), mat.end(), [](double &x) { x = 1.0; });
  return mat;
}

Matrix Matrix::random(int m, int n, mnp::Random &gen) {
  Matrix mat(m, n);
  // Ligne par ligne, un tirage par case : gen avance de m × n tirages
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      mat(i, j) = gen.uniforme(0, 1);
  return mat;
}

Matrix Matrix::normale(int m, int n, double mu, double sigma,
                       mnp::Random &gen) {
  Matrix mat(m, n);
  // Ligne par ligne, un tirage par case ; sigma <= 0 est refusé par
  // gen.normale dès la première case
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      mat(i, j) = gen.normale(mu, sigma);
  return mat;
}
// ==========================================================================
// Propriétés
// ==========================================================================

bool Matrix::isSquare() const { return ligne == colonne; }

bool Matrix::isZero() const {
  return std::all_of(m_values.begin(), m_values.end(),
                     [](double x) { return std::fabs(x) < PRECISION; });
}

bool Matrix::isIdentity() const {
  if (!isSquare())
    return false;

  for (int i = 0; i < ligne; i++)
    for (int j = 0; j < colonne; j++) {
      const double attendu = (i == j) ? 1.0 : 0.0;
      if (std::fabs(m_values[idx(i, j)] - attendu) >= PRECISION)
        return false;
    }
  return true;
}

Matrix Matrix::transpose() const {
  Matrix t(colonne, ligne);
  for (int i = 0; i < ligne; i++)
    for (int j = 0; j < colonne; j++)
      t.m_values[t.idx(j, i)] = m_values[idx(i, j)];
  return t;
}

// ==========================================================================
// Accès aux éléments
// ==========================================================================

Matrix &Matrix::ajouterColonne(const mnp::Vector &v) {
  if (static_cast<int>(v.size()) != ligne) {
    throw std::invalid_argument("Error: cannot add column if not same size");
  }
  const int nouvelles = colonne + 1;
  // Si resize lève une exception (mémoire pleine), rien n'a encore changé
  m_values.resize(ligne * nouvelles);

  // L'élément (i, j) passe de la position i·colonne + j à i·(colonne+1) + j :
  // il avance de i cases (une par ligne au-dessus de lui, qui a grandi).
  // Sa destination n'est jamais avant sa source, donc en parcourant de la
  // fin vers le début, on n'écrase jamais un élément pas encore déplacé.
  for (int i = ligne - 1; i >= 0; i--) {
    m_values[i * nouvelles + colonne] =
        v[i]; // la nouvelle case, en fin de ligne
    for (int j = colonne - 1; j >= 0; j--)
      m_values[i * nouvelles + j] = m_values[idx(i, j)]; // idx : ancien colonne
  }

  colonne = nouvelles; // seulement maintenant : idx() lisait l'ancien stockage
  return *this;
}
Matrix &Matrix::ajouterLigne(const mnp::Vector &v) {
  if (static_cast<int>(v.size()) != colonne) {
    throw std::invalid_argument("Error: cannot add line if not same size");
  }

  m_values.insert(m_values.end(), v.begin(), v.end());
  ligne++;
  return *this;
}

double Matrix::determinant() const {
  mnp::LuDecomposition luDecomp(*this);
  return luDecomp.determinant();
}

double &Matrix::at(int i, int j) {
  if (i < 0 || i >= ligne || j < 0 || j >= colonne)
    throw std::invalid_argument("Error: invalid index not in matrix");
  return m_values[idx(i, j)];
}
const double &Matrix::at(int i, int j) const {
  if (i < 0 || i >= ligne || j < 0 || j >= colonne)
    throw std::invalid_argument("Error: invalid index not in matrix");
  return m_values[idx(i, j)];
}

std::vector<double> Matrix::getLigne(int index) const {
  if (index < 0 || index >= ligne)
    throw std::out_of_range("Error: invalid index <" + std::to_string(index) +
                            "> doesn't exist");
  auto debut = m_values.begin() + idx(index, 0);
  return {debut, debut + colonne};
}

std::vector<double> Matrix::getColonne(int index) const {
  if (index < 0 || index >= colonne)
    throw std::out_of_range("Error: invalid index <" + std::to_string(index) +
                            "> doesn't exist");
  std::vector<double> res;
  res.reserve(ligne);
  for (int i = 0; i < ligne; i++) {
    res.push_back(m_values[idx(i, index)]);
  }
  return res;
}

// ==========================================================================
// Opérateurs
// ==========================================================================

Matrix &Matrix::operator+=(const Matrix &other) {
  if (ligne != other.ligne || colonne != other.colonne)
    throw std::invalid_argument(
        "Error: Cannot add up 2 matrices of different size");
  for (std::size_t k = 0; k < m_values.size(); k++)
    m_values[k] += other.m_values[k];
  return *this;
}

Matrix &Matrix::operator-=(const Matrix &other) {
  if (ligne != other.ligne || colonne != other.colonne)
    throw std::invalid_argument(
        "Error: Cannot substract 2 matrices of different size");
  for (std::size_t k = 0; k < m_values.size(); k++)
    m_values[k] -= other.m_values[k];
  return *this;
}

Matrix operator+(Matrix lhs, const Matrix &rhs) { return lhs += rhs; }
Matrix operator-(Matrix lhs, const Matrix &rhs) { return lhs -= rhs; }

Matrix Matrix::mat_mult_seq(const Matrix &other) const {
  Matrix res(ligne, other.colonne); // rempli de 0
  const int p = other.colonne;
  for (int i = 0; i < ligne; i++) {
    double *ligne_res = &res.m_values[res.idx(i, 0)]; // ligne i du résultat
    for (int k = 0; k < colonne; k++) {
      const double a_ik = m_values[idx(i, k)];
      const double *ligne_b = &other.m_values[other.idx(k, 0)]; // ligne k de B
      for (int j = 0; j < p; j++)
        ligne_res[j] += a_ik * ligne_b[j];
    }
  }
  return res;
}

// carnet: debutProduit
Matrix Matrix::operator*(const Matrix &other) const {
  if (colonne != other.ligne)
    throw std::invalid_argument(
        "Error: cannot multiply, columns of A != lines of B");

  const int M = ligne;
  const int K = colonne;
  const int N = other.colonne;
  if (static_cast<long long>(M) * K * N < 500000 || M < TAILLE_BLOC) {
    return mat_mult_seq(other);
  }

  Matrix res(M, N); // rempli de 0

  const int num_blocks_M = (M + TAILLE_BLOC - 1) / TAILLE_BLOC;
  auto block_rows = std::views::iota(0, num_blocks_M);
  std::for_each(std::execution::par_unseq, block_rows.begin(), block_rows.end(),
                [&](int bi) {
                  const int ii = bi * TAILLE_BLOC;
                  const int i_max = std::min(ii + TAILLE_BLOC, M);

                  for (int kk = 0; kk < K; kk += TAILLE_BLOC) {
                    const int k_max = std::min(kk + TAILLE_BLOC, K);

                    for (int jj = 0; jj < N; jj += TAILLE_BLOC) {
                      const int j_max = std::min(jj + TAILLE_BLOC, N);

                      for (int i = ii; i < i_max; ++i) {
                        double *ligne_res = &res.m_values[res.idx(i, 0)];
                        for (int k = kk; k < k_max; ++k) {
                          const double a_ik = m_values[idx(i, k)];
                          const double *ligne_b =
                              &other.m_values[other.idx(k, 0)];
                          for (int j = jj; j < j_max; ++j) {
                            ligne_res[j] += a_ik * ligne_b[j];
                          }
                        }
                      }
                    }
                  }
                });
  return res;
}
// carnet: finProduit

Matrix operator*(const Matrix &m, const std::vector<double> &vect) {
  if (m.colonne != static_cast<int>(vect.size()))
    throw std::invalid_argument(
        "Error: cannot multiply, vector size != columns of the matrix");

  Matrix res(m.ligne, 1);
  for (int i = 0; i < m.ligne; i++) {
    double somme = 0.0;
    for (int k = 0; k < m.colonne; k++)
      somme += m.m_values[m.idx(i, k)] * vect[k];
    res.m_values[i] = somme;
  }
  return res;
}

Matrix Matrix::operator+() const { return *this; }

Matrix Matrix::operator-() const {
  Matrix m(ligne, colonne);
  for (std::size_t k = 0; k < m_values.size(); k++)
    m.m_values[k] = -m_values[k];
  return m;
}

bool Matrix::operator==(const Matrix &m) const {
  if (ligne != m.ligne || colonne != m.colonne)
    return false;
  for (std::size_t k = 0; k < m_values.size(); k++)
    if (std::fabs(m_values[k] - m.m_values[k]) >= PRECISION)
      return false;
  return true;
}

// ==========================================================================
// Affichage
// ==========================================================================

std::ostream &operator<<(std::ostream &out, const Matrix &m) {
  const int precision = 3;

  // 1) Mesure : largeur du nombre le plus long, une fois formaté
  std::size_t largeur = 0;
  for (double x : m.m_values) {
    std::ostringstream t;
    t << std::fixed << std::setprecision(precision) << x;
    largeur = std::max(largeur, t.str().size());
  }

  // 2) Affichage, puis restauration de l'état du flux
  const auto precision_avant = out.precision();
  const auto flags_avant = out.flags();

  out << std::fixed << std::setprecision(precision) << "[[";
  for (int i = 0; i < m.ligne; i++) {
    if (i != 0)
      out << "]\n [";
    for (int j = 0; j < m.colonne; j++)
      out << ' ' << std::setw(static_cast<int>(largeur))
          << m.m_values[m.idx(i, j)];
  }
  out << "]]";

  out.precision(precision_avant);
  out.flags(flags_avant);
  return out;
}

} // namespace mnp
