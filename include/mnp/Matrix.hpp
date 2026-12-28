#pragma once

#include <ostream>
#include <utility>
#include <vector>

#include "mnp/Precision.hpp"
#include "mnp/Random.hpp"
#include "mnp/Vector.hpp"

#ifndef TAILLE_BLOC
#define TAILLE_BLOC 32
#endif // !TAILLE_BLOC

namespace mnp {

class Matrix {
public:
  // ========================================================================
  // Constructeurs
  // ========================================================================

  /**
   * @brief Crée une matrice i × j remplie de 0
   *
   * @param i nombre de lignes
   * @param j nombre de colonnes
   * @throw std::invalid_argument si i <= 0 ou j <= 0 (pas de matrice vide ;
   * la vérification est faite avant toute allocation)
   */
  explicit Matrix(int i, int j);

  /**
   * @brief Crée une matrice à partir d'une liste de lignes
   *
   * @param vect les lignes, toutes de la même longueur
   * @throw std::invalid_argument si vect est vide, si une ligne est vide ou
   * si les lignes n'ont pas toutes la même longueur
   */
  explicit Matrix(const std::vector<std::vector<double>> &vect);

  /// Copie : les deux matrices ont chacune leur tableau
  Matrix(const Matrix &other) = default;

  /**
   * @brief Déplacement : reprend le tableau de other, sans le recopier
   *
   * other devient une matrice vide, 0 × 0 : at() y lève une exception. On peut
   * lui affecter une autre matrice.
   */
  Matrix(Matrix &&other) noexcept
      : ligne(other.ligne), colonne(other.colonne),
        m_values(std::move(other.m_values)) {
    other.ligne = 0;
    other.colonne = 0;
  }

  /**
   * @brief Matrice identité n × n
   * @throw std::invalid_argument si n <= 0
   */
  static Matrix identity(int n);
  /**
   * @brief Matrice remplie de 0 de taille m × n
   * @throw std::invalid_argument si m <= 0 ou n <= 0
   */
  static Matrix zeros(int m, int n);
  /**
   * @brief Matrice remplie de 1 de taille m × n
   * @throw std::invalid_argument si m <= 0 ou n <= 0
   */
  static Matrix ones(int m, int n);

  /**
   * @brief Matrice m × n de valeurs tirées selon la loi uniforme sur [0, 1[
   *
   * Équivalent de rng.random((m, n)) en NumPy. Les cases sont remplies ligne
   * par ligne, (0,0), (0,1), ..., (1,0), ..., avec m × n appels à
   * gen.uniforme(0, 1) : le générateur de l'appelant avance d'autant, donc
   * deux appels avec le même gen donnent deux matrices différentes, et
   * Random::graine(gen.getGraine()) rejoue les deux.
   *
   * @param m Nombre de lignes, m > 0.
   * @param n Nombre de colonnes, n > 0.
   * @param gen Le générateur, modifié par les tirages.
   * @return La matrice, chaque valeur x vérifiant 0 ≤ x < 1.
   * @throw std::invalid_argument si m <= 0 ou n <= 0
   */
  static Matrix random(int m, int n, mnp::Random &gen);

  /**
   * @brief Matrice m × n de valeurs tirées selon la loi normale N(mu, sigma²)
   *
   * Équivalent de rng.normal(mu, sigma, (m, n)) en NumPy. Mêmes règles que
   * random : remplissage ligne par ligne, m × n appels à
   * gen.normale(mu, sigma), le générateur de l'appelant avance d'autant.
   * Pour les poids initiaux de NNFS (0,01 × N(0, 1)) : normale(m, n, 0, 0.01,
   * gen).
   *
   * @param m Nombre de lignes, m > 0.
   * @param n Nombre de colonnes, n > 0.
   * @param mu La moyenne.
   * @param sigma L'écart-type, sigma > 0.
   * @param gen Le générateur, modifié par les tirages.
   * @return La matrice.
   * @throw std::invalid_argument si m <= 0, n <= 0 ou sigma <= 0
   */
  static Matrix normale(int m, int n, double mu, double sigma,
                        mnp::Random &gen);

  // ========================================================================
  // Propriétés
  // ========================================================================

  /// Vrai si la matrice est carrée (n × n)
  bool isSquare() const;
  /// Vrai si tous les éléments sont nuls (à PRECISION près)
  bool isZero() const;
  /// Vrai si la matrice est l'identité (à PRECISION près)
  bool isIdentity() const;

  /// Transposée : (i, j) → (j, i)
  Matrix transpose() const;

  /**
   * @brief Ajoute v comme dernière colonne : n × p devient n × (p + 1)
   *
   * Sur place : le tableau est agrandi, puis les éléments sont décalés de la
   * fin vers le début (la ligne i avance de i cases). Coût O(n·p).
   * @return *this, pour enchaîner les appels
   * @throw std::invalid_argument si v n'a pas nbLignes() éléments (la matrice
   * n'est alors pas modifiée)
   */
  Matrix &ajouterColonne(const mnp::Vector &v);

  /**
   * @brief Ajoute v comme dernière ligne : n × p devient (n + 1) × p
   *
   * Les éléments de v sont ajoutés à la fin du stockage par lignes, sans
   * déplacer les autres. Coût O(p).
   * @return *this, pour enchaîner les appels
   * @throw std::invalid_argument si v n'a pas nbColonne() éléments (la matrice
   * n'est alors pas modifiée)
   */
  Matrix &ajouterLigne(const mnp::Vector &v);
  int nbLignes() const { return ligne; }
  int nbColonne() const { return colonne; }
  std::vector<double> getLigne(int index) const;
  std::vector<double> getColonne(int index) const;

  double determinant() const;

  // ========================================================================
  // Accès aux éléments
  // ========================================================================

  /**
   * @brief Élément (i, j)
   * @return double
   */
  double &operator()(int i, int j) { return m_values[idx(i, j)]; }
  const double &operator()(int i, int j) const { return m_values[idx(i, j)]; }

  /**
   * @brief Élément (i, j)
   * @throw std::invalid_argument si (i, j) est hors de la matrice
   */
  double &at(int i, int j);
  const double &at(int i, int j) const;

  // ========================================================================
  // Opérateurs
  // ========================================================================

  /**
   * @brief Affectation, par copie (a = b) ou par déplacement (a = std::move(b))
   *
   * other est passée par valeur : l'appel la construit par copie ou par
   * déplacement, puis on échange les membres (copy-and-swap). Si la copie
   * échoue faute de mémoire, c'est avant l'échange : *this n'est pas modifiée.
   */
  Matrix &operator=(Matrix other) noexcept {
    std::swap(ligne, other.ligne);
    std::swap(colonne, other.colonne);
    m_values.swap(other.m_values);
    return *this;
  }

  Matrix &operator+=(const Matrix &other);
  Matrix &operator-=(const Matrix &other);
  friend Matrix operator+(Matrix lhs, const Matrix &rhs);
  friend Matrix operator-(Matrix lhs, const Matrix &rhs);

  /**
   * @brief Produit matriciel, ordre de boucles i, k, j
   *
   * Pour chaque ligne i de A et chaque k, A(i,k) est lu une seule fois puis
   * multiplié par toute la ligne k de B, ajoutée à la ligne i du résultat.
   * Dans la boucle intérieure, B et le résultat sont parcourus case par case,
   * dans l'ordre où ils sont rangés en mémoire.
   *
   * @throw std::invalid_argument si colonnes de A != lignes de B
   */
  Matrix operator*(const Matrix &other) const;

  /**
   * @brief Matrice × vecteur : le vecteur est vu comme une colonne
   *
   * @return une Matrix n × 1 (choix de conception : tout est matrice)
   * @throw std::invalid_argument si la taille du vecteur != colonnes de m
   */
  friend Matrix operator*(const Matrix &m, const std::vector<double> &vect);

  Matrix operator+() const;
  Matrix operator-() const;

  /**
   * @brief Égalité élément par élément, à PRECISION près
   * @throw std::invalid_argument si les tailles diffèrent
   */
  bool operator==(const Matrix &m) const;

  /**
   * @brief Affiche la matrice à la manière de NumPy, colonnes alignées
   *
   * L'état du flux (précision, flags) est restauré après l'affichage.
   */
  friend std::ostream &operator<<(std::ostream &out, const Matrix &m);

  // ========================================================================
  // Itérateurs
  // ========================================================================

  using iterator = std::vector<double>::iterator;
  using const_iterator = std::vector<double>::const_iterator;

  /**
   * @brief Parcours de tous les éléments, dans l'ordre du stockage par lignes
   *
   * (0,0), (0,1), …, (0,n-1), puis (1,0), … : pour [[1, 2, 3], [4, 5, 6]], la
   * boucle `for (double x : m)` lit 1, 2, 3, 4, 5, 6. Ce n'est pas le choix de
   * NumPy, où `for ligne in A` parcourt les lignes. Cet ordre fait partie du
   * contrat (il est testé) : changer de stockage le changerait.
   *
   * Les itérateurs restent valides tant que la taille de la matrice ne change
   * pas. Une affectation `m = autre` les invalide (le tableau est remplacé),
   * de même que tout ajout de ligne ou de colonne.
   */
  iterator begin() { return m_values.begin(); }
  iterator end() { return m_values.end(); }
  const_iterator begin() const { return m_values.begin(); }
  const_iterator end() const { return m_values.end(); }

private:
  /// Position de l'élément (i, j) dans m_values (rangement par lignes)
  int idx(int i, int j) const { return i * colonne + j; }
  Matrix mat_mult_seq(const Matrix &other) const;

  int ligne;
  int colonne;
  std::vector<double> m_values;
};

} // namespace mnp
