#pragma once
#include "mnp/Matrix.hpp"
#include <vector>

namespace mnp {

/**
 * @brief Matrice de Vandermonde : une ligne (x^d, ..., x, 1) par point
 *
 * Construit la matrice A de la régression polynomiale de degré d, à passer
 * à moindresCarres avec les y. Puissances décroissantes : θ en sortie de
 * moindresCarres est alors {a_d, ..., a_1, a_0}, l'ordre qu'attend Horner.
 * - d = 1 : lignes (x_i, 1)        -> la droite
 * - d = 2 : lignes (x_i², x_i, 1)  -> la parabole
 *
 * @warning Au-delà de quelques degrés, les colonnes deviennent presque
 *          dépendantes et A^T A très mal conditionnée : ramener les x
 *          entre −1 et 1 avant l'ajustement.
 *
 * @param mat Les données, une ligne par point : x est lu en colonne 0, les
 *            autres colonnes (les y, par exemple) sont ignorées.
 * @param d Le degré du polynôme, d ≥ 0.
 * @return Matrice n × (d + 1), n = mat.nbLignes().
 * @throw std::invalid_argument si d < 0.
 */
Matrix matriceVandermonde(const Matrix &mat, const int d);

/**
 * @brief Évalue un polynôme en chaque x par la méthode de Horner
 *
 * p(x) = a_d x^d + ... + a_1 x + a_0 se calcule de l'intérieur vers
 * l'extérieur : p = (...((a_d) x + a_{d-1}) x + ...) x + a_0, soit
 * d multiplications et d additions par point, sans calculer de puissance.
 * Donne le même résultat que matriceVandermonde(points, d) * θ, sans
 * construire la matrice.
 *
 * @param x Les points où évaluer le polynôme.
 * @param theta Les coefficients {a_d, ..., a_1, a_0}, puissances
 *              décroissantes (l'ordre de sortie de moindresCarres sur une
 *              matrice de Vandermonde).
 * @return Les p(x_i), un par élément de x, dans le même ordre ; vide si x
 *         est vide.
 * @throw std::invalid_argument si theta est vide.
 */
std::vector<double> Horner(const std::vector<double> &x,
                           const std::vector<double> &theta);

double mse(std::vector<double> &y, std::vector<double> &y_p);
} // namespace mnp
