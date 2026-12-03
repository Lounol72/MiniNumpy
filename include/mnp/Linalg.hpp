#pragma once

#include "mnp/Matrix.hpp"
#include "mnp/Precision.hpp"
#include <vector>

namespace mnp {

/**
 * @brief Trouve la solution pour la matrice m selon le vecteur v
 *
 * @param m mnp::Matrix
 * @param v std::vector
 */
std::vector<double> solve(const mnp::Matrix &m, const std::vector<double> &v);

/**
 * @brief Élimination de Gauss avec pivot partiel, sur place
 *
 * À chaque colonne i, choisit comme pivot l'élément de plus grande valeur
 * absolue des lignes i à n-1, échange les lignes, puis annule les éléments
 * sous le pivot. À la fin, m est triangulaire supérieure (sur ses
 * nbLignes() premières colonnes). Les colonnes en plus (par exemple le
 * second membre b d'une matrice augmentée) subissent les mêmes opérations.
 *
 * @param[in,out] m Matrice à au moins nbLignes() colonnes, modifiée sur place
 * @throw std::domain_error si un pivot est nul (au sens de approx_equal) :
 *        matrice singulière. m est alors laissée à moitié transformée.
 */
void pivotDeGauss(mnp::Matrix &m);

/**
 * @brief Algorithme de remontée permettant de résoudre un système d'équations
 * linéaire
 *
 * @param m Matrice triangulaire
 */
std::vector<double> remontee(const mnp::Matrix &m);

/**
 * @brief Régression linéaire simple par les moindres carrés
 *
 * Cherche la droite y = a x + b qui minimise la somme des carrés des
 * écarts verticaux sum_i (y_i - (a x_i + b))^2. Formule fermée :
 * a = cov(x, y) / var(x) et b = moy(y) - a moy(x). Le calcul est fait en
 * deux passes (moyennes, puis sommes centrées) pour éviter la perte de
 * précision de E[x^2] - E[x]^2 quand les x sont grands.
 *
 * @param m Matrice de points, une ligne par point : colonne 0 = x,
 *          colonne 1 = y. Au moins 2 lignes.
 * @return {a, b} : la pente puis l'ordonnée à l'origine.
 * @throw std::domain_error si m n'a pas exactement 2 colonnes, si elle a
 *        moins de 2 lignes (une infinité de droites), ou si tous les x
 *        sont égaux (droite verticale, pas de forme a x + b). « Égaux »
 *        veut dire var(x) <= PRECISION_MOINDRE_CARRE * sum x_i^2 : l'écart
 *        entre les x n'est plus que de l'arrondi.
 */
std::vector<double> regressionLineaire(const mnp::Matrix &m);

/**
 * @brief Moindres carrés généraux : meilleur θ tel que m θ ≈ v
 *
 * Minimise ||v - m θ||^2 en résolvant les équations normales
 * m^T m θ = m^T v par décomposition LU. Le modèle est choisi par
 * l'appelant à travers les colonnes de m, une colonne par « ingrédient » :
 * - droite y = a x + b       : lignes (x_i, 1)        -> θ = {a, b}
 * - parabole y = a x² + b x + c : lignes (x_i², x_i, 1) -> θ = {a, b, c}
 * Pour une droite, le résultat est celui de regressionLineaire.
 *
 * @warning Former m^T m élève le conditionnement au carré
 *          (κ(m^T m) = κ(m)^2) : sur des colonnes presque dépendantes, la
 *          précision chute. regressionLineaire est plus stable pour une
 *          droite.
 *
 * @param m Matrice n × p : une ligne par point, une colonne par coefficient
 *          inconnu. Il faut au moins p points et des colonnes indépendantes.
 * @param v Les n valeurs mesurées y_i, dans l'ordre des lignes de m.
 * @return θ, les p coefficients, dans l'ordre des colonnes de m.
 * @throw std::invalid_argument si v n'a pas m.nbLignes() éléments.
 * @throw std::domain_error si m^T m est singulière : colonnes dépendantes
 *        (par exemple tous les x égaux pour une droite) ou moins de points
 *        que de coefficients (n < p).
 */
std::vector<double> moindresCarres(const mnp::Matrix &m,
                                   const std::vector<double> &v);

} // namespace mnp
