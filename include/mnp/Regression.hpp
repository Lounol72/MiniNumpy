#pragma once
#include "mnp/Matrix.hpp"
#include "mnp/Optimisation.hpp"
#include "mnp/Vector.hpp"
#include <functional>
#include <utility>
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

/**
 * @brief Erreur quadratique moyenne (MSE) entre valeurs mesurées et prédites
 *
 * MSE = (1/N) Σ (y_i − ŷ_i)². Le carré empêche les écarts positifs et
 * négatifs de se compenser et donne plus de poids aux grosses erreurs.
 * C'est la quantité que moindresCarres minimise : pour une même matrice de
 * Vandermonde, aucun autre θ ne donne une MSE plus petite sur les données
 * d'ajustement. Sur des points mis de côté, elle mesure la qualité de la
 * prédiction (surapprentissage si elle remonte quand le degré augmente).
 *
 * Symétrique : (y_i − ŷ_i)² = (ŷ_i − y_i)², donc mse(y, y_p) == mse(y_p, y).
 * Inverser les deux paramètres ne change pas le résultat.
 *
 * Unité : celle de y au carré ; sa racine (RMSE) revient dans l'unité de y.
 *
 * @param y Les N valeurs mesurées.
 * @param y_p Les N valeurs prédites (par exemple Horner(x, θ)), dans le même
 *            ordre que y.
 * @return La MSE, ≥ 0 ; 0 si et seulement si la prédiction est parfaite.
 * @throw std::invalid_argument si y et y_p n'ont pas la même taille, ou s'ils
 *        sont vides (la moyenne n'aurait pas de sens : division par 0).
 */
double mse(const std::vector<double> &y, const std::vector<double> &y_p);

/**
 * @brief Sépare les données en jeu d'ajustement et jeu de test
 *
 * Une ligne sur k part dans le jeu de test : celles dont l'indice a pour
 * reste `decalage` dans la division par k, soit les lignes d, d + k,
 * d + 2k, ... (d = decalage) ; toutes les autres vont dans le jeu
 * d'ajustement. Chaque ligne est copiée entière (x et y restent ensemble),
 * dans un seul des deux jeux, et l'ordre d'origine est conservé dans
 * chacun. La séparation est déterministe : le même appel donne toujours les
 * mêmes jeux.
 *
 * Exemples, n = 7 et k = 3 :
 * - décalage 0 : test = lignes 0, 3, 6 ; ajustement = 1, 2, 4, 5 ;
 * - décalage 1 : test = lignes 1, 4    ; ajustement = 0, 2, 3, 5, 6 ;
 * - décalage 2 : test = lignes 2, 5    ; ajustement = 0, 1, 3, 4, 6.
 *
 * Usage : ajuster θ sur le jeu d'ajustement seulement, puis comparer la MSE
 * sur les deux jeux. Une MSE de test qui remonte quand le degré augmente
 * signale le surapprentissage.
 *
 * Validation croisée : les décalages 0, 1, ..., k − 1 donnent k découpages
 * où chaque ligne passe exactement une fois en test. La moyenne des k MSE de
 * test est bien plus stable qu'un seul découpage.
 *
 * @note Si les lignes sont triées par x, les points de test sont répartis
 *       sur tout l'intervalle. Avec le décalage 0, la ligne 0 (le plus
 *       petit x) en fait partie.
 *
 * @param donnees Les données, une ligne par point, n = donnees.nbLignes()
 *                avec n ≥ 2.
 * @param k Le pas : une ligne sur k va en test, k ≥ 2. Par défaut 2, soit
 *          la moitié des lignes en test.
 * @param decalage Le reste d qui désigne les lignes de test, avec 0 ≤ d < k
 *                 et d < n (sinon aucune ligne n'aurait ce reste). Par
 *                 défaut 0 : les lignes 0, k, 2k, ...
 * @return Une paire de matrices ayant les colonnes de donnees :
 *         - first  : le jeu d'ajustement, n − nbTest lignes ;
 *         - second : le jeu de test, nbTest = ⌈(n − d) / k⌉
 *                    = (n − d + k − 1) / k lignes.
 *         Avec C++17 : `auto [ajustement, test] = separer(donnees, 3, 1);`
 * @throw std::invalid_argument si k ≤ 1 (k = 1 mettrait tout en test, k = 0
 *        diviserait par zéro), si n < 2 (le jeu d'ajustement serait vide),
 *        ou si le décalage est négatif, ≥ k ou ≥ n (le jeu de test serait
 *        vide).
 */
std::pair<Matrix, Matrix> separer(const Matrix &donnees, int k = 2,
                                  int decalage = 0);

/**
 * @brief MSE de test d'une régression polynomiale, par validation croisée
 *
 * Pour chaque décalage d = 0, 1, ..., k − 1 :
 * 1. separer(donnees, k, d) donne un jeu d'ajustement et un jeu de test ;
 * 2. un polynôme de degré `degre` est ajusté par moindresCarres sur le jeu
 *    d'ajustement seulement ;
 * 3. ce polynôme prédit les y du jeu de test (Horner), et la MSE entre ces
 *    prédictions et les vrais y est ajoutée au résultat.
 *
 * Chaque ligne passe exactement une fois en test : les k MSE mesurent la
 * qualité de prédiction sur des points jamais vus à l'ajustement. Leur
 * moyenne est bien plus stable qu'un seul découpage ; c'est elle qu'on
 * compare d'un degré à l'autre pour choisir le degré (elle remonte quand
 * le polynôme surapprend). Équivalent de cross_val_score de scikit-learn,
 * avec des découpages « une ligne sur k » plutôt que des blocs.
 *
 * Seules les MSE de test sont renvoyées : la MSE d'ajustement baisse
 * toujours quand le degré augmente, elle ne sert pas à choisir le degré.
 *
 * Exemple, n = 7, k = 3 : MSE sur les lignes {0, 3, 6} (ajusté sur
 * {1, 2, 4, 5}), puis sur {1, 4}, puis sur {2, 5}.
 *
 * @param donnees Les points, une ligne par point, exactement 2 colonnes :
 *                x en colonne 0, y en colonne 1 ; n = donnees.nbLignes()
 *                avec n ≥ 2.
 * @param degre Le degré du polynôme, 0 ≤ degre < n. Chaque jeu
 *              d'ajustement doit en plus compter au moins degre + 1
 *              points, sinon l'ajustement n'a pas de solution unique.
 * @param k Le nombre de découpages, 2 ≤ k ≤ n. Par défaut 2.
 * @return Les k MSE de test (≥ 0), dans l'ordre des décalages 0 à k − 1.
 * @throw std::invalid_argument si degre ≥ n ou degre < 0, si k ≤ 1, si
 *        n < 2, si donnees n'a pas exactement 2 colonnes, ou si k > n
 *        (levée par separer : un décalage n'aurait aucune ligne de test).
 * @throw std::domain_error si un jeu d'ajustement a moins de degre + 1
 *        points (levée par moindresCarres : A^T A singulière).
 */
std::vector<double> mseValidationCroisee(const Matrix &donnees, int degre, int k = 2);

/**
 * @brief Régression polynomiale par descente de gradient
 *
 * Minimise la MSE en partant de θ = 0, avec gradientPasfixe et le gradient
 * ∇E(θ) = (2/N)·Aᵀ(Aθ − y), où A est la matrice de Vandermonde des points.
 * Donne le même θ que moindresCarres(A, y), à la tolérance d'arrêt près.
 *
 * @warning Normaliser les x avant l'appel (z = (x − moyenne) / écart-type) :
 *          avec de grands x, le pas par défaut fait diverger la descente.
 *
 * @param points Une ligne par point, exactement 2 colonnes : x puis y.
 * @param degre Le degré du polynôme, ≥ 0.
 * @param pas Le pas de la descente, strictement positif.
 * @param nbMaxIterations Le nombre maximal de pas, strictement positif.
 * @param obs Observateur facultatif, voir gradientPasfixe.
 * @return Les coefficients {a_d, ..., a_1, a_0}, puissances décroissantes.
 * @throw std::invalid_argument si points n'a pas 2 colonnes, si degre < 0, ou
 *        si pas ou nbMaxIterations n'est pas strictement positif.
 * @throw mnp::Divergence si le pas est trop grand.
 * @throw mnp::NonConvergence si nbMaxIterations pas ne suffisent pas.
 */
Vector ajusterParDescente(
    const Matrix &points, int degre, double pas = 0.1,
    int nbMaxIterations = NB_MAX_ITERATION,
    const std::function<void(int, const Vector &, double)> &obs = nullptr);

} // namespace mnp
