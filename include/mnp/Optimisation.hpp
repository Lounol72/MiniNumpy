#pragma once

#include "mnp/Matrix.hpp"
#include "mnp/Vector.hpp"
#include <functional>

namespace mnp {
/// Nombre maximal de pas d'une descente, par défaut : au-delà, on considère
/// qu'elle ne converge pas.
constexpr int NB_MAX_ITERATION = 10000;

/**
 * @brief Cherche un minimum d'une fonction f par descente de gradient à pas
 * fixe
 *
 * Répète x ← x − a·∇f(x) à partir de x0, et s'arrête dès que la pente est
 * presque nulle : ‖∇f(x)‖ < PRECISION. f elle-même n'est pas demandée, seul
 * son gradient sert. La dimension est celle de x0.
 *
 * C'est a qui est fixe, pas la distance parcourue : le déplacement a·‖∇f(x)‖
 * diminue quand la pente s'adoucit. Un a trop petit demande beaucoup de pas,
 * un a trop grand fait osciller ou diverger.
 *
 * Une pente nulle ne garantit pas un minimum global : ce peut être un minimum
 * local, ou un point col si on part exactement dessus.
 *
 * @param x0 point de départ
 * @param gradient fonction qui renvoie ∇f(x), de même taille que x
 * @param a pas (taux d'apprentissage η), strictement positif
 * @param nbMaxIterations nombre maximal de pas, strictement positif : le
 *        point atteint par le dernier pas est encore testé. 10 000 suffisent sur une vallée peu étroite ; sur Rosenbrock, il en
 *        faut des dizaines de milliers.
 * @param obs observateur facultatif, appelé une fois par itération avec
 *        (i, x, ‖∇f(x)‖) : i compte à partir de 0, x est le point où le
 *        gradient vient d'être calculé, avant le pas. L'appel a lieu avant les
 *        tests d'arrêt : il voit donc x0 (i = 0), le point renvoyé (dernier
 *        appel), et le point où la descente a divergé, juste avant
 *        l'exception. En partant du minimum, il est appelé une seule fois ;
 *        au plus nbMaxIterations + 1 fois en tout.
 * @return le point x trouvé (et non la valeur f(x))
 * @throw std::invalid_argument si a n'est pas strictement positif (NaN
 *        compris), si nbMaxIterations <= 0, ou si le gradient n'a pas la
 *        taille de x
 * @throw mnp::Divergence si la norme du gradient devient infinie ou NaN
 * @throw mnp::NonConvergence si la pente n'est pas presque nulle après
 *        nbMaxIterations pas, sans diverger (oscillation, convergence trop
 *        lente)
 */
mnp::Vector gradientPasfixe(
    const mnp::Vector &x0,
    const std::function<Vector(const Vector &)> &gradient, const double &a,
    int nbMaxIterations = NB_MAX_ITERATION,
    const std::function<void(int, const Vector &, double)> &obs = nullptr);

/**
 * @brief Cherche un point où le gradient de f s'annule, par la méthode de
 * Newton
 *
 * À chaque pas, résout H(x)·d = ∇f(x) (décomposition LU, sans inverser H),
 * puis fait x ← x − a·d, à partir de x0. S'arrête dès que ‖∇f(x)‖ <
 * PRECISION. f elle-même n'est pas demandée : seuls son gradient et sa
 * hessienne servent. La dimension est celle de x0.
 *
 * Avec a = 1 (Newton pur), une fonction quadratique à hessienne inversible
 * est résolue en un seul pas. Un a < 1 donne un Newton amorti : des pas plus
 * courts, plus prudents loin de la solution.
 *
 * Newton cherche ∇f = 0, pas un minimum : contrairement à la descente de
 * gradient, il peut converger vers un maximum ou un point col si la hessienne
 * n'y est pas définie positive.
 *
 * @param x0 point de départ
 * @param gradient fonction qui renvoie ∇f(x), de même taille que x
 * @param hessienne fonction qui renvoie H(x), matrice carrée n×n, avec n la
 *        taille de x
 * @param a amortissement du pas, strictement positif ; 1 par défaut
 * @param nbMaxIterations nombre maximal de pas, strictement positif : le
 *        point atteint par le dernier pas est encore testé. Avec a = 1, une
 *        quadratique est résolue avec nbMaxIterations = 1.
 * @param obs observateur facultatif, appelé une fois par itération avec
 *        (i, x, ‖∇f(x)‖), comme pour gradientPasfixe : i compte à partir de
 *        0, x est le point où le gradient vient d'être calculé, avant le pas.
 *        L'appel a lieu avant les tests d'arrêt : il voit x0 (i = 0), le
 *        point renvoyé (dernier appel), et le point où la méthode a divergé,
 *        juste avant l'exception. Sur une quadratique avec a = 1, il est
 *        appelé deux fois. Au plus nbMaxIterations + 1 appels en tout.
 * @return le point x trouvé (et non la valeur f(x))
 * @throw std::invalid_argument si a n'est pas strictement positif (NaN
 *        compris), si nbMaxIterations <= 0, si le gradient n'a pas la taille
 *        de x, ou si la hessienne n'est pas carrée de cette taille
 * @throw std::domain_error si la hessienne est singulière en un point où le
 *        gradient n'est pas encore presque nul (au point final, elle n'est
 *        pas calculée)
 * @throw mnp::Divergence si la norme du gradient devient infinie ou NaN
 * @throw mnp::NonConvergence si le gradient n'est pas presque nul après
 *        nbMaxIterations pas, sans diverger
 */
mnp::Vector methodeNewton(
    const mnp::Vector &x0,
    const std::function<Vector(const Vector &)> &gradient,
    const std::function<Matrix(const Vector &)> &hessienne, const double &a = 1,
    int nbMaxIterations = NB_MAX_ITERATION,
    const std::function<void(int, const Vector &, double)> &obs = nullptr);
} // namespace mnp
