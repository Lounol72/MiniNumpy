#pragma once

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
 * @param nbMaxIterations nombre maximal d'itérations, strictement positif.
 *        10 000 suffisent sur une vallée peu étroite ; sur Rosenbrock, il en
 *        faut des dizaines de milliers.
 * @param obs observateur facultatif, appelé une fois par itération avec
 *        (i, x, ‖∇f(x)‖) : i compte à partir de 0, x est le point où le
 *        gradient vient d'être calculé, avant le pas. L'appel a lieu avant les
 *        tests d'arrêt : il voit donc x0 (i = 0), le point renvoyé (dernier
 *        appel), et le point où la descente a divergé, juste avant
 *        l'exception. En partant du minimum, il est appelé une seule fois.
 * @return le point x trouvé (et non la valeur f(x))
 * @throw std::invalid_argument si a <= 0 ou nbMaxIterations <= 0
 * @throw mnp::Divergence si la norme du gradient devient infinie ou NaN
 * @throw mnp::NonConvergence si la pente n'est pas presque nulle après
 *        nbMaxIterations pas, sans diverger (oscillation, convergence trop
 *        lente)
 */
mnp::Vector gradientPasfixe(
    const mnp::Vector &x0, const std::function<Vector(Vector)> &gradient,
    const double &a, int nbMaxIterations = NB_MAX_ITERATION,
    const std::function<void(int, const Vector &, double)> &obs = nullptr);
} // namespace mnp
