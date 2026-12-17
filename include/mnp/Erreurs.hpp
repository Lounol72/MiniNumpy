#pragma once

#include <ios>
#include <stdexcept>

namespace mnp {

/**
 * @brief Un algorithme itératif a divergé : ses valeurs ne sont plus finies
 *
 * Levée quand une valeur suivie par l'algorithme (la norme du gradient, par
 * exemple) devient infinie ou NaN, ce que std::isfinite détecte. C'est une
 * autre erreur qu'une convergence trop lente : continuer ne servirait à rien.
 *
 * Dérive de std::runtime_error : un catch (const std::runtime_error &)
 * l'attrape aussi. Pour la traiter à part, son catch doit venir avant.
 */
class Divergence : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

/**
 * @brief Un algorithme itératif n'a pas convergé dans le nombre de pas permis
 *
 * Les valeurs restent finies (sinon c'est une Divergence), mais le critère
 * d'arrêt n'est jamais atteint : convergence trop lente, ou oscillation sans
 * fin.
 *
 * Dérive de std::runtime_error, comme Divergence : les deux sont sœurs, un
 * catch de l'une n'attrape pas l'autre.
 */
class NonConvergence : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

/**
 * @brief Un fichier à lire n'a pas pu être ouvert
 *
 * Dérive de std::ios_base::failure, l'exception standard des flux : un code
 * qui attrape ios_base::failure l'attrape toujours.
 */
class FichierIntrouvable : public std::ios_base::failure {
public:
  using std::ios_base::failure::failure;
};

} // namespace mnp
