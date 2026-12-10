#pragma once

#include <random>

namespace mnp {

/**
 * @brief Générateur de nombres pseudo-aléatoires (Mersenne Twister)
 *
 * Chaque objet possède son propre moteur std::mt19937 et sa graine. On le
 * crée une fois, puis on le passe par référence (Random &) aux fonctions qui
 * tirent des nombres : chaque tirage fait avancer son état.
 *
 * Deux façons de le créer, comme np.random.default_rng() de NumPy :
 * - Random() : graine tirée par std::random_device, la suite change à
 *   chaque exécution (simulations Monte Carlo) ;
 * - Random::graine(n) : graine imposée, la même suite à chaque exécution
 *   (tests, résultats à reproduire).
 *
 * Pour rejouer une exécution lancée avec Random(), afficher getGraine() puis
 * relancer avec Random::graine(cette valeur).
 *
 * @note Non copiable, mais déplaçable : une copie reprendrait l'état du
 *       moteur et tirerait exactement la même suite que l'original.
 */
class Random {
public:
  /**
   * @brief Générateur avec une graine tirée par std::random_device
   *
   * random_device ne sert qu'à produire la graine : tous les tirages passent
   * ensuite par le mt19937. La graine est gardée (voir getGraine()).
   */
  Random() : m_graine(std::random_device{}()), m_gen(m_graine) {}

  /**
   * @brief Générateur à graine imposée, pour une suite reproductible
   *
   * Deux générateurs créés avec la même graine tirent la même suite.
   *
   * @param graine La graine, par exemple 42 ou la valeur de getGraine()
   *               d'une exécution précédente.
   * @return Un Random dont getGraine() vaut graine.
   */
  static Random graine(unsigned int graine);

  /**
   * @brief Tire un réel selon la loi uniforme sur [a, b[
   *
   * Chaque valeur de l'intervalle a la même chance d'être tirée. Moyenne
   * (a + b) / 2, écart-type (b − a) / √12.
   *
   * @param a Borne inférieure, incluse.
   * @param b Borne supérieure, exclue.
   * @return Une valeur x telle que a ≤ x < b.
   * @throw std::invalid_argument si a ≥ b.
   */
  double uniforme(double a, double b);

  /**
   * @brief Tire un réel selon la loi normale N(mu, sigma²)
   *
   * Environ 68 % des valeurs tombent dans [mu − sigma, mu + sigma], 95 %
   * dans [mu − 2 sigma, mu + 2 sigma].
   *
   * @param mu La moyenne.
   * @param sigma L'écart-type, sigma > 0.
   * @return Une valeur réelle, sans borne.
   * @throw std::invalid_argument si sigma ≤ 0.
   */
  double normale(double mu, double sigma);

  Random(const Random &) = delete;
  Random(Random &&) = default;
  Random &operator=(const Random &) = delete;
  Random &operator=(Random &&) = default;

  /**
   * @brief La graine qui a initialisé ce générateur
   *
   * Le mt19937 ne permet pas de la retrouver, elle est donc gardée à part.
   * Ne change pas au fil des tirages.
   *
   * @return La graine passée à graine(n), ou celle tirée par Random().
   */
  unsigned int getGraine() const { return m_graine; }

private:
  /// Utilisé par graine(n) : construire un Random à graine imposée passe
  /// toujours par la fabrique, pour que l'intention se lise dans le code.
  Random(unsigned int g) : m_graine(g), m_gen(m_graine) {}

  /// Déclaré avant m_gen : les membres sont construits dans l'ordre de
  /// déclaration, et m_gen est initialisé à partir de m_graine.
  unsigned int m_graine;
  std::mt19937 m_gen;
};
} // namespace mnp
