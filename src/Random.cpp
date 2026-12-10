#include "mnp/Random.hpp"
#include <random>
#include <stdexcept>

namespace mnp {
Random Random::graine(unsigned int graine) { return mnp::Random(graine); }
double Random::uniforme(double a, double b) {
  if (a >= b)
    throw std::invalid_argument("a doit être strictement inférieur à b");
  std::uniform_real_distribution<double> dist(a, b);
  return dist(m_gen);
}
double Random::normale(double mu, double sigma) {
  if (sigma <= 0)
    throw std::invalid_argument("sigma doit être supérieur à 0");
  std::normal_distribution<double> dist(mu, sigma);
  return dist(m_gen);
}

} // namespace mnp
