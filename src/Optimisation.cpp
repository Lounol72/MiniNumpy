#include "mnp/Optimisation.hpp"
#include "mnp/Precision.hpp"
#include "mnp/Vector.hpp"
#include <stdexcept>

namespace mnp {

mnp::Vector gradientPasfixe(const mnp::Vector &x0,
                            const std::function<Vector(Vector)> &gradient,
                            const double &a) {
  if (a <= 0)
    throw std::invalid_argument("");
  // x ← x − η·∇f(x)
  Vector res(x0);
  for (int i = 0; i < NB_MAX_ITERATION; i++) {
    Vector g(gradient(res));
    if (g.norme() < PRECISION)
      return res;
    for (size_t j = 0; j < res.size(); j++)
      res[j] -= a * g[j];
  }

  throw std::runtime_error("la descente n'a pas convergé");
}
} // namespace mnp
