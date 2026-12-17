#include "mnp/Optimisation.hpp"
#include "mnp/Erreurs.hpp"
#include "mnp/Precision.hpp"
#include "mnp/Vector.hpp"
#include <cmath>
#include <stdexcept>

namespace mnp {

mnp::Vector
gradientPasfixe(const mnp::Vector &x0,
                const std::function<Vector(Vector)> &gradient, const double &a,
                int nbMaxIterations,
                const std::function<void(int, const Vector &, double)> &obs) {
  if (a <= 0)
    throw std::invalid_argument("");
  if (nbMaxIterations <= 0)
    throw std::invalid_argument(
        "le nombre maximal d'itérations doit être strictement positif");
  // x ← x − η·∇f(x)
  Vector res(x0);
  for (int i = 0; i < nbMaxIterations; i++) {
    Vector g(gradient(res));
    double norme = g.norme();
    if (obs)
      obs(i, res, norme);
    if (!std::isfinite(norme))
      throw Divergence(
          "la descente a divergé : norme du gradient infinie ou NaN");
    if (norme < PRECISION)
      return res;
    for (size_t j = 0; j < res.size(); j++)
      res[j] -= a * g[j];
  }

  throw NonConvergence("la descente n'a pas convergé");
}
} // namespace mnp
