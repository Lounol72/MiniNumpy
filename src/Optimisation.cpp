#include "mnp/Optimisation.hpp"
#include "mnp/Erreurs.hpp"
#include "mnp/LuDecomposition.hpp"
#include "mnp/Precision.hpp"
#include "mnp/Vector.hpp"
#include <cmath>
#include <stdexcept>
#include <vector>

namespace mnp {

// carnet: debutDescente
mnp::Vector
gradientPasfixe(const mnp::Vector &x0,
                const std::function<Vector(const Vector &)> &gradient,
                const double &a, int nbMaxIterations,
                const std::function<void(int, const Vector &, double)> &obs) {
  if (!(a > 0)) // rejette aussi NaN
    throw std::invalid_argument("le pas est trop petit");
  if (nbMaxIterations <= 0)
    throw std::invalid_argument(
        "le nombre maximal d'itérations doit être strictement positif");
  // x ← x − η·∇f(x)
  Vector res(x0);
  // nbMaxIterations pas au plus, donc nbMaxIterations + 1 points examinés :
  // le point atteint par le dernier pas est testé avant de conclure
  for (int i = 0;; i++) {
    Vector g(gradient(res));
    if (g.size() != res.size())
      throw std::invalid_argument("le gradient n'a pas la taille de x");
    double norme = g.norme();
    if (obs)
      obs(i, res, norme);
    if (!std::isfinite(norme))
      throw Divergence(
          "la descente a divergé : norme du gradient infinie ou NaN");
    if (norme < PRECISION)
      return res;
    if (i == nbMaxIterations)
      break;
    for (size_t j = 0; j < res.size(); j++)
      res[j] -= a * g[j];
  }

  throw NonConvergence("la descente n'a pas convergé");
}
// carnet: finDescente

mnp::Vector
methodeNewton(const mnp::Vector &x0,
              const std::function<Vector(const Vector &)> &gradient,
              const std::function<Matrix(const Vector &)> &hessienne,
              const double &a, int nbMaxIterations,
              const std::function<void(int, const Vector &, double)> &obs) {
  if (!(a > 0)) // rejette aussi NaN
    throw std::invalid_argument("le pas a doit être strictement positif");
  if (nbMaxIterations <= 0)
    throw std::invalid_argument(
        "le nombre maximal d'itérations doit être strictement positif");
  mnp::Vector res(x0);
  // nbMaxIterations pas au plus, donc nbMaxIterations + 1 points examinés :
  // le point atteint par le dernier pas est testé avant de conclure
  for (int i = 0;; i++) {
    Vector g(gradient(res));
    if (g.size() != res.size())
      throw std::invalid_argument("le gradient n'a pas la taille de x");
    double norme = g.norme();
    if (obs)
      obs(i, res, norme);
    if (!std::isfinite(norme))
      throw Divergence(
          "la méthode de Newton a divergé : norme du gradient infinie ou NaN");
    if (norme < PRECISION)
      return res;
    if (i == nbMaxIterations)
      break;
    Vector direction =
        mnp::Vector(mnp::LuDecomposition(hessienne(res)).resoudre(g.toVec()));
    for (size_t j = 0; j < res.size(); j++)
      res[j] -= a * direction[j];
  }

  throw NonConvergence("la méthode de Newton n'a pas convergé");
}
} // namespace mnp
