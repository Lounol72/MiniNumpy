#include "mnp/Utils.hpp"
#include <cmath>
#include <stdexcept>

double mnp::moyenne(const std::vector<double> &v) {
  if (v.empty())
    throw std::invalid_argument("Vecteur vide");
  double somme = 0;
  for (double x : v)
    somme += x;
  return somme / static_cast<double>(v.size());
}

double mnp::ecartType(const std::vector<double> &v) {
  if (v.empty())
    throw std::invalid_argument("Vecteur vide");
  const double m = moyenne(v);
  double somme = 0;
  for (double x : v)
    somme += (x - m) * (x - m);
  return std::sqrt(somme / static_cast<double>(v.size()));
}
