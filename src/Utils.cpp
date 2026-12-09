#include "mnp/Utils.hpp"

double mnp::moyenne(const std::vector<double> &v) {
  double somme = 0;
  for (double x : v)
    somme += x;
  return somme / static_cast<double>(v.size());
}

double mnp::ecartType(const std::vector<double> &v) {
  const double m = moyenne(v);
  double somme = 0;
  for (double x : v)
    somme += (x - m) * (x - m);
  return std::sqrt(somme / static_cast<double>(v.size()));
}
