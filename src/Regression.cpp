#include "mnp/Regression.hpp"
#include <cmath>
#include <stdexcept>
#include <vector>

namespace mnp {

Matrix matriceVandermonde(const Matrix &mat, const int d) {
  if (d < 0)
    throw std::invalid_argument("le degré doit être positif ou nul");
  int n = mat.nbLignes();
  Matrix m(n, d + 1); //
  for (int i = 0; i < n; i++) {
    for (int j = d; j >= 0; j--) {
      m(i, j) = std::pow(mat(i, 0), d - j);
    }
  }
  return m;
}

// Evaluer le polynome avec la méthode Horner

std::vector<double> Horner(const std::vector<double> &x,
                           const std::vector<double> &theta) {
  if (theta.empty())
    throw std::invalid_argument("la taille de theta ne peut pas être 0");
  std::vector<double> p;
  p.reserve(x.size());
  for (const auto &val : x) {
    double p_x = 0;
    for (const auto &theta_i : theta)
      p_x = p_x * val + theta_i;
    p.emplace_back(p_x);
  }
  return p;
}

double mse(std::vector<double> &y, std::vector<double> &y_p){
  if(y.size() != y_p.size()) throw std::invalid_argument("Les deux vecteurs doivent être de même taille");
  double res = 0; 

  return res;
}

} // namespace mnp
