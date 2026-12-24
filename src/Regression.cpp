#include "mnp/Regression.hpp"
#include "mnp/Linalg.hpp"
#include "mnp/Matrix.hpp"
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace mnp {
using mnp::moindresCarres;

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

double mse(const std::vector<double> &y, const std::vector<double> &y_p) {
  if (y.size() != y_p.size())
    throw std::invalid_argument(
        "Les deux vecteurs doivent être de même taille");
  if (y.empty())
    throw std::invalid_argument("Les vecteurs ne peuvent pas être vides");
  double res = 0;

  for (size_t i = 0; i < y.size(); i++) {
    double equart = y[i] - y_p[i];
    res += equart * equart;
  }
  res /= static_cast<double>(y.size());
  return res;
}
// Je dois écrire le surentrainement, pour le comprendre donc je prends en
// paramètre une matrice, je prends ses 1/k points en test et le reste c'est
// pour l'entrainement

std::pair<Matrix, Matrix> separer(const Matrix &donnees, int k, int decalage) {
  if (k <= 1)
    throw std::invalid_argument("k doit être supérieur à 1");
  if (donnees.nbLignes() == 1)
    throw std::invalid_argument(
        "donnees doivent avoir plus de 1 point disponible");
  int n = donnees.nbLignes();
  if (decalage >= k || decalage < 0 || decalage >= n)
    throw std::invalid_argument(
        "decalage doit être entre [0;k) et inférieur à n");

  int nbCol = donnees.nbColonne();
  int j = 0, l = 0;
  int nbTest = (n + k - decalage - 1) / k;
  Matrix appr(n - nbTest, nbCol);
  Matrix test(nbTest, nbCol);
  for (int i = 0; i < n; i++) {
    if (i % k == decalage) {
      for (int m = 0; m < nbCol; m++) {
        test(j, m) = donnees(i, m);
      }
      j++;
    } else {
      for (int m = 0; m < nbCol; m++) {
        appr(l, m) = donnees(i, m);
      }
      l++;
    }
  }

  return std::pair<Matrix, Matrix>(appr, test);
}

std::vector<double> mseValidationCroisee(const Matrix &donnees, int degre,
                                         int k) {
  if (degre >= donnees.nbLignes())
    throw std::invalid_argument(
        "le degre doit être inférieur au nombre de points");
  if (k <= 1)
    throw std::invalid_argument("k doit être supérieur à 1");
  if (donnees.nbLignes() == 1)
    throw std::invalid_argument(
        "les donnees doivent avoir plus de 1 point disponible");
  if (donnees.nbColonne() != 2)
    throw std::invalid_argument(
        "les donnees doivent avoir exactement 2 colonnes disponibles");
  std::vector<double> erreurs;
  for (int decalage = 0; decalage < k; decalage++) {

    auto [ajust, test] = mnp::separer(donnees, k, decalage);

    std::vector<double> y_ajust = ajust.getColonne(1);
    std::vector<double> x_ajust = ajust.getColonne(0);
    std::vector<double> y_test = test.getColonne(1);
    std::vector<double> x_test = test.getColonne(0);

    std::vector<double> coeff_polynome_ajust =
        moindresCarres(mnp::matriceVandermonde(ajust, degre), y_ajust);
    std::vector<double> y_pred_test = mnp::Horner(x_test, coeff_polynome_ajust);
    erreurs.push_back(mnp::mse(y_test, y_pred_test));
  }
  return erreurs;
}

// carnet: debutRegressionDescente
Vector ajusterParDescente(
    const Matrix &points, int degre, double pas, int nbMaxIterations,
    const std::function<void(int, const Vector &, double)> &obs) {
  if (points.nbColonne() != 2)
    throw std::invalid_argument("les points doivent avoir exactement 2 colonnes");
  // A et y viennent des données : ils ne changent jamais pendant la descente.
  const Matrix A = matriceVandermonde(points, degre);
  const Matrix At = A.transpose();
  const Vector y(points.getColonne(1));
  const double N = points.nbLignes();

  // Gradient de la MSE : ∇E(θ) = (2/N)·Aᵀ(Aθ − y).
  // La descente ne donne que θ ; la lambda capture (&) le reste.
  auto gradient = [&](const Vector &theta) {
    // Matrix * vecteur donne une matrice à une colonne : on prend la colonne 0.
    const Vector predictions((A * theta.toVec()).getColonne(0));
    const Vector erreurs = predictions - y;
    return (2.0 / N) * Vector((At * erreurs.toVec()).getColonne(0));
  };

  // Départ : tous les coefficients à 0, soit la courbe y = 0.
  return gradientPasfixe(Vector::zeros(degre + 1), gradient, pas,
                         nbMaxIterations, obs);
}
// carnet: finRegressionDescente

} // namespace mnp
