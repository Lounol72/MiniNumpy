#include "mnp/Csv.hpp"
#include "mnp/Linalg.hpp"
#include "mnp/Matrix.hpp"
#include <algorithm>
#include <iostream>
#include <vector>

int main(void) {
  std::string file = "data/cars.csv";
  mnp::Matrix m_dataset = mnp::Csv::csvToMatrix(file);

  std::cout << "Matrice dataset" << "\n" << m_dataset << "\n";

  std::vector<double> v_func = mnp::regressionLineaire(m_dataset);

  std::cout << "Vecteur obtenu par regressionLineaire : ";
  for (const auto &val : v_func)
    std::cout << val << " ";
  std::cout << "\n";
  std::vector<double> x = m_dataset.getColonne(0);
  std::vector<double> y = m_dataset.getColonne(1);
  double max_x = *std::max_element(x.begin(), x.end());
  double min_x = *std::min_element(x.begin(), x.end());
  mnp::Matrix m_regression(max_x +10, 2);
  for (int i = 0; i < m_regression.nbLignes(); i++) {
    m_regression(i, 0) = i;
    m_regression(i, 1) = v_func[0] * i + v_func[1];
  }

  std::cout << "Matrice de points" << "\n" << m_regression << "\n";
  mnp::Csv::matrixToCsv("data/regressionLineaire.csv", m_regression);
  return 0;
}
