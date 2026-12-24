#include "mnp/Csv.hpp"
#include "mnp/Erreurs.hpp"
#include "mnp/Matrix.hpp"
#include <charconv>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace mnp {

std::vector<std::string> Csv::lireCsv(const std::string &path,
                                      bool retirerEntete) {
  std::ifstream file(path);
  if (file.fail()) {
    throw FichierIntrouvable("Error: file opening impossible :" + path);
  }
  std::string line;
  std::vector<std::string> res;
  if (retirerEntete)
    std::getline(file, line);
  while (std::getline(file, line)) {
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    res.push_back(line);
  }
  return res;
}

void Csv::ecrireCsv(const std::string &path,
                    const std::vector<std::string> &texte) {
  std::ofstream file(path);
  if (!file.is_open()) {
    throw std::ios_base::failure("Error: file opening impossible :" + path);
  }
  for (const auto &ligne : texte) {
    file << ligne << '\n';
  }
  file.flush();
  if (file.fail()) {
    throw std::ios_base::failure("Error: writing failed :" + path);
  }
}

namespace {
// Le plus court texte qui redonne exactement x à la relecture (std::from_chars).
std::string versTexte(double x) {
  char tampon[32];
  const auto [fin, erreur] = std::to_chars(tampon, tampon + sizeof tampon, x);
  (void)erreur; // 32 caractères suffisent toujours pour un double
  return std::string(tampon, fin);
}

// Convertit une case en double. Toute erreur devient une
// std::invalid_argument qui donne le numéro de ligne du fichier.
// std::from_chars ne lance rien et ignore la locale ; on lui garde ce que
// std::stod acceptait : espaces en tête et un « + » (« +-3 » reste refusé).
double versNombre(const std::string &morceau, std::size_t ligne) {
  const std::string debut = "CSV : ligne " + std::to_string(ligne) + " : ";
  const char *p = morceau.data();
  const char *fin = p + morceau.size();
  while (p != fin && (*p == ' ' || *p == '\t'))
    ++p;
  if (p != fin && *p == '+' && (p + 1 == fin || p[1] != '-'))
    ++p;

  double x = 0.0;
  const auto [lu, erreur] = std::from_chars(p, fin, x);
  if (erreur == std::errc::result_out_of_range) {
    throw std::invalid_argument(debut + "valeur hors limites « " + morceau +
                                " »");
  }
  if (erreur != std::errc{} || lu != fin) {
    throw std::invalid_argument(debut + "valeur invalide « " + morceau +
                                " »");
  }
  return x;
}
} // namespace

void Csv::matrixToCsv(const std::string &path, const mnp::Matrix &m) {
  std::vector<std::string> texte;
  texte.reserve(m.nbLignes() + 1);

  std::string entete = "index";
  for (int j = 0; j < m.nbColonne(); j++)
    entete += ",c" + std::to_string(j);
  texte.push_back(entete);

  for (int i = 0; i < m.nbLignes(); i++) {
    std::string ligne = std::to_string(i);
    for (int j = 0; j < m.nbColonne(); j++)
      ligne += "," + versTexte(m(i, j));
    texte.push_back(ligne);
  }
  ecrireCsv(path, texte);
}

mnp::Matrix Csv::csvToMatrix(const std::string &path) {
  std::vector<std::string> file = lireCsv(path);
  std::string morceau;
  std::vector<std::vector<double>> nombres;

  for (size_t i = 0; i < file.size(); i++) {
    if (file[i].empty())
      continue;
    std::istringstream flux(file[i]);
    std::getline(flux, morceau, ',');

    // On découpe la chaîne à chaque virgule
    std::vector<double> temp;
    while (std::getline(flux, morceau, ',')) {
      if (morceau.empty()) {
        throw std::invalid_argument("CSV : ligne " + std::to_string(i + 2) +
                                    " : case vide");
      }
      temp.push_back(versNombre(morceau, i + 2));
    }
    if (!nombres.empty() && temp.size() != nombres[0].size()) {
      throw std::invalid_argument("CSV : ligne " + std::to_string(i + 2) +
                                  " : " + std::to_string(temp.size()) +
                                  " au lieu de " +
                                  std::to_string(nombres[0].size()));
    }
    nombres.push_back(temp);
  }
  if (nombres.empty()) {
    throw std::invalid_argument("CSV : aucune donnée après l'en-tête : " + path);
  }
  return mnp::Matrix(nombres);
}

} // namespace mnp
