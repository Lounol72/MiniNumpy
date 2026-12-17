#pragma once
#include "mnp/Matrix.hpp"
#include <string>
#include <vector>

namespace mnp {

/**
 * @brief Lecture et écriture de fichiers CSV (séparateur ',')
 *
 * Format des fichiers numériques : une ligne d'en-tête, puis une ligne par
 * ligne de matrice, et une première colonne d'index (comme « rownames » dans
 * les jeux de données de R). csvToMatrix ignore l'en-tête et l'index,
 * matrixToCsv les écrit : csvToMatrix(matrixToCsv(M)) redonne M.
 */
class Csv {
public:
  /**
   * @brief Lit le fichier ligne par ligne, sans les fins de ligne (\n, \r\n)
   * @param retirerEntete si vrai, la première ligne n'est pas renvoyée
   * @throw mnp::FichierIntrouvable si le fichier ne s'ouvre pas
   */
  static std::vector<std::string> lireCsv(const std::string &path,
                                          bool retirerEntete = true);

  /**
   * @brief Lit un CSV numérique : en-tête et colonne d'index ignorés
   *
   * Les lignes vides sont ignorées. Les numéros de ligne des messages
   * d'erreur sont ceux du fichier, en-tête compris (ligne 1).
   * @throw mnp::FichierIntrouvable si le fichier ne s'ouvre pas
   * @throw std::invalid_argument si aucune donnée, case vide, valeur qui
   *        n'est pas un nombre ou hors des limites d'un double, ou lignes
   *        de longueurs différentes
   */
  static mnp::Matrix csvToMatrix(const std::string &path);

  /**
   * @brief Écrit chaque chaîne sur une ligne, telle quelle
   *
   * Symétrique de lireCsv(path, false) : ecrireCsv(q, lireCsv(p, false))
   * recopie p à l'identique (fins de ligne mises à part).
   * @throw std::ios_base::failure si le fichier ne s'ouvre pas ou si
   *        l'écriture échoue
   */
  static void ecrireCsv(const std::string &path,
                        const std::vector<std::string> &texte);

  /**
   * @brief Écrit m au format lu par csvToMatrix
   *
   * En-tête « index,c0,c1,… », puis une ligne par ligne de m, précédée de son
   * numéro. Les réels sont écrits avec le moins de chiffres possible qui
   * redonne exactement le même double à la relecture.
   * @throw std::ios_base::failure comme ecrireCsv
   */
  static void matrixToCsv(const std::string &path, const mnp::Matrix &m);
};

} // namespace mnp
