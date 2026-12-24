// Tests : mnp::Csv (lecture d'un fichier CSV en Matrix)
//
// Convention actuelle du lecteur : la 1re ligne (en-tête) et la 1re colonne
// (index, comme « rownames » dans les jeux de R) sont ignorées.
// Les fichiers sont écrits par les tests eux-mêmes dans le dossier temporaire
// du système : les tests ne dépendent pas du dossier d'où on les lance.
#include "mnp/Csv.hpp"
#include "mnp/Erreurs.hpp"
#include "outils.hpp"

#include <filesystem>
#include <fstream>
#include <ios>
#include <iterator>

namespace {

// Écrit `contenu` dans un fichier temporaire et renvoie son chemin.
std::string fichier_temporaire(const std::string &nom,
                               const std::string &contenu) {
  const auto chemin =
      std::filesystem::temp_directory_path() / ("mnp_test_" + nom + ".csv");
  std::ofstream sortie(chemin, std::ios::binary); // binaire : garde les \r
  sortie << contenu;
  return chemin.string();
}

} // namespace

TEST_SUITE("Csv") {

TEST_CASE("Csv : lecture") {
  SUBCASE("format du jeu cars : en-tête et colonne d'index ignorés") {
    const auto chemin = fichier_temporaire("cars", "rownames,speed,dist\n"
                                                   "1,4,2\n"
                                                   "2,4,10\n"
                                                   "3,7,4\n");
    const mnp::Matrix m = mnp::Csv::csvToMatrix(chemin);
    verifier_matrice(m, fabriquer({{4, 2}, {4, 10}, {7, 4}}));
  }

  SUBCASE("décimaux, négatifs et notation scientifique") {
    const auto chemin = fichier_temporaire("decimaux", "i,x,y\n"
                                                       "1,-2.5,0.125\n"
                                                       "2,1e3,-4E-2\n");
    verifier_matrice(mnp::Csv::csvToMatrix(chemin),
                     fabriquer({{-2.5, 0.125}, {1000, -0.04}}));
  }

  // Ce que std::stod acceptait, gardé avec std::from_chars.
  SUBCASE("signe « + » et espaces en tête") {
    const auto chemin = fichier_temporaire("plus", "i,x,y\n1,+3.5, 2\n");
    verifier_matrice(mnp::Csv::csvToMatrix(chemin), fabriquer({{3.5, 2}}));
  }

  SUBCASE("sous-normal (2e-308) : accepté, relu exactement") {
    const auto chemin = fichier_temporaire("sous_normal", "i,x\n1,2e-308\n");
    CHECK(mnp::Csv::csvToMatrix(chemin)(0, 0) == 2e-308);
  }

  SUBCASE("une seule ligne de données") {
    const auto chemin = fichier_temporaire("une_ligne", "i,a,b,c\n0,1,2,3\n");
    verifier_matrice(mnp::Csv::csvToMatrix(chemin), fabriquer({{1, 2, 3}}));
  }

  SUBCASE("pas de saut de ligne après la dernière ligne") {
    const auto chemin = fichier_temporaire("sans_fin", "i,x\n1,5\n2,6");
    verifier_matrice(mnp::Csv::csvToMatrix(chemin), fabriquer({{5}, {6}}));
  }

  SUBCASE("fins de ligne Windows (\\r\\n)") {
    const auto chemin =
        fichier_temporaire("crlf", "i,x,y\r\n1,1,2\r\n2,3,4\r\n");
    verifier_matrice(mnp::Csv::csvToMatrix(chemin),
                     fabriquer({{1, 2}, {3, 4}}));
  }

  SUBCASE("ligne vide à la fin du fichier : ignorée") {
    const auto chemin = fichier_temporaire("ligne_vide", "i,x,y\n"
                                                         "1,1,2\n"
                                                         "2,3,4\n"
                                                         "\n");
    verifier_matrice(mnp::Csv::csvToMatrix(chemin),
                     fabriquer({{1, 2}, {3, 4}}));
  }

  SUBCASE("lireCsv : une chaîne par ligne, sans l'en-tête") {
    const auto chemin = fichier_temporaire("lignes", "i,x\n1,5\n2,6\n");
    const auto lignes = mnp::Csv::lireCsv(chemin);
    REQUIRE(lignes.size() == 2);
    CHECK(lignes[0] == "1,5");
    CHECK(lignes[1] == "2,6");
  }
}

TEST_CASE("Csv : erreurs") {
  SUBCASE("fichier absent : le message contient le chemin") {
    const std::string chemin = "/chemin/qui/n/existe/pas.csv";
    CHECK_THROWS_AS(mnp::Csv::lireCsv(chemin), mnp::FichierIntrouvable);
    CHECK_THROWS_AS(mnp::Csv::csvToMatrix(chemin), mnp::FichierIntrouvable);
    // FichierIntrouvable reste une ios_base::failure : les anciens catch marchent
    CHECK_THROWS_AS(mnp::Csv::lireCsv(chemin), std::ios_base::failure);
    CHECK_THROWS_WITH(mnp::Csv::csvToMatrix(chemin),
                      doctest::Contains("/chemin/qui/n/existe/pas.csv"));
  }

  SUBCASE("en-tête seul, aucune donnée") {
    const auto chemin = fichier_temporaire("entete_seul", "i,x,y\n");
    CHECK_THROWS_AS(mnp::Csv::csvToMatrix(chemin), std::invalid_argument);
  }

  SUBCASE("fichier complètement vide") {
    const auto chemin = fichier_temporaire("vide", "");
    CHECK_THROWS_AS(mnp::Csv::csvToMatrix(chemin), std::invalid_argument);
  }

  SUBCASE("valeur qui n'est pas un nombre") {
    const auto chemin = fichier_temporaire("texte", "i,x\n1,abc\n");
    CHECK_THROWS_AS(mnp::Csv::csvToMatrix(chemin), std::invalid_argument);
    CHECK_THROWS_WITH(mnp::Csv::csvToMatrix(chemin),
                      doctest::Contains("ligne 2"));
  }

  SUBCASE("nombre trop grand pour un double : numéro de ligne") {
    const auto chemin = fichier_temporaire("trop_grand", "i,x\n1,1e999\n");
    CHECK_THROWS_AS(mnp::Csv::csvToMatrix(chemin), std::invalid_argument);
    CHECK_THROWS_WITH(mnp::Csv::csvToMatrix(chemin),
                      doctest::Contains("ligne 2"));
  }

  SUBCASE("nombre trop petit, arrondi à 0 : refusé") {
    const auto chemin = fichier_temporaire("trop_petit", "i,x\n1,1e-400\n");
    CHECK_THROWS_WITH(mnp::Csv::csvToMatrix(chemin),
                      doctest::Contains("hors limites"));
  }

  SUBCASE("« +-3 » : refusé") {
    const auto chemin = fichier_temporaire("plus_moins", "i,x\n1,+-3\n");
    CHECK_THROWS_WITH(mnp::Csv::csvToMatrix(chemin),
                      doctest::Contains("ligne 2"));
  }

  SUBCASE("valeur qui commence par un nombre : « 12abc » n'est pas 12") {
    const auto chemin = fichier_temporaire("12abc", "i,x\n1,12abc\n");
    CHECK_THROWS_AS(mnp::Csv::csvToMatrix(chemin), std::invalid_argument);
    CHECK_THROWS_WITH(mnp::Csv::csvToMatrix(chemin),
                      doctest::Contains("ligne 2"));
  }

  // Numéro de ligne : celui du fichier, en-tête compris (ligne 1).
  SUBCASE("ligne trop courte : le message donne le numéro de ligne") {
    const auto chemin = fichier_temporaire("courte", "i,x,y\n"
                                                     "1,1,2\n"
                                                     "2,3\n" // ligne 3
                                                     "3,5,6\n");
    CHECK_THROWS_AS(mnp::Csv::csvToMatrix(chemin), std::invalid_argument);
    CHECK_THROWS_WITH(mnp::Csv::csvToMatrix(chemin),
                      doctest::Contains("ligne 3"));
  }

  SUBCASE("case vide : erreur, pas une ligne plus courte") {
    const auto chemin = fichier_temporaire("case_vide", "i,x,y,z\n"
                                                        "1,1,2,3\n"
                                                        "2,4,,6\n"); // ligne 3
    CHECK_THROWS_AS(mnp::Csv::csvToMatrix(chemin), std::invalid_argument);
    CHECK_THROWS_WITH(mnp::Csv::csvToMatrix(chemin),
                      doctest::Contains("ligne 3"));
  }
}

TEST_CASE("Csv : ecriture et allers-retours") {
  SUBCASE("ecrireCsv(lireCsv(p, false)) recopie le fichier") {
    const std::string contenu = "rownames,speed,dist\n1,4,2\n2,4,10\n";
    const auto source = fichier_temporaire("source", contenu);
    const auto copie = fichier_temporaire("copie", "");
    mnp::Csv::ecrireCsv(copie, mnp::Csv::lireCsv(source, false));

    std::ifstream relu(copie, std::ios::binary);
    const std::string texte((std::istreambuf_iterator<char>(relu)),
                            std::istreambuf_iterator<char>());
    CHECK(texte == contenu);
    // et la matrice relue est la même
    verifier_matrice(mnp::Csv::csvToMatrix(copie),
                     mnp::Csv::csvToMatrix(source));
  }

  SUBCASE("deux allers-retours de suite ne perdent ni ligne ni colonne") {
    const auto a = fichier_temporaire("ar_a", "i,x,y\n1,1,2\n2,3,4\n");
    const auto b = fichier_temporaire("ar_b", "");
    const auto c = fichier_temporaire("ar_c", "");
    mnp::Csv::ecrireCsv(b, mnp::Csv::lireCsv(a, false));
    mnp::Csv::ecrireCsv(c, mnp::Csv::lireCsv(b, false));
    verifier_matrice(mnp::Csv::csvToMatrix(c), fabriquer({{1, 2}, {3, 4}}));
  }

  SUBCASE("csvToMatrix(matrixToCsv(M)) redonne M") {
    const mnp::Matrix M = fabriquer({{1, -2.5, 0}, {1e-3, 4e10, 7}});
    const auto chemin = fichier_temporaire("matrice", "");
    mnp::Csv::matrixToCsv(chemin, M);
    CHECK(mnp::Csv::csvToMatrix(chemin) == M);
  }

  SUBCASE("aucun chiffre perdu : relu au bit près") {
    // 0.1 et 1/3 ne s'écrivent pas exactement en binaire : avec les 6
    // chiffres par défaut de <<, la relecture donnerait un autre double.
    const mnp::Matrix M = fabriquer({{0.1, 1.0 / 3.0}, {3.141592653589793, 2e-308}});
    const auto chemin = fichier_temporaire("precision", "");
    mnp::Csv::matrixToCsv(chemin, M);
    const mnp::Matrix relu = mnp::Csv::csvToMatrix(chemin);
    for (int i = 0; i < M.nbLignes(); i++)
      for (int j = 0; j < M.nbColonne(); j++) {
        CAPTURE(i);
        CAPTURE(j);
        CHECK(relu(i, j) == M(i, j)); // égalité exacte, voulue ici
      }
  }

  SUBCASE("matrixToCsv écrit un en-tête et une colonne d'index") {
    const auto chemin = fichier_temporaire("format", "");
    mnp::Csv::matrixToCsv(chemin, fabriquer({{4, 2}, {7, 4}}));
    const auto lignes = mnp::Csv::lireCsv(chemin, false);
    REQUIRE(lignes.size() == 3);
    CHECK(lignes[0] == "index,c0,c1");
    CHECK(lignes[1] == "0,4,2");
    CHECK(lignes[2] == "1,7,4");
  }

  SUBCASE("dossier inexistant : exception avec le chemin") {
    CHECK_THROWS_AS(
        mnp::Csv::matrixToCsv("/dossier/inexistant/m.csv", fabriquer({{1}})),
        std::ios_base::failure);
  }
}

} // TEST_SUITE("Csv")
