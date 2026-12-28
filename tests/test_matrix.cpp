// Tests : mnp::Matrix
#include "outils.hpp"

#include <type_traits>

TEST_SUITE("Matrix") {

TEST_CASE("Vérifications des matrices") {
  mnp::Matrix a(3, 3);
  mnp::Matrix b(1, 3);
  mnp::Matrix c(3, 3);
  SUBCASE("Remplissage des matrices") {
    a(0, 0) = 1;
    c(0, 0) = 1;
    CHECK_MESSAGE(a == c, "Le remplissage de matrices ne fonctionnes pas");
    CHECK((a == b) == false);
  }
}

// ============================================================================
// Tests des matrices
// ============================================================================


TEST_CASE("Matrice : constructeur (lignes, colonnes)") {
  mnp::Matrix m(2, 3);
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 3; j++)
      CHECK_MESSAGE(m(i, j) == 0.0, "Une nouvelle matrice doit être nulle");
}

TEST_CASE("Matrice : dimensions") {
  mnp::Matrix m(2, 3);
  const int lignes = 2;
  const int colonnes = 3;
  CHECK_MESSAGE(m.nbLignes() == lignes, "nbLignes() doit renvoyer 2");
  CHECK_MESSAGE(m.nbColonne() == colonnes, "nbColonne() doit renvoyer 3");
}

TEST_CASE("Matrice : constructeur vector<vector<double>> (carrée)") {
  std::vector<std::vector<double>> v = {{1, 2}, {3, 4}};
  mnp::Matrix m(v);
  CHECK(m(0, 0) == 1);
  CHECK(m(0, 1) == 2);
  CHECK(m(1, 0) == 3);
  CHECK(m(1, 1) == 4);
}

TEST_CASE("Matrice : constructeur vector<vector<double>> (2x3)") {
  std::vector<std::vector<double>> v = {{1, 2, 3}, {4, 5, 6}};
  mnp::Matrix m(v);
  CHECK_MESSAGE(
      m == fabriquer({{1, 2, 3}, {4, 5, 6}}),
      "Le constructeur doit recopier toutes les valeurs à leur place");
}

TEST_CASE("Matrice : constructeur vector<vector<double>> (3x2)") {
  mnp::Matrix m({{1, 2}, {3, 4}, {5, 6}});
  CHECK(m.nbLignes() == 3);
  CHECK(m.nbColonne() == 2);
  CHECK(m == fabriquer({{1, 2}, {3, 4}, {5, 6}}));
}

TEST_CASE("Matrice : accès (i, j) et bornes") {
  mnp::Matrix m(2, 3);
  m(1, 2) = 7.5;
  CHECK(m(1, 2) == 7.5);
  CHECK_MESSAGE(m(0, 0) == 0.0,
                "Écrire en (1,2) ne doit rien changer ailleurs");

  CHECK_THROWS_AS(m.at(-1, 0), std::invalid_argument);
  CHECK_THROWS_AS(m.at(0, -1), std::invalid_argument);
  CHECK_THROWS_AS(m.at(2, 0), std::invalid_argument);
  CHECK_THROWS_AS(m.at(0, 3), std::invalid_argument);

  const mnp::Matrix &cm = m;
  CHECK(cm(1, 2) == 7.5);
  CHECK_THROWS_AS(cm.at(2, 3), std::invalid_argument);
}

TEST_CASE("Matrice : égalité") {
  mnp::Matrix a = fabriquer({{1, 2}, {3, 4}});
  mnp::Matrix b = fabriquer({{1, 2}, {3, 4}});
  mnp::Matrix c = fabriquer({{1, 2}, {3, 5}});
  CHECK(a == b);
  CHECK_FALSE(a == c);
  b(0, 0) += 1e-12;
  CHECK_MESSAGE(a == b, "L'égalité doit tolérer un écart < PRECISION");
  CHECK((a == mnp::Matrix(2, 3)) == false);
}

TEST_CASE("Matrice : identité, isSquare, isIdentity") {
  mnp::Matrix i3 = mnp::Matrix::identity(3);
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      CHECK(i3(i, j) == (i == j ? 1.0 : 0.0));

  CHECK(i3.isSquare());
  CHECK_FALSE(mnp::Matrix(2, 3).isSquare());

  CHECK(i3.isIdentity());
  CHECK_FALSE(mnp::Matrix(3, 3).isIdentity());
  CHECK_FALSE(mnp::Matrix(2, 3).isIdentity());
  mnp::Matrix presque = mnp::Matrix::identity(3);
  presque(0, 2) = 0.5;
  CHECK_FALSE(presque.isIdentity());
}

TEST_CASE("Matrice : isZero") {
  CHECK_MESSAGE(mnp::Matrix(2, 3).isZero(),
                "Une matrice remplie de 0 doit être nulle");
  mnp::Matrix m(2, 2);
  m(1, 1) = 1.0;
  CHECK_FALSE(m.isZero());
  m(1, 1) = 0.5;
  CHECK_FALSE_MESSAGE(m.isZero(),
                      "0.5 n'est pas nul (attention aux conversions)");
}

TEST_CASE("Matrice : transposée") {
  mnp::Matrix a = fabriquer({{1, 2, 3}, {4, 5, 6}});
  mnp::Matrix at = a.transpose();
  CHECK(at == fabriquer({{1, 4}, {2, 5}, {3, 6}}));
  CHECK_MESSAGE(at.transpose() == a, "(A^T)^T doit valoir A");
  mnp::Matrix i3 = mnp::Matrix::identity(3);
  CHECK(i3.transpose() == i3);
}

TEST_CASE("Matrice : addition et soustraction") {
  mnp::Matrix a = fabriquer({{1, 2, 3}, {4, 5, 6}});
  mnp::Matrix b = fabriquer({{6, 5, 4}, {3, 2, 1}});

  CHECK(a + b == fabriquer({{7, 7, 7}, {7, 7, 7}}));
  CHECK_MESSAGE(a + b == b + a, "L'addition doit être commutative");
  CHECK(a - b == fabriquer({{-5, -3, -1}, {1, 3, 5}}));
  CHECK(a - a == mnp::Matrix(2, 3));
  CHECK_MESSAGE(a == fabriquer({{1, 2, 3}, {4, 5, 6}}),
                "a + b et a - b ne doivent pas modifier a");

  mnp::Matrix c = a;
  c += b;
  CHECK(c == a + b);
  c -= b;
  CHECK(c == a);

  mnp::Matrix autre(3, 2);
  CHECK_THROWS_AS(a + autre, std::invalid_argument);
  CHECK_THROWS_AS(a - autre, std::invalid_argument);
  CHECK_THROWS_AS(c += autre, std::invalid_argument);
  CHECK_THROWS_AS(c -= autre, std::invalid_argument);
}

TEST_CASE("Matrice : opérateurs unaires") {
  mnp::Matrix a = fabriquer({{1, -2}, {3, 0}});
  mnp::Matrix plus = +a;
  CHECK(plus == fabriquer({{1, -2}, {3, 0}}));
  mnp::Matrix moins = -a;
  CHECK(moins == fabriquer({{-1, 2}, {-3, 0}}));
  CHECK_MESSAGE(a == fabriquer({{1, -2}, {3, 0}}),
                "-a ne doit pas modifier a (comme pour un double)");
}

TEST_CASE("Matrice : produit matriciel (carré)") {
  mnp::Matrix a = fabriquer({{1, 2}, {3, 4}});
  mnp::Matrix b = fabriquer({{5, 6}, {7, 8}});
  CHECK_MESSAGE(a * b == fabriquer({{19, 22}, {43, 50}}),
                "A*B : ligne i de A · colonne j de B");
  CHECK_MESSAGE(b * a == fabriquer({{23, 34}, {31, 46}}),
                "B*A : le produit n'est pas commutatif");
  mnp::Matrix i2 = mnp::Matrix::identity(2);
  CHECK(a * i2 == a);
  CHECK(i2 * a == a);
}

TEST_CASE("Matrice : produit matriciel (rectangulaire)") {
  mnp::Matrix a = fabriquer({{1, 2, 3}, {4, 5, 6}});      // 2x3
  mnp::Matrix b = fabriquer({{7, 8}, {9, 10}, {11, 12}}); // 3x2
  CHECK_MESSAGE(a * b == fabriquer({{58, 64}, {139, 154}}),
                "(2x3)*(3x2) doit donner une 2x2");
  CHECK_MESSAGE(b * a == fabriquer({{39, 54, 69}, {49, 68, 87}, {59, 82, 105}}),
                "(3x2)*(2x3) doit donner une 3x3");

  CHECK_MESSAGE(a * mnp::Matrix::identity(3) == a, "A * I3 doit valoir A");
  CHECK_MESSAGE(mnp::Matrix::identity(2) * a == a, "I2 * A doit valoir A");

  mnp::Matrix ligne = fabriquer({{1, 2, 3}});       // 1x3
  mnp::Matrix colonne = fabriquer({{4}, {5}, {6}}); // 3x1
  CHECK_MESSAGE(ligne * colonne == fabriquer({{32}}),
                "(1x3)*(3x1) = produit scalaire");

  CHECK_THROWS_AS(a * a, std::invalid_argument);
}

TEST_CASE("Matrice : produit matrice × vecteur (carré)") {
  mnp::Matrix a = fabriquer({{1, 2}, {3, 4}});
  std::vector<double> x = {5, 6};
  CHECK(a * x == fabriquer({{17}, {39}}));
  CHECK(mnp::Matrix::identity(2) * x == fabriquer({{5}, {6}}));
}

TEST_CASE("Matrice : produit matrice × vecteur (rectangulaire)") {
  mnp::Matrix a = fabriquer({{1, 2, 3}, {4, 5, 6}}); // 2x3
  std::vector<double> x = {1, 0, -1};
  CHECK_MESSAGE(a * x == fabriquer({{-2}, {-2}}),
                "(2x3) * vecteur de taille 3 doit donner une 2x1");

  mnp::Matrix haute = fabriquer({{1, 2}, {3, 4}, {5, 6}}); // 3x2
  std::vector<double> y = {1, -1};
  CHECK_MESSAGE(haute * y == fabriquer({{-1}, {-1}, {-1}}),
                "(3x2) * vecteur de taille 2 doit donner une 3x1");

  std::vector<double> mauvais = {1, 2};
  CHECK_THROWS_AS(a * mauvais, std::invalid_argument);
}

TEST_CASE("Matrice : affichage <<") {
  SUBCASE("colonnes alignées sur le nombre le plus long") {
    // largeur = 7 ("333.000" et "-22.500"), plus l'espace devant chaque nombre
    std::ostringstream os;
    os << fabriquer({{1, -22.5}, {333, 0}});
    CHECK(os.str() == "[[   1.000 -22.500]\n"
                      " [ 333.000   0.000]]");
  }

  SUBCASE("matrice 2x3 de même largeur") {
    std::ostringstream os;
    os << fabriquer({{1, 2, 3}, {4, 5, 6}});
    CHECK(os.str() == "[[ 1.000 2.000 3.000]\n"
                      " [ 4.000 5.000 6.000]]");
  }

  SUBCASE("cas limites : 1x1 et vecteur colonne") {
    std::ostringstream os;
    os << fabriquer({{7}});
    CHECK(os.str() == "[[ 7.000]]");

    std::ostringstream col;
    col << fabriquer({{1}, {-10}});
    CHECK(col.str() == "[[   1.000]\n"
                       " [ -10.000]]");
  }

  SUBCASE("l'état du flux est restauré après l'affichage") {
    std::ostringstream os;
    const auto precision_avant = os.precision();
    const auto flags_avant = os.flags();
    os << fabriquer({{1, 2}, {3, 4}});
    CHECK_MESSAGE(os.precision() == precision_avant,
                  "operator<< doit restaurer la précision du flux");
    CHECK_MESSAGE(os.flags() == flags_avant,
                  "operator<< doit restaurer les flags (fixed...)");

    std::ostringstream pi;
    pi << fabriquer({{1}}) << '|' << 3.14159265358979;
    CHECK_MESSAGE(pi.str() == "[[ 1.000]]|3.14159",
                  "un double écrit après une matrice garde le format par "
                  "défaut");
  }
}

TEST_CASE("Matrice : produit, comparaison avec un calcul de référence") {
  // Référence volontairement naïve, écrite avec operator() : C(i,j) est la
  // somme des A(i,k) * B(k,j). Elle ne partage aucun code avec operator*.
  auto reference = [](const mnp::Matrix &a, const mnp::Matrix &b) {
    mnp::Matrix c(a.nbLignes(), b.nbColonne());
    for (int i = 0; i < a.nbLignes(); i++)
      for (int j = 0; j < b.nbColonne(); j++)
        for (int k = 0; k < a.nbColonne(); k++)
          c(i, j) += a(i, k) * b(k, j);
    return c;
  };

  SUBCASE("non carrées : (2x3) * (3x4)") {
    mnp::Matrix a = fabriquer({{1, -2, 3}, {0.5, 4, -1}});
    mnp::Matrix b = fabriquer({{2, 0, 1, -3}, {1, 1, 0, 2}, {-1, 5, 2, 0.25}});
    CHECK(a * b == fabriquer({{-3, 13, 7, -6.25}, {6, -1, -1.5, 6.25}}));
    CHECK(a * b == reference(a, b));
  }

  SUBCASE("rectangulaires plus grandes : (7x5) * (5x9)") {
    mnp::Matrix a(7, 5);
    mnp::Matrix b(5, 9);
    for (int i = 0; i < 7; i++)
      for (int j = 0; j < 5; j++)
        a(i, j) = (i * 3 + j * 7) % 11 - 5;
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 9; j++)
        b(i, j) = (i * 5 + j * 2) % 13 - 6;
    CHECK(a * b == reference(a, b));
  }

  SUBCASE("dimensions incompatibles") {
    mnp::Matrix a(2, 3);
    CHECK_THROWS_AS(a * a, std::invalid_argument);
  }
}

TEST_CASE("Matrice : constructeur vector<vector<double>>, entrées invalides") {
  SUBCASE("lignes de longueurs différentes") {
    CHECK_THROWS_AS(mnp::Matrix({{1, 2}, {3}}), std::invalid_argument);
    CHECK_THROWS_AS(mnp::Matrix({{1}, {2, 3}}), std::invalid_argument);
    CHECK_THROWS_AS(mnp::Matrix({{1, 2, 3}, {4, 5, 6}, {7, 8}}),
                    std::invalid_argument);
  }
  SUBCASE("matrice vide") {
    CHECK_THROWS_AS(mnp::Matrix(std::vector<std::vector<double>>{}),
                    std::invalid_argument);
    CHECK_THROWS_AS(mnp::Matrix({{}}), std::invalid_argument);
  }
}

TEST_CASE("Matrice : constructeur depuis une liste écrite directement") {
  mnp::Matrix m({{1, 2, 3}, {4, 5, 6}}); // possible grâce au const &
  CHECK(m.nbLignes() == 2);
  CHECK(m.nbColonne() == 3);
  CHECK(m == fabriquer({{1, 2, 3}, {4, 5, 6}}));

  mnp::Matrix colonne({{1}, {2}, {3}}); // 3x1 : l'ancien cas « NB »
  CHECK(colonne.nbLignes() == 3);
  CHECK(colonne.nbColonne() == 1);
  CHECK(colonne(2, 0) == 3);
}

// ============================================================================
// Calculs à la main de la note (étape 2, section 1)
// A = [[1, 2], [3, 4]], B = [[0, 1], [1, 0]], C = [[1, 2, 3], [4, 5, 6]]
// ============================================================================

TEST_CASE("Matrice : calculs à la main de la note") {
  const mnp::Matrix A({{1, 2}, {3, 4}});
  const mnp::Matrix B({{0, 1}, {1, 0}});
  const mnp::Matrix C({{1, 2, 3}, {4, 5, 6}});

  SUBCASE(
      "1. AB et BA : B à droite échange les colonnes, à gauche les lignes") {
    CHECK(A * B == mnp::Matrix({{2, 1}, {4, 3}}));
    CHECK(B * A == mnp::Matrix({{3, 4}, {1, 2}}));
    CHECK_FALSE_MESSAGE(A * B == B * A, "Le produit n'est pas commutatif");
  }

  SUBCASE("2. Transposées et tailles des produits") {
    CHECK(A.transpose() == mnp::Matrix({{1, 3}, {2, 4}}));
    CHECK(C.transpose() == mnp::Matrix({{1, 4}, {2, 5}, {3, 6}}));

    const mnp::Matrix Ct = C.transpose();
    const mnp::Matrix AC = A * C; // (2x2)(2x3) -> 2x3
    CHECK(AC.nbLignes() == 2);
    CHECK(AC.nbColonne() == 3);

    const mnp::Matrix CtA = Ct * A; // (3x2)(2x2) -> 3x2
    CHECK(CtA == mnp::Matrix({{13, 18}, {17, 24}, {21, 30}}));

    const mnp::Matrix CCt = C * Ct; // (2x3)(3x2) -> 2x2
    CHECK(CCt == mnp::Matrix({{14, 32}, {32, 77}}));

    const mnp::Matrix CtC = Ct * C; // (3x2)(2x3) -> 3x3
    CHECK(CtC == mnp::Matrix({{17, 22, 27}, {22, 29, 36}, {27, 36, 45}}));

    // CA : (2x3)(2x2), 3 colonnes != 2 lignes -> n'existe pas
    CHECK_THROWS_AS(C * A, std::invalid_argument);
  }

  SUBCASE("3. AC, puis (AC)^T = C^T A^T") {
    const mnp::Matrix AC = A * C;
    CHECK(AC == mnp::Matrix({{9, 12, 15}, {19, 26, 33}}));
    CHECK(AC.transpose() == mnp::Matrix({{9, 19}, {12, 26}, {15, 33}}));
    CHECK(AC.transpose() == C.transpose() * A.transpose());
  }

  SUBCASE("4. A × (1, 1)") {
    const std::vector<double> un_un = {1, 1};
    CHECK(A * un_un == mnp::Matrix({{3}, {7}}));
  }
}

TEST_CASE("Matrice : (AB)^T = B^T A^T sur des matrices non carrées") {
  SUBCASE("(2x3)(3x4)") {
    const mnp::Matrix a({{1, -2, 3}, {0.5, 4, -1}});
    const mnp::Matrix b({{2, 0, 1, -3}, {1, 1, 0, 2}, {-1, 5, 2, 0.25}});
    const mnp::Matrix abt = (a * b).transpose();
    CHECK(abt.nbLignes() == 4);
    CHECK(abt.nbColonne() == 2);
    CHECK(abt == b.transpose() * a.transpose());
    CHECK_MESSAGE(a.transpose().transpose() == a, "(A^T)^T doit valoir A");
  }

  SUBCASE("(4x5)(5x3), valeurs variées") {
    mnp::Matrix a(4, 5);
    mnp::Matrix b(5, 3);
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 5; j++)
        a(i, j) = (i * 7 + j * 3) % 9 - 4.5;
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 3; j++)
        b(i, j) = (i * 2 + j * 5) % 7 - 3;
    CHECK((a * b).transpose() == b.transpose() * a.transpose());
  }
}

TEST_CASE("Matrice : cas limites 1x1 et 1xn") {
  SUBCASE("1x1") {
    const mnp::Matrix trois({{3}});
    CHECK(trois * mnp::Matrix({{4}}) == mnp::Matrix({{12}}));
    CHECK(trois.transpose() == trois);
    CHECK(mnp::Matrix::identity(1) == mnp::Matrix({{1}}));
    CHECK(mnp::Matrix::identity(1).isIdentity());
    CHECK(trois * mnp::Matrix::identity(1) == trois);
    CHECK(trois * std::vector<double>{2} == mnp::Matrix({{6}}));
  }

  SUBCASE("1xn : ligne, transposée, produits scalaire et extérieur") {
    const mnp::Matrix ligne({{1, 2, 3}});
    const mnp::Matrix autre({{4, 5, 6}});
    CHECK(ligne.transpose() == mnp::Matrix({{1}, {2}, {3}}));
    // (1x3)(3x1) -> 1x1 : produit scalaire
    CHECK(ligne * autre.transpose() == mnp::Matrix({{32}}));
    // (3x1)(1x3) -> 3x3 : produit extérieur
    CHECK(ligne.transpose() * autre ==
          mnp::Matrix({{4, 5, 6}, {8, 10, 12}, {12, 15, 18}}));
    CHECK_THROWS_AS(ligne * autre, std::invalid_argument);
  }
}

TEST_CASE("Matrice : itérateurs, ordre du stockage par lignes") {
  mnp::Matrix m({{1, 2, 3}, {4, 5, 6}});

  // Le parcours suit le stockage à plat : la ligne 0, puis la ligne 1
  std::vector<double> lus(m.begin(), m.end());
  CHECK(lus == std::vector<double>({1, 2, 3, 4, 5, 6}));
  CHECK(std::distance(m.begin(), m.end()) == m.nbLignes() * m.nbColonne());
  CHECK(std::accumulate(m.begin(), m.end(), 0.0) == doctest::Approx(21.0));

  SUBCASE("Modifier les éléments par référence") {
    for (double &x : m)
      x = -x;
    CHECK(m == mnp::Matrix({{-1, -2, -3}, {-4, -5, -6}}));
  }
}

TEST_CASE("Matrice : itérateurs sur une matrice const") {
  const mnp::Matrix id = mnp::Matrix::identity(3);
  CHECK(std::count(id.begin(), id.end(), 1.0) == 3);
  CHECK(std::count(id.begin(), id.end(), 0.0) == 6);
  CHECK(std::all_of(id.begin(), id.end(),
                    [](double x) { return x == 0.0 || x == 1.0; }));

  const mnp::Matrix nulle(2, 2);
  CHECK(std::all_of(nulle.begin(), nulle.end(),
                    [](double x) { return x == 0.0; }));
}

// ==========================================================================
// Matrix::ajouterLigne
// ==========================================================================

TEST_CASE("Matrice : ajouterLigne") {
  mnp::Matrix m({{1, 2}});
  m.ajouterLigne(mnp::Vector({3, 4}));
  CHECK(m.nbLignes() == 2);
  CHECK(m.nbColonne() == 2);
  CHECK(m == mnp::Matrix({{1, 2}, {3, 4}}));
  CHECK(m.getLigne(1) == std::vector<double>({3, 4}));
  CHECK_MESSAGE(m.getLigne(0) == std::vector<double>({1, 2}),
                "Les lignes existantes ne doivent pas bouger");
}

TEST_CASE("Matrice : ajouterLigne sur une matrice non carrée") {
  // 2×3 → 3×3 : la ligne ajoutée a autant d'éléments que de colonnes
  mnp::Matrix m({{1, 2, 3}, {4, 5, 6}});
  m.ajouterLigne(mnp::Vector({7, 8, 9}));
  CHECK(m == mnp::Matrix({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}));
  CHECK(m.getColonne(2) == std::vector<double>({3, 6, 9}));
}

TEST_CASE("Matrice : ajouterLigne enchaîné") {
  mnp::Matrix m({{1, 2}});
  m.ajouterLigne(mnp::Vector({3, 4})).ajouterLigne(mnp::Vector({5, 6}));
  CHECK(m.nbLignes() == 3);
  CHECK(m == mnp::Matrix({{1, 2}, {3, 4}, {5, 6}}));
  CHECK_MESSAGE(&m.ajouterLigne(mnp::Vector({7, 8})) == &m,
                "ajouterLigne doit renvoyer la matrice elle-même (*this)");
}

TEST_CASE("Matrice : construire ligne par ligne") {
  // Pas de matrice vide : on part de la première ligne, puis on ajoute
  mnp::Matrix m({{1, 2, 3}});
  m.ajouterLigne(mnp::Vector({4, 5, 6}));
  m.ajouterLigne(mnp::Vector({7, 8, 9}));
  CHECK(m.nbLignes() == 3);
  CHECK(m == mnp::Matrix({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}));
}

TEST_CASE("Matrice : le vide est refusé") {
  // Contrat : une matrice a au moins une ligne et une colonne
  CHECK_THROWS_AS(mnp::Matrix(0, 3), std::invalid_argument);
  CHECK_THROWS_AS(mnp::Matrix(2, 0), std::invalid_argument);
  CHECK_THROWS_AS(mnp::Matrix(0, 0), std::invalid_argument);
  CHECK_THROWS_AS(mnp::Matrix::zeros(0, 3), std::invalid_argument);
  CHECK_THROWS_AS(mnp::Matrix::ones(2, 0), std::invalid_argument);
  CHECK_THROWS_AS(mnp::Matrix::identity(0), std::invalid_argument);
}

TEST_CASE("Matrice : ajouterLigne, taille fausse") {
  mnp::Matrix m({{1, 2}, {3, 4}});
  const mnp::Matrix copie = m;
  CHECK_THROWS_AS(m.ajouterLigne(mnp::Vector({1, 2, 3})),
                  std::invalid_argument);
  CHECK_THROWS_AS(m.ajouterLigne(mnp::Vector({1})), std::invalid_argument);
  // Garantie forte : une exception laisse la matrice intacte
  CHECK(m.nbLignes() == 2);
  CHECK(m == copie);
}

// ==========================================================================
// Matrix::ajouterColonne
// ==========================================================================

TEST_CASE("Matrice : ajouterColonne") {
  mnp::Matrix m({{1, 2}, {3, 4}});
  m.ajouterColonne(mnp::Vector({5, 6}));
  CHECK(m.nbLignes() == 2);
  CHECK(m.nbColonne() == 3);
  CHECK(m == mnp::Matrix({{1, 2, 5}, {3, 4, 6}}));
  CHECK(m.getColonne(2) == std::vector<double>({5, 6}));
}

TEST_CASE("Matrice : ajouterColonne sur 3 lignes (décalage croissant)") {
  // Chaque ligne i avance de i cases dans le stockage : c'est ce test qui
  // vérifie que la ligne 2 est décalée de 2, et pas de 1
  mnp::Matrix m({{1, 2}, {3, 4}, {5, 6}});
  m.ajouterColonne(mnp::Vector({7, 8, 9}));
  CHECK(m == mnp::Matrix({{1, 2, 7}, {3, 4, 8}, {5, 6, 9}}));
  CHECK(m.getColonne(m.nbColonne() - 1) == std::vector<double>({7, 8, 9}));
  CHECK_MESSAGE(m.getColonne(0) == std::vector<double>({1, 3, 5}),
                "Les colonnes existantes ne doivent pas bouger");
}

TEST_CASE("Matrice : ajouterColonne enchaîné") {
  mnp::Matrix m({{1}, {2}});
  m.ajouterColonne(mnp::Vector({3, 4})).ajouterColonne(mnp::Vector({5, 6}));
  CHECK(m == mnp::Matrix({{1, 3, 5}, {2, 4, 6}}));
  CHECK_MESSAGE(&m.ajouterColonne(mnp::Vector({7, 8})) == &m,
                "ajouterColonne doit renvoyer la matrice elle-même (*this)");
}

TEST_CASE("Matrice : ajouterColonne à partir d'une seule colonne") {
  // Le plus petit cas permis : colonne = 1 avant l'ajout
  mnp::Matrix m({{1}, {2}});
  m.ajouterColonne(mnp::Vector({3, 4}));
  CHECK(m.nbColonne() == 2);
  CHECK(m == mnp::Matrix({{1, 3}, {2, 4}}));
}

TEST_CASE("Matrice : ajouterColonne, taille fausse") {
  mnp::Matrix m({{1, 2}, {3, 4}});
  const mnp::Matrix copie = m;
  CHECK_THROWS_AS(m.ajouterColonne(mnp::Vector({1, 2, 3})),
                  std::invalid_argument);
  CHECK_THROWS_AS(m.ajouterColonne(mnp::Vector({1})), std::invalid_argument);
  // Garantie forte : une exception laisse la matrice intacte
  CHECK(m.nbColonne() == 2);
  CHECK(m == copie);
}

TEST_CASE("Matrice : ajouterColonne puis ajouterLigne") {
  mnp::Matrix m({{1}});
  m.ajouterColonne(mnp::Vector({2})).ajouterLigne(mnp::Vector({3, 4}));
  CHECK(m == mnp::Matrix({{1, 2}, {3, 4}}));
}

// ==========================================================================
// Matrix : affectation (possible depuis que ligne et colonne ne sont plus
// const)
// ==========================================================================

TEST_CASE("Matrice : affectation a = b") {
  mnp::Matrix a({{1, 2}, {3, 4}});
  const mnp::Matrix b({{5, 6}, {7, 8}});

  SUBCASE("Même taille") {
    a = b;
    CHECK(a == b);
  }

  SUBCASE("Taille différente : a prend la taille de b") {
    const mnp::Matrix grande({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}});
    a = grande;
    CHECK(a.nbLignes() == 3);
    CHECK(a.nbColonne() == 3);
    CHECK(a == grande);
  }

  SUBCASE("Copie indépendante : modifier a ne modifie pas b") {
    mnp::Matrix c({{0, 0}, {0, 0}});
    c = a;
    c(0, 0) = 42;
    CHECK(a(0, 0) == 1);
  }

  SUBCASE("Auto-affectation") {
    const mnp::Matrix avant = a;
    mnp::Matrix &ref = a; // passer par une référence évite l'avertissement
    a = ref;              // -Wself-assign-overloaded de certains compilateurs
    CHECK(a == avant);
  }

  SUBCASE("Affectation par déplacement") {
    mnp::Matrix source({{9, 9, 9}});
    a = std::move(source);
    CHECK(a.nbLignes() == 1);
    CHECK(a == mnp::Matrix({{9, 9, 9}}));
  }
}

TEST_CASE("Matrice : affectation dans un std::vector<Matrix>") {
  // Ne compilait pas quand ligne et colonne étaient const
  std::vector<mnp::Matrix> v = {mnp::Matrix::identity(2), mnp::Matrix(3, 3)};
  v.erase(v.begin()); // décale les éléments : il faut l'affectation
  CHECK(v.size() == 1);
  CHECK(v[0].nbLignes() == 3);
  std::swap(v[0], v[0]);
  mnp::Matrix x = mnp::Matrix::identity(2);
  mnp::Matrix y(3, 3);
  std::swap(x, y);
  CHECK(x.nbLignes() == 3);
  CHECK(y.isIdentity());
}

// Déplacer = reprendre le tableau de la source, sans le recopier. La preuve est
// l'adresse du premier élément : la même après un déplacement, une autre après
// une copie.
TEST_CASE("Matrice : copie et déplacement") {
  // Sans noexcept, std::vector<Matrix> copierait en s'agrandissant. Vérifie
  // aussi que le constructeur par déplacement existe : sinon, la copie, qui
  // peut lever une exception, le remplacerait en silence.
  static_assert(std::is_nothrow_move_constructible_v<mnp::Matrix>);
  static_assert(std::is_nothrow_move_assignable_v<mnp::Matrix>);

  const mnp::Matrix attendu = fabriquer({{1, 2, 3}, {4, 5, 6}});
  mnp::Matrix a = attendu;
  const double *tableau = &a(0, 0);

  SUBCASE("constructeur par copie : deux tableaux indépendants") {
    mnp::Matrix b(a);
    CHECK(&b(0, 0) != tableau);
    b(0, 0) = 100;
    CHECK(a == attendu);
  }
  SUBCASE("constructeur par déplacement : le tableau est repris") {
    mnp::Matrix b(std::move(a));
    CHECK(&b(0, 0) == tableau);
    CHECK(b == attendu);
  }
  SUBCASE("affectation par déplacement : tableau et dimensions repris") {
    mnp::Matrix b(1, 1);
    b = std::move(a);
    CHECK(&b(0, 0) == tableau);
    REQUIRE(b.nbLignes() == 2);
    REQUIRE(b.nbColonne() == 3);
    CHECK(b == attendu);
  }
  SUBCASE("la source peut recevoir une autre matrice") {
    mnp::Matrix b(std::move(a));
    a = fabriquer({{7, 8}});
    REQUIRE(a.nbLignes() == 1);
    REQUIRE(a.nbColonne() == 2);
    CHECK(a == fabriquer({{7, 8}}));
    CHECK(b == attendu);
  }
  SUBCASE("après construction par déplacement, la source est vide (0 × 0)") {
    mnp::Matrix b(std::move(a));
    CHECK(a.nbLignes() == 0);
    CHECK(a.nbColonne() == 0);
    CHECK(a.begin() == a.end());
    CHECK_THROWS_AS(a.at(0, 0), std::invalid_argument);
  }
  SUBCASE("après affectation par déplacement, la source est vide (0 × 0)") {
    mnp::Matrix b(1, 1);
    b = std::move(a);
    CHECK(a.nbLignes() == 0);
    CHECK(a.nbColonne() == 0);
    CHECK(a.begin() == a.end());
    CHECK_THROWS_AS(a.at(0, 0), std::invalid_argument);
  }
  SUBCASE("un std::vector<Matrix> qui s'agrandit déplace ses matrices") {
    std::vector<mnp::Matrix> v;
    v.push_back(std::move(a));
    v.reserve(v.capacity() + 1); // force une réallocation
    CHECK(&v[0](0, 0) == tableau);
    CHECK(v[0] == attendu);
  }
}

TEST_CASE("Matrice : fabriques zeros et ones") {
  SUBCASE("zeros : dimensions et contenu") {
    mnp::Matrix z = mnp::Matrix::zeros(2, 3);
    CHECK(z.nbLignes() == 2);
    CHECK(z.nbColonne() == 3);
    CHECK(z.isZero());
    CHECK(z == fabriquer({{0, 0, 0}, {0, 0, 0}}));
  }
  SUBCASE("ones : dimensions et contenu, toutes les cases") {
    mnp::Matrix u = mnp::Matrix::ones(3, 2);
    CHECK(u.nbLignes() == 3);
    CHECK(u.nbColonne() == 2);
    CHECK(u == fabriquer({{1, 1}, {1, 1}, {1, 1}}));
    CHECK(std::all_of(u.begin(), u.end(), [](double x) { return x == 1.0; }));
    CHECK_FALSE(u.isZero());
  }
  SUBCASE("zeros carrée : neutre pour l'addition, absorbante pour le produit") {
    mnp::Matrix a = fabriquer({{1, 2}, {3, 4}});
    CHECK(a + mnp::Matrix::zeros(2, 2) == a);
    CHECK((a * mnp::Matrix::zeros(2, 2)).isZero());
  }
  SUBCASE("ones : chaque case du produit (n × k) · (k × m) vaut k") {
    mnp::Matrix p = mnp::Matrix::ones(2, 4) * mnp::Matrix::ones(4, 3);
    CHECK(p.nbLignes() == 2);
    CHECK(p.nbColonne() == 3);
    CHECK(std::all_of(p.begin(), p.end(), [](double x) { return x == 4.0; }));
  }
  SUBCASE("1 × 1") { CHECK(mnp::Matrix::ones(1, 1) == fabriquer({{1}})); }
  SUBCASE("dimensions négatives refusées") {
    CHECK_THROWS_AS(mnp::Matrix::zeros(-1, 3), std::invalid_argument);
    CHECK_THROWS_AS(mnp::Matrix::zeros(2, -1), std::invalid_argument);
    // −1 × −2 = 2 : le produit est positif, la vérification doit porter
    // sur chaque dimension
    CHECK_THROWS_AS(mnp::Matrix::zeros(-1, -2), std::invalid_argument);
    CHECK_THROWS_AS(mnp::Matrix::ones(-1, -2), std::invalid_argument);
  }
}

// Matrix::determinant délègue à LuDecomposition : les cas détaillés sont
// dans test_lu.cpp, ici on vérifie seulement le branchement
TEST_CASE("Matrice : déterminant") {
  SUBCASE("2 × 2 connue") {
    CHECK(fabriquer({{1, 2}, {3, 4}}).determinant() == doctest::Approx(-2));
  }
  SUBCASE("échange de lignes : le signe change") {
    CHECK(fabriquer({{0, 1}, {1, 0}}).determinant() == doctest::Approx(-1));
  }
  SUBCASE("singulière : 0") {
    CHECK(fabriquer({{1, 2}, {2, 4}}).determinant() == doctest::Approx(0));
  }
  SUBCASE("non carrée refusée") {
    CHECK_THROWS_AS(mnp::Matrix(2, 3).determinant(), std::invalid_argument);
  }
}

} // TEST_SUITE("Matrix")
