# MiniNumpy

Bibliothèque de calcul numérique écrite de zéro en C++20, pour réapprendre le C++ et les maths du Master.

Le but : réimplémenter en C++ le réseau de neurones du livre _Neural Networks from Scratch in Python_, avec cette bibliothèque à la place de NumPy, jusqu'à l'entraîner sur Fashion-MNIST.

## Avancement

| Étape | Sujet                       | Contenu                                                         | État    |
| ----- | --------------------------- | --------------------------------------------------------------- | ------- |
| 0     | Compiler à la main          | Makefile, doctest                                               | OK      |
| 1     | `Vector`                    | norme, produit scalaire, angle                                  | OK      |
| 2     | `Matrix`                    | opérations, produit, transposée, affichage                      | OK      |
| 3     | Systèmes linéaires          | Gauss avec pivot partiel, LU, déterminant, inverse              | OK      |
| 4     | Moindres carrés             | régression linéaire et polynomiale, CSV, validation croisée     | OK      |
| 5     | Aléatoire et Monte Carlo    | `mnp::Random`, `Matrix::random`, π par Monte Carlo, histogramme | OK      |
| 6     | Optimisation                | descente de gradient, Newton                                    | à venir |
| 7     | Valeurs propres et ACP      | puissance itérée, QR                                            | à venir |
| 8     | Différentiation automatique | nombres duaux, mode inverse                                     | à venir |
| 9     | Projet final                | le réseau de neurones de NNFS sur Fashion-MNIST                 | à venir |

## Compiler

Prérequis : un compilateur C++20 et **CMake ≥ 4.0**.

```sh
cmake -B build                       # Debug : -Werror, sanitizers ASan et UBSan
cmake --build build
ctest --test-dir build

cmake -B build -DMNP_SANITIZERS=OFF  # Debug sans sanitizers (environ 10 fois plus rapide)

cmake -B build-release -DCMAKE_BUILD_TYPE=Release   # pour les mesures de temps
cmake --build build-release
```

Chaque fichier de `apps/` devient un exécutable. Les démos se lancent depuis la racine du dépôt : elles écrivent un CSV dans `sorties/`, que le script de `scripts/` du même nom trace avec gnuplot.

```sh
./build-release/MonteCarlo && gnuplot scripts/monte_carlo.gp   # sorties/monte_carlo.png
```

## Exemple

```cpp
#include "mnp/Linalg.hpp"
#include "mnp/Random.hpp"

// résoudre Ax = b
const mnp::Matrix A({{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}});
auto x = mnp::solve(A, {8, -11, -3});                // {2, 3, -1}

// ajuster une droite y = ax + b sur des points (x, y)
auto ab = mnp::regressionLineaire(mnp::Matrix({{0, 0}, {1, 1}, {2, 1}}));   // {0.5, 1/6}

// une matrice aléatoire reproductible
auto gen = mnp::Random::graine(42);
auto W = mnp::Matrix::normale(4, 2, 0.0, 0.01, gen); // N(0, 0.01²)
```

## Organisation

```
include/mnp/   en-têtes publics          apps/      démos
src/           implémentation (libmnp)   tests/     tests doctest
scripts/       scripts gnuplot           sorties/   CSV et images des démos
data/          jeux de données           docs/carnet/  carnet de maths en LaTeX (make doc)
```

Conventions : noms en français sauf ceux repris de NumPy (`zeros`, `transpose`), jamais de `==` sur des `double` (`mnp::approx_equal`), pas de générateur aléatoire global (chaque fonction reçoit un `mnp::Random&`).

## Référence

> Harrison Kinsley et Daniel Kukieła, _Neural Networks from Scratch in Python_, 2020. <https://nnfs.io>

Le code de ce dépôt est une réécriture personnelle en C++. Il ne reprend ni le texte ni le code Python du livre.
