// Banc d'essai du produit matriciel : ancien produit i-k-j séquentiel (commit
// 5611a07) contre l'opérateur * actuel (blocs de TAILLE_BLOC + parallèle TBB,
// séquentiel sous le seuil).
//
// Usage : ./bench_matmul
// À lancer depuis le build Release, sinon les sanitizers faussent les temps :
//   cmake -B build-release -DCMAKE_BUILD_TYPE=Release
//   cmake --build build-release && ./build-release/bench_matmul
//
// Pour chaque taille M × K × N : deux matrices aléatoires (graine fixe, donc
// mêmes données à chaque lancement). Chaque produit est lancé plusieurs fois et
// on garde le temps le plus court. "écart max" est la plus grande différence
// entre les deux résultats, case par case (attendu : 0).
// Temps en ms.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>

#include "mnp/Matrix.hpp"

using mnp::Matrix;

// Ancien produit, recopié tel quel : ordre i, k, j, sans blocs ni threads.
// Il passe par les itérateurs publics pour lire le tableau brut de la matrice.
static Matrix ancien(const Matrix &A, const Matrix &B, int M, int K, int N) {
  Matrix res(M, N);
  double *r = &*res.begin();
  const double *a = &*A.begin();
  const double *b = &*B.begin();
  for (int i = 0; i < M; i++) {
    double *ligne_res = r + i * N;
    for (int k = 0; k < K; k++) {
      const double a_ik = a[i * K + k];
      const double *ligne_b = b + k * N;
      for (int j = 0; j < N; j++)
        ligne_res[j] += a_ik * ligne_b[j];
    }
  }
  return res;
}

static Matrix aleatoire(int m, int n, std::mt19937 &gen) {
  std::uniform_real_distribution<double> d(-1, 1);
  Matrix x(m, n);
  for (double &v : x)
    v = d(gen);
  return x;
}

// Meilleur temps (ms) sur `reps` lancements de f
template <class F> static double chrono_ms(F f, int reps) {
  double meilleur = 1e300;
  for (int r = 0; r < reps; r++) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    const auto t1 = std::chrono::steady_clock::now();
    meilleur = std::min(
        meilleur, std::chrono::duration<double, std::milli>(t1 - t0).count());
  }
  return meilleur;
}

int main() {
  std::mt19937 gen(42);
  struct Taille {
    int M, K, N;
  };
  const Taille tailles[] = {
      {2, 2, 2},          {8, 8, 8},          {33, 17, 45},
      {64, 64, 64},       {100, 100, 100},    {65, 129, 63},
      {256, 256, 256},    {500, 300, 700},    {512, 512, 512},
      {1000, 1000, 1000}, {1024, 1024, 1024}, {1500, 1500, 1500},
      {2000, 2000, 2000}, {1, 1000, 1000},    {1000, 1000, 1}};

  std::printf("Produit matriciel, TAILLE_BLOC = %d\n\n", TAILLE_BLOC);
  std::printf("%-16s %12s %12s %8s %10s\n", "M x K x N", "ancien", "nouveau",
              "gain", "ecart max");

  for (const auto &[M, K, N] : tailles) {
    const Matrix A = aleatoire(M, K, gen);
    const Matrix B = aleatoire(K, N, gen);

    // Vérification : les deux produits doivent donner le même résultat
    const Matrix R0 = ancien(A, B, M, K, N);
    const Matrix R1 = A * B;
    double ecart = 0;
    auto it = R1.begin();
    for (double v : R0)
      ecart = std::max(ecart, std::abs(v - *it++));

    // Moins de répétitions pour les grandes tailles
    const long long ops = static_cast<long long>(M) * K * N;
    const int reps = ops > 1'000'000'000 ? 3 : ops > 10'000'000 ? 5 : 50;

    volatile double puits = 0; // empêche le compilateur de supprimer le calcul
    const double t_ancien = chrono_ms(
        [&] {
          const Matrix r = ancien(A, B, M, K, N);
          puits = *r.begin();
        },
        reps);
    const double t_nouveau = chrono_ms(
        [&] {
          const Matrix r = A * B;
          puits = *r.begin();
        },
        reps);

    char nom[32];
    std::snprintf(nom, sizeof nom, "%dx%dx%d", M, K, N);
    std::printf("%-16s %12.3f %12.3f %7.2fx %10.1e\n", nom, t_ancien,
                t_nouveau, t_ancien / t_nouveau, ecart);
  }
}
