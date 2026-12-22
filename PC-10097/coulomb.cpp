// Discovery only. The interval verifier does not call this code.
#include <algorithm>
#include <cmath>
#include <vector>
extern "C" double eval_coulomb(int n, const double *x, double *g) {
  std::vector<double> p(3 * n), scale(n);
  std::fill(g, g + 3 * n, 0.0);
  double energy = 0;
  for (int i = 0; i < n; i++) {
    double h = 0;
    for (int a = 0; a < 3; a++)
      h += x[3 * i + a] * x[3 * i + a];
    scale[i] = 1 / std::sqrt(h);
    for (int a = 0; a < 3; a++)
      p[3 * i + a] = scale[i] * x[3 * i + a];
  }
  for (int i = 0; i < 3 * n; i += 3) {
    double total = 0;
    for (int j = 0; j < i; j += 3) {
      double a = p[i] - p[j], b = p[i + 1] - p[j + 1], c = p[i + 2] - p[j + 2];
      double w = 1 / std::sqrt(a * a + b * b + c * c);
      total += w;
      w *= w * w;
      g[i] -= a * w;
      g[i + 1] -= b * w;
      g[i + 2] -= c * w;
      g[j] += a * w;
      g[j + 1] += b * w;
      g[j + 2] += c * w;
    }
    energy += total;
  }
  for (int i = 0; i < 3 * n; i += 3) {
    double h = 0;
    for (int a = i; a < i + 3; a++)
      h += p[a] * g[a];
    for (int a = i; a < i + 3; a++)
      g[a] = scale[i / 3] * (g[a] - h * p[a]);
  }
  return energy;
}
