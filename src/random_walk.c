#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>

/* Random-walk contribution of each edge to each comparison (Davies et al.
 * 2022). A walk from `from` to `to` follows the flow, and its probability is
 * split equally between its edges. We get the 1 / length share as the
 * integral of x^(length - 1) over [0, 1], using the quadrature rule (x, q).
 *
 * edge_weights: n x n matrix, 0 where no study compares the pair
 * phi:          n x R matrix of potentials, one column per comparison
 * from, to:     start and end vertex of each comparison
 * edges:        E x 2 matrix of vertices
 * x, q:         quadrature nodes and weights on [0, 1]
 * Vertices are numbered from 1. Returns an R x E matrix. */
static SEXP random_walk(SEXP edge_weights_, SEXP phi_, SEXP from_, SEXP to_, 
  SEXP edges_, SEXP x_, SEXP q_)
{
  const int n = Rf_nrows(phi_), R = Rf_ncols(phi_), E = Rf_nrows(edges_);
  const int K = LENGTH(x_);
  const double *edge_weights = REAL(edge_weights_), *x = REAL(x_), *q = REAL(q_);
  const int *from = INTEGER(from_), *to = INTEGER(to_);
  const int *a = INTEGER(edges_), *b = a + E;

  SEXP out_ = PROTECT(Rf_allocMatrix(REALSXP, R, E));
  double *out = REAL(out_);

  int *tail = (int *) R_alloc(E, sizeof(int));
  int *head = (int *) R_alloc(E, sizeof(int));
  int *order = (int *) R_alloc(E, sizeof(int));
  int *head_order = (int *) R_alloc(E, sizeof(int));
  double *key = (double *) R_alloc(E, sizeof(double));
  double *head_key = (double *) R_alloc(E, sizeof(double));
  double *p = (double *) R_alloc(E, sizeof(double));
  double *C = (double *) R_alloc(E, sizeof(double));
  double *total = (double *) R_alloc(n, sizeof(double));
  int *n_out = (int *) R_alloc(n, sizeof(int));
  double *F = (double *) R_alloc(n, sizeof(double));
  double *B = (double *) R_alloc(n, sizeof(double));

  for (int r = 0; r < R; r++) {
    R_CheckUserInterrupt();
    const double *phi = REAL(phi_) + (R_xlen_t) r * n;
    const int s = from[r] - 1, t = to[r] - 1;

    /* Orient each edge along its flow, which runs from low to high phi. */
    Memzero(total, n);
    Memzero(n_out, n);
    for (int e = 0; e < E; e++) {
      int u = a[e] - 1, v = b[e] - 1;
      if (phi[u] > phi[v]) {
        int tmp = u;
        u = v;
        v = tmp;
      }
      const double flow = edge_weights[u + (R_xlen_t) v * n] * (phi[v] - phi[u]);
      tail[e] = u;
      head[e] = v;
      /* t is absorbing */
      p[e] = (flow < 1e-12 || u == t) ? 0 : flow;
      if (p[e] > 0) n_out[u]++;
      key[e] = phi[u];
      order[e] = e;
      head_key[e] = -phi[v];
      head_order[e] = e;
      C[e] = 0;
    }

    /* Flow into a dead end (other than t) is rounding error in phi. Remove
     * it, working down from the highest head potential so that a vertex's
     * out-degree is final before its in-edges are checked. */
    rsort_with_index(head_key, head_order, E);
    for (int i = 0; i < E; i++) {
      const int e = head_order[i];
      if (p[e] > 0 && head[e] != t && n_out[head[e]] == 0) {
        p[e] = 0;
        n_out[tail[e]]--;
      }
    }
    for (int e = 0; e < E; e++) total[tail[e]] += p[e];
    for (int e = 0; e < E; e++) {
      if (p[e] > 0) p[e] /= total[tail[e]];
    }

    /* Edges sorted by tail potential are in topological order. */
    rsort_with_index(key, order, E);

    /* F[v]: sum of x^len * P(walk) over walks s -> v; B[u]: same for u -> t.
     * Leaving out x for edge e gives x^(len - 1) * P(walk). */
    for (int k = 0; k < K; k++) {
      Memzero(F, n);
      Memzero(B, n);
      F[s] = 1;
      B[t] = 1;
      for (int i = 0; i < E; i++) {
        const int e = order[i];
        F[head[e]] += x[k] * p[e] * F[tail[e]];
      }
      for (int i = E - 1; i >= 0; i--) {
        const int e = order[i];
        B[tail[e]] += x[k] * p[e] * B[head[e]];
      }
      for (int e = 0; e < E; e++) {
        C[e] += q[k] * F[tail[e]] * p[e] * B[head[e]];
      }
    }
    for (int e = 0; e < E; e++) out[r + (R_xlen_t) e * R] = C[e];
  }

  UNPROTECT(1);
  return out_;
}

static const R_CallMethodDef call_methods[] = {
  {"C_random_walk", (DL_FUNC) &random_walk, 7},
  {NULL, NULL, 0}
};

void R_init_nmacontrib(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
