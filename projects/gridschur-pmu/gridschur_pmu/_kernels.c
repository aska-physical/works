/* C99 kernels for gridschur_pmu.
 *
 * T is the transfer matrix stored so that T[s*E + e] is the flow added to line e
 * per unit of compensating transfer across the terminals of line s.  For an
 * outage set S the compensation y solves (I - T_SS)^t y = f_S and the surviving
 * flows are f + sum_s y_s T[s].  det(I - T_SS) equals det(I - Pi_SS), the ratio
 * of weighted spanning-tree counts tau(G \ S) / tau(G), so it is zero exactly
 * when S disconnects the network.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static int nthreads_or_one(int t) { return t > 0 ? t : 1; }

int64_t gs_pair_index(int64_t E, int64_t i, int64_t j) {
    return i * E - i * (i + 1) / 2 + (j - i - 1);
}

/* Number of triples whose first index is < i, for E items. */
static int64_t triples_before(int64_t E, int64_t i) {
    int64_t a = E, b = E - i;
    return (a * (a - 1) * (a - 2) - b * (b - 1) * (b - 2)) / 6;
}

int64_t gs_triple_index(int64_t E, int64_t i, int64_t j, int64_t k) {
    return triples_before(E, i) + gs_pair_index(E - i - 1, j - i - 1, k - i - 1);
}

/* gap[0] = largest |det| classed as islanding, gap[1] = smallest |det| not. */
static void note_gap(double det, double tol, double *lo, double *hi) {
    double a = fabs(det);
    if (a < tol) { if (a > *lo) *lo = a; }
    else if (a < *hi) *hi = a;
}

/* Lines per block: BLOCK rows of T fit a private L2 cache for up to about 2,000
 * lines, which keeps the exhaustive screens off the shared cache. */
enum { BLOCK = 48 };

static int imin(int a, int b) { return a < b ? a : b; }
static int imax(int a, int b) { return a > b ? a : b; }

/* All E*(E-1)/2 double outages. sev = worst surviving loading, -1 if islanding. */
void gs_screen2(int E, const double *T, const double *f, const double *invcap,
                double tol, float *sev, double *gap, int nthreads) {
    double lo = 0.0, hi = INFINITY;
    int blocks = (E + BLOCK - 1) / BLOCK;
#pragma omp parallel num_threads(nthreads_or_one(nthreads)) reduction(max:lo) reduction(min:hi)
    {
        double *c = malloc((size_t)E * sizeof *c);
        memcpy(c, invcap, (size_t)E * sizeof *c);
#pragma omp for schedule(dynamic, 1) collapse(2)
        for (int bi = 0; bi < blocks; bi++)
            for (int bj = 0; bj < blocks; bj++) {
                if (bj < bi) continue;
                for (int i = bi * BLOCK; i < imin(E, (bi + 1) * BLOCK); i++) {
                    const double *restrict Ti = T + (size_t)i * E;
                    double a = 1.0 - Ti[i];
                    c[i] = 0.0;
                    for (int j = imax(i + 1, bj * BLOCK); j < imin(E, (bj + 1) * BLOCK); j++) {
                        const double *restrict Tj = T + (size_t)j * E;
                        float *out = sev + gs_pair_index(E, i, j);
                        double b = 1.0 - Tj[j];
                        double det = a * b - Ti[j] * Tj[i];
                        note_gap(det, tol, &lo, &hi);
                        if (fabs(det) < tol) { *out = -1.0f; continue; }
                        double yi = (b * f[i] + Tj[i] * f[j]) / det;
                        double yj = (a * f[j] + Ti[j] * f[i]) / det;
                        double m = 0.0;
                        c[j] = 0.0;
#pragma omp simd reduction(max:m)
                        for (int e = 0; e < E; e++) {
                            double v = fabs(f[e] + yi * Ti[e] + yj * Tj[e]) * c[e];
                            m = v > m ? v : m;
                        }
                        c[j] = invcap[j];
                        *out = (float)m;
                    }
                    c[i] = invcap[i];
                }
            }
        free(c);
    }
    gap[0] = lo; gap[1] = hi;
}

/* All E*(E-1)*(E-2)/6 triple outages, by bordering each pair (i, j) with a third
 * line k.  k runs in blocks, so the pair solution is recomputed once per block. */
void gs_screen3(int E, const double *T, const double *f, const double *invcap,
                double tol, float *sev, double *gap, int nthreads) {
    double lo = 0.0, hi = INFINITY;
#pragma omp parallel num_threads(nthreads_or_one(nthreads)) reduction(max:lo) reduction(min:hi)
    {
        double *c = malloc((size_t)E * sizeof *c);
        double *g = malloc((size_t)E * sizeof *g);
        memcpy(c, invcap, (size_t)E * sizeof *c);
#pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < E - 2; i++) {
            const double *restrict Ti = T + (size_t)i * E;
            double a = 1.0 - Ti[i];
            c[i] = 0.0;
            for (int k0 = (i + 2) / BLOCK * BLOCK; k0 < E; k0 += BLOCK) {
                int k1 = imin(E, k0 + BLOCK);
                for (int j = i + 1; j < k1 - 1; j++) {
                    const double *restrict Tj = T + (size_t)j * E;
                    int k = imax(j + 1, k0);
                    float *out = sev + gs_triple_index(E, i, j, k);
                    double b = 1.0 - Tj[j];
                    double det2 = a * b - Ti[j] * Tj[i];
                    if (fabs(det2) < tol) {          /* the pair already islands */
                        for (; k < k1; k++) *out++ = -1.0f;
                        continue;
                    }
                    double y0i = (b * f[i] + Tj[i] * f[j]) / det2;
                    double y0j = (a * f[j] + Ti[j] * f[i]) / det2;
#pragma omp simd
                    for (int e = 0; e < E; e++) g[e] = f[e] + y0i * Ti[e] + y0j * Tj[e];
                    c[j] = 0.0;
                    for (; k < k1; k++) {
                        const double *restrict Tk = T + (size_t)k * E;
                        double ai = (b * Tk[i] + Tj[i] * Tk[j]) / det2;
                        double aj = (a * Tk[j] + Ti[j] * Tk[i]) / det2;
                        double s = 1.0 - Tk[k] - (Ti[k] * ai + Tj[k] * aj);
                        double det = det2 * s;
                        note_gap(det, tol, &lo, &hi);
                        if (fabs(det) < tol) { *out++ = -1.0f; continue; }
                        double yk = g[k] / s, yi = ai * yk, yj = aj * yk, m = 0.0;
                        c[k] = 0.0;
#pragma omp simd reduction(max:m)
                        for (int e = 0; e < E; e++) {
                            double v = fabs(g[e] + yk * Tk[e] + yi * Ti[e] + yj * Tj[e]) * c[e];
                            m = v > m ? v : m;
                        }
                        c[k] = invcap[k];
                        *out++ = (float)m;
                    }
                    c[j] = invcap[j];
                }
            }
            c[i] = invcap[i];
        }
        free(c); free(g);
    }
    gap[0] = lo; gap[1] = hi;
}

/* Full post-outage flow vectors for a list of m outage sets of size k <= 3.
 * out may be NULL (then only sev and det are produced). */
void gs_flows(int E, int k, int64_t m, const int32_t *sets, const double *T,
              const double *f, const double *invcap, double tol,
              double *out, double *sev, double *det, int nthreads) {
#pragma omp parallel num_threads(nthreads_or_one(nthreads))
    {
        double *buf = malloc((size_t)E * sizeof *buf);
#pragma omp for schedule(static)
        for (int64_t q = 0; q < m; q++) {
            const int32_t *S = sets + q * k;
            double A[3][4], y[3] = {0, 0, 0}, d = 1.0;
            double *r = out ? out + (size_t)q * E : buf;
            for (int a = 0; a < k; a++) {
                for (int b = 0; b < k; b++)
                    A[a][b] = (a == b) - T[(size_t)S[b] * E + S[a]];
                A[a][k] = f[S[a]];
            }
            /* I - T_SS is diagonally similar to a PSD matrix: diagonal pivoting. */
            int done[3] = {0, 0, 0}, ord[3], singular = 0;
            for (int step = 0; step < k; step++) {
                int p = -1;
                for (int a = 0; a < k; a++)
                    if (!done[a] && (p < 0 || A[a][a] > A[p][p])) p = a;
                done[p] = 1; ord[step] = p; d *= A[p][p];
                if (fabs(d) < tol) { singular = 1; break; }
                for (int a = 0; a < k; a++) if (!done[a]) {
                    double l = A[a][p] / A[p][p];
                    for (int b = 0; b <= k; b++) if (b == k || !done[b]) A[a][b] -= l * A[p][b];
                    A[a][p] = 0.0;
                }
            }
            det[q] = d;
            if (singular) {
                sev[q] = -1.0;
                if (out) for (int e = 0; e < E; e++) r[e] = NAN;
                continue;
            }
            for (int step = k - 1; step >= 0; step--) {
                int p = ord[step];
                double v = A[p][k];
                for (int t = step + 1; t < k; t++) v -= A[p][ord[t]] * y[ord[t]];
                y[p] = v / A[p][p];
            }
            memcpy(r, f, (size_t)E * sizeof *r);
            for (int a = 0; a < k; a++) {
                const double *restrict Ta = T + (size_t)S[a] * E;
                double ya = y[a];
#pragma omp simd
                for (int e = 0; e < E; e++) r[e] += ya * Ta[e];
            }
            for (int a = 0; a < k; a++) r[S[a]] = 0.0;
            double mx = 0.0;
#pragma omp simd reduction(max:mx)
            for (int e = 0; e < E; e++) {
                double v = fabs(r[e]) * invcap[e];
                mx = v > mx ? v : mx;
            }
            sev[q] = mx;
        }
        free(buf);
    }
}

/* ---------- combinatorial connectivity (no floating point) ---------- */

typedef struct { const int32_t *ptr, *nbr, *eid; } adj_t;

static int label_components(int n, adj_t g, const uint8_t *off, int32_t *comp, int32_t *stack) {
    int c = 0;
    for (int v = 0; v < n; v++) comp[v] = -1;
    for (int r = 0; r < n; r++) {
        if (comp[r] >= 0) continue;
        int top = 0;
        stack[top++] = r; comp[r] = c;
        while (top) {
            int v = stack[--top];
            for (int32_t q = g.ptr[v]; q < g.ptr[v + 1]; q++)
                if (!off[g.eid[q]] && comp[g.nbr[q]] < 0) {
                    comp[g.nbr[q]] = c; stack[top++] = g.nbr[q];
                }
        }
        c++;
    }
    return c;
}

/* Graph-search component count for each outage set. */
void gs_components(int n, int E, const int32_t *ptr, const int32_t *nbr, const int32_t *eid,
                   int k, int64_t m, const int32_t *sets, int32_t *count, int nthreads) {
    adj_t g = {ptr, nbr, eid};
#pragma omp parallel num_threads(nthreads_or_one(nthreads))
    {
        uint8_t *off = calloc((size_t)E, 1);
        int32_t *w = malloc((size_t)n * 2 * sizeof *w);
#pragma omp for schedule(static)
        for (int64_t q = 0; q < m; q++) {
            for (int a = 0; a < k; a++) off[sets[q * k + a]] = 1;
            count[q] = label_components(n, g, off, w, w + n);
            for (int a = 0; a < k; a++) off[sets[q * k + a]] = 0;
        }
        free(off); free(w);
    }
}

/* Mark bridges of the graph without lines i, j (iterative low-link DFS).
 * Returns 0 if that graph is already disconnected. */
static int bridges(int n, adj_t g, int i, int j, uint8_t *isb, int32_t *w) {
    int32_t *disc = w, *low = w + n, *par = w + 2 * n, *it = w + 3 * n, *st = w + 4 * n;
    int t = 0, top = 0;
    for (int v = 0; v < n; v++) disc[v] = -1;
    disc[0] = low[0] = t++; par[0] = -1; it[0] = g.ptr[0]; st[top++] = 0;
    while (top) {
        int v = st[top - 1];
        if (it[v] < g.ptr[v + 1]) {
            int32_t q = it[v]++, e = g.eid[q], u = g.nbr[q];
            if (e == i || e == j || e == par[v]) continue;
            if (disc[u] < 0) {
                disc[u] = low[u] = t++; par[u] = e; it[u] = g.ptr[u]; st[top++] = u;
            } else if (disc[u] < low[v]) low[v] = disc[u];
        } else {
            top--;
            if (top) {
                int u = st[top - 1];
                if (low[v] < low[u]) low[u] = low[v];
                if (low[v] > disc[u]) isb[par[v]] = 1;
            }
        }
    }
    return t == n;
}

/* Compare the islanding flags (sev < 0) of every triple with graph search.
 * res[0] = triples, res[1] = islanding by graph search, res[2] = mismatches. */
void gs_audit3(int n, int E, const int32_t *ptr, const int32_t *nbr, const int32_t *eid,
               const float *sev, int64_t *res, int nthreads) {
    adj_t g = {ptr, nbr, eid};
    int64_t tot = 0, isl = 0, bad = 0;
#pragma omp parallel num_threads(nthreads_or_one(nthreads)) reduction(+:tot, isl, bad)
    {
        uint8_t *isb = malloc((size_t)E);
        int32_t *w = malloc((size_t)n * 5 * sizeof *w);
#pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < E - 2; i++)
            for (int j = i + 1; j < E - 1; j++) {
                const float *s = sev + gs_triple_index(E, i, j, j + 1);
                memset(isb, 0, (size_t)E);
                int conn = bridges(n, g, i, j, isb, w);
                for (int k = j + 1; k < E; k++, s++) {
                    int cut = !conn || isb[k];
                    tot++; isl += cut; bad += cut != (*s < 0.0f);
                }
            }
        free(isb); free(w);
    }
    res[0] = tot; res[1] = isl; res[2] = bad;
}

/* ---------- sparse LDL^T refactorization and cascade simulation ---------- */

typedef struct {
    int n, E;
    const int32_t *frm, *to;       /* line terminals in elimination order */
    const double *b;               /* susceptances */
    const int32_t *Ap, *Ai;        /* strict upper pattern, columns ascending */
    const int32_t *epos;           /* line -> entry of Ax */
    const int32_t *parent, *Lp;    /* elimination tree and column pointers of L */
    adj_t g;
} sys_t;

typedef struct {
    double *Ax, *diag, *Lx, *D, *Y, *x;
    int32_t *Li, *Lnz, *pat, *flag, *comp, *stack;
    double *pg, *pl, *cg, *cl;
    uint8_t *off;
} work_t;

static work_t work_new(const sys_t *s) {
    size_t n = (size_t)s->n, nz = (size_t)s->Ap[s->n], ln = (size_t)s->Lp[s->n];
    work_t w;
    double *d = malloc((nz + ln + 8 * n + 8) * sizeof *d);
    int32_t *q = malloc((ln + 5 * n + 8) * sizeof *q);
    w.Ax = d; d += nz; w.Lx = d; d += ln; w.diag = d; d += n; w.D = d; d += n;
    w.Y = d; d += n; w.x = d; d += n; w.pg = d; d += n; w.pl = d; d += n;
    w.cg = d; d += n; w.cl = d;
    w.Li = q; q += ln; w.Lnz = q; q += n; w.pat = q; q += n; w.flag = q; q += n;
    w.comp = q; q += n; w.stack = q;
    w.off = calloc((size_t)s->E, 1);
    return w;
}

static void work_free(work_t *w) { free(w->Ax); free(w->Li); free(w->off); }

/* Up-looking LDL^T of the active Laplacian; one unit shunt per island makes it
 * positive definite and carries no current when the island is balanced. */
static void refactor_solve(const sys_t *s, work_t *w, int ncomp) {
    int n = s->n;
    memset(w->Ax, 0, (size_t)s->Ap[n] * sizeof(double));
    for (int v = 0; v < n; v++) w->diag[v] = 0.0;
    for (int e = 0; e < s->E; e++) if (!w->off[e]) {
        w->Ax[s->epos[e]] -= s->b[e];
        w->diag[s->frm[e]] += s->b[e]; w->diag[s->to[e]] += s->b[e];
    }
    for (int v = n - 1, left = ncomp; v >= 0 && left; v--) {
        int c = w->comp[v];                     /* last bus of each island */
        if (c >= 0) {
            int seen = 0;
            for (int t = 0; t < ncomp - left; t++) seen |= w->stack[t] == c;
            if (!seen) { w->stack[ncomp - left] = c; w->diag[v] += 1.0; left--; }
        }
    }
    for (int k = 0; k < n; k++) {
        int top = n;
        w->Y[k] = 0.0; w->flag[k] = k; w->Lnz[k] = 0;
        for (int p = s->Ap[k]; p < s->Ap[k + 1]; p++) {
            int i = s->Ai[p], len = 0;
            w->Y[i] = w->Ax[p];
            for (; w->flag[i] != k; i = s->parent[i]) { w->pat[len++] = i; w->flag[i] = k; }
            while (len) w->pat[--top] = w->pat[--len];
        }
        double dk = w->diag[k];
        for (; top < n; top++) {
            int i = w->pat[top], p = s->Lp[i], p2 = p + w->Lnz[i];
            double yi = w->Y[i], l = yi / w->D[i];
            w->Y[i] = 0.0;
            for (; p < p2; p++) w->Y[w->Li[p]] -= w->Lx[p] * yi;
            dk -= l * yi;
            w->Li[p2] = k; w->Lx[p2] = l; w->Lnz[i]++;
        }
        w->D[k] = dk;
    }
    for (int k = 0; k < n; k++)
        for (int p = s->Lp[k]; p < s->Lp[k] + w->Lnz[k]; p++) w->x[w->Li[p]] -= w->Lx[p] * w->x[k];
    for (int k = n - 1; k >= 0; k--) {
        double v = w->x[k] / w->D[k];
        for (int p = s->Lp[k]; p < s->Lp[k] + w->Lnz[k]; p++) v -= w->Lx[p] * w->x[w->Li[p]];
        w->x[k] = v;
    }
}

/* DC cascade.  Each round finds islands, balances each one by scaling generation
 * down or shedding load pro rata, solves the DC flow by refactorization and trips
 * every line loaded above trip * rating.  max_rounds = 1 with trip = inf gives a
 * plain refactorization screen (the compiled baseline).
 * out: per set shed fraction, lines tripped, rounds, islands, first-round loading. */
void gs_cascade(int n, int E, const int32_t *frm, const int32_t *to, const double *b,
                const int32_t *Ap, const int32_t *Ai, const int32_t *epos,
                const int32_t *parent, const int32_t *Lp,
                const int32_t *ptr, const int32_t *nbr, const int32_t *eid,
                const double *pg, const double *pl, const double *invcap,
                double trip, int max_rounds, int k, int64_t m, const int32_t *sets,
                double *shed, int32_t *tripped, int32_t *rounds, int32_t *islands,
                double *load1, double *flows, int nthreads) {
    sys_t s = {n, E, frm, to, b, Ap, Ai, epos, parent, Lp, {ptr, nbr, eid}};
    double total = 0.0;
    for (int v = 0; v < n; v++) total += pl[v];
#pragma omp parallel num_threads(nthreads_or_one(nthreads))
    {
        work_t w = work_new(&s);
#pragma omp for schedule(dynamic, 64)
        for (int64_t q = 0; q < m; q++) {
            memset(w.off, 0, (size_t)E);
            for (int a = 0; a < k; a++) w.off[sets[q * k + a]] = 1;
            memcpy(w.pg, pg, (size_t)n * sizeof(double));
            memcpy(w.pl, pl, (size_t)n * sizeof(double));
            int trips = 0, r = 0, nc = 0, more = 1;
            load1[q] = 0.0;
            while (more && r < max_rounds) {
                r++; more = 0;
                nc = label_components(n, s.g, w.off, w.comp, w.stack);
                if (nc > 1) {
                    for (int c = 0; c < nc; c++) w.cg[c] = w.cl[c] = 0.0;
                    for (int v = 0; v < n; v++) {
                        w.cg[w.comp[v]] += w.pg[v]; w.cl[w.comp[v]] += w.pl[v];
                    }
                    for (int v = 0; v < n; v++) {
                        double G = w.cg[w.comp[v]], L = w.cl[w.comp[v]];
                        if (G > L) w.pg[v] *= L / G; else if (L > G) w.pl[v] *= G / L;
                    }
                }
                for (int v = 0; v < n; v++) w.x[v] = w.pg[v] - w.pl[v];
                refactor_solve(&s, &w, nc);
                double mx = 0.0;
                for (int e = 0; e < E; e++) {
                    double fl = w.off[e] ? 0.0 : b[e] * (w.x[frm[e]] - w.x[to[e]]);
                    double u = fabs(fl) * invcap[e];
                    if (flows && r == 1) flows[(size_t)q * E + e] = fl;
                    if (u > mx) mx = u;
                    if (u > trip) { w.off[e] = 1; trips++; more = 1; }
                }
                if (r == 1) load1[q] = mx;
            }
            double served = 0.0;
            for (int v = 0; v < n; v++) served += w.pl[v];
            shed[q] = 1.0 - served / total;
            tripped[q] = trips; rounds[q] = r; islands[q] = nc;
        }
        work_free(&w);
    }
}
