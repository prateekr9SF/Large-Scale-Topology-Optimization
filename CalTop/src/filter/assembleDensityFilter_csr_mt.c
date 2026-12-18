/* CalFilt: disk-backed CSR density filter assembly.
 * Zero-based CSR columns and row pointers. Requires CalculiX.h and pthreads.
 *
 * Neighbour search
 * ----------------
 * Uniform cell grid on the element centroids (cell edge h >= R).
 *   Two centroids closer than R are always in the same or adjacent cells, so
 *   each element only examines the 3x3x3 block of cells around it. Only
 *   occupied cells are stored (elements sorted by packed cell key, cells found
 *   by binary search), so memory is O(ne) for any domain shape.
 *   Each row's neighbours are sorted by column before the weights are summed
 *   and written, so row_ptr/col_idx/dval/dsum/dnnz are byte-identical to the
 *   previous O(ne^2) all-pairs search.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <string.h>
#include "CalculiX.h"
#ifdef PROFILING_ON
#include <TAU.h>
#endif

#define PROGRESS_WIDTH 40
#define PROGRESS_INTERVAL 100

/* Cell coordinates are packed into one 64-bit key, 21 bits per axis. */
#define GRID_BITS 21
#define GRID_MAXC ((int64_t)((1 << GRID_BITS) - 1))

static pthread_mutex_t progress_mutex = PTHREAD_MUTEX_INITIALIZER;

typedef struct {
    double h, xmin, ymin, zmin;
    int64_t ncell;          /* number of occupied cells */
    uint64_t *cellKey;      /* sorted unique cell keys            [ncell]   */
    int64_t *cellStart;     /* first sorted element of each cell  [ncell+1] */
    int *idx;               /* element index, sorted by (cell, index)       */
    double *xyz;            /* centroids in the same sorted order [3*m]     */
} CellGrid;

typedef struct {
    int id, ne, begin, end, excludePassive;
    const int *passive;
    const double *centroid;
    double radius;
    ITG maxNeighbors;
    ITG *counts;
    double *sums;
    int failed;
    const CellGrid *grid;
} CSRWorker;

typedef struct { int64_t col; double w; } Neighbour;

/* ------------------------------------------------------------------------- */
/* cell grid                                                                  */
/* ------------------------------------------------------------------------- */
static inline int64_t cell_coord(double x, double xmin, double h)
{
    double c = floor((x - xmin) / h);
    if (c < 0.0) return 0;
    if (c > (double)GRID_MAXC) return GRID_MAXC;
    return (int64_t)c;
}

static inline uint64_t cell_key(int64_t cx, int64_t cy, int64_t cz)
{
    return ((uint64_t)cx << (2 * GRID_BITS)) | ((uint64_t)cy << GRID_BITS) | (uint64_t)cz;
}

typedef struct { uint64_t key; int idx; } KeyIdx;

static int cmp_keyidx(const void *pa, const void *pb)
{
    const KeyIdx *a = (const KeyIdx *)pa, *b = (const KeyIdx *)pb;
    if (a->key != b->key) return a->key < b->key ? -1 : 1;
    return (a->idx > b->idx) - (a->idx < b->idx);
}

static int cmp_neighbour(const void *pa, const void *pb)
{
    const Neighbour *a = (const Neighbour *)pa, *b = (const Neighbour *)pb;
    return (a->col > b->col) - (a->col < b->col);
}

/* Build the grid from the elements that may appear as neighbours. */
static void grid_build(CellGrid *g, const double *centroid, int n, double radius,
                       const int *passive, int excludePassive)
{
    memset(g, 0, sizeof *g);
    double lo[3] = { INFINITY,  INFINITY,  INFINITY};
    double hi[3] = {-INFINITY, -INFINITY, -INFINITY};
    int64_t m = 0;
    for (int i = 0; i < n; ++i) {
        if (excludePassive && passive[i]) continue;
        for (int d = 0; d < 3; ++d) {
            double v = centroid[3*(size_t)i + d];
            if (v < lo[d]) lo[d] = v;
            if (v > hi[d]) hi[d] = v;
        }
        ++m;
    }
    /* Cell edge slightly larger than R: guarantees that points closer than R
     * differ by at most one cell per axis despite rounding in floor().
     * Enlarge further if an axis would need more than 2^21 cells (still exact,
     * only more candidates per element). */
    double h = radius * (1.0 + 1e-6);
    for (int d = 0; d < 3; ++d) {
        if (m > 0) {
            double need = (hi[d] - lo[d]) / (double)(GRID_MAXC - 1);
            if (need > h) h = need;
        }
    }
    g->h = h;
    g->xmin = (m > 0) ? lo[0] : 0.0;
    g->ymin = (m > 0) ? lo[1] : 0.0;
    g->zmin = (m > 0) ? lo[2] : 0.0;

    KeyIdx *ki = malloc((size_t)(m > 0 ? m : 1) * sizeof *ki);
    g->idx = malloc((size_t)(m > 0 ? m : 1) * sizeof *g->idx);
    g->xyz = malloc((size_t)(m > 0 ? m : 1) * 3 * sizeof *g->xyz);
    if (!ki || !g->idx || !g->xyz) { perror("grid allocation"); exit(EXIT_FAILURE); }

    int64_t k = 0;
    for (int i = 0; i < n; ++i) {
        if (excludePassive && passive[i]) continue;
        const double *c = &centroid[3*(size_t)i];
        ki[k].key = cell_key(cell_coord(c[0], g->xmin, h),
                             cell_coord(c[1], g->ymin, h),
                             cell_coord(c[2], g->zmin, h));
        ki[k].idx = i;
        ++k;
    }
    qsort(ki, (size_t)m, sizeof *ki, cmp_keyidx);

    int64_t nc = 0;
    for (int64_t e = 0; e < m; ++e)
        if (e == 0 || ki[e].key != ki[e-1].key) ++nc;
    g->ncell = nc;
    g->cellKey = malloc((size_t)(nc > 0 ? nc : 1) * sizeof *g->cellKey);
    g->cellStart = malloc((size_t)(nc + 1) * sizeof *g->cellStart);
    if (!g->cellKey || !g->cellStart) { perror("grid allocation"); exit(EXIT_FAILURE); }

    int64_t c = -1;
    for (int64_t e = 0; e < m; ++e) {
        if (e == 0 || ki[e].key != ki[e-1].key) {
            ++c;
            g->cellKey[c] = ki[e].key;
            g->cellStart[c] = e;
        }
        int j = ki[e].idx;
        g->idx[e] = j;
        g->xyz[3*e]   = centroid[3*(size_t)j];
        g->xyz[3*e+1] = centroid[3*(size_t)j+1];
        g->xyz[3*e+2] = centroid[3*(size_t)j+2];
    }
    g->cellStart[nc] = m;
    free(ki);

    printf("CSR filter grid: cell edge %.6g (R=%.6g), %" PRId64 " occupied cells, "
           "%.1f elements/cell\n", h, radius, nc, nc ? (double)m / (double)nc : 0.0);
    fflush(stdout);
}

static void grid_free(CellGrid *g)
{
    free(g->cellKey); free(g->cellStart); free(g->idx); free(g->xyz);
    memset(g, 0, sizeof *g);
}

/* first cell with key >= k */
static inline int64_t lower_bound_key(const CellGrid *g, uint64_t k)
{
    int64_t lo = 0, hi = g->ncell;
    while (lo < hi) {
        int64_t mid = lo + (hi - lo) / 2;
        if (g->cellKey[mid] < k) lo = mid + 1; else hi = mid;
    }
    return lo;
}

/* ------------------------------------------------------------------------- */
/* progress + shard helpers (unchanged)                                       */
/* ------------------------------------------------------------------------- */
static int copy_shard(FILE *out, const char *name)
{
    unsigned char buffer[1 << 20];
    FILE *in = fopen(name, "rb");
    if (!in) { perror(name); return -1; }
    size_t n;

    while ((n = fread(buffer, 1, sizeof buffer, in)) != 0)
    {
        if (fwrite(buffer, 1, n, out) != n) { perror("write merged CSR"); fclose(in); return -1; }
    }

    if (ferror(in)) { perror("read CSR shard"); fclose(in); return -1; }
    if (fclose(in) != 0) return -1;

    /* Shards are removed only after final CSR output files close successfully. */
    return 0;
}

static void print_csr_progress(int thread_id, int done, int total)
{
    if (total <= 0) return;

    double percent = 100.0 * (double)done / (double)total;
    int filled = (int)(PROGRESS_WIDTH * percent / 100.0);

    pthread_mutex_lock(&progress_mutex);

    fprintf(stderr, "\033[%d;1H\033[2KThread %2d [",
        thread_id + 1, thread_id);

    for (int k = 0; k < PROGRESS_WIDTH; ++k)
        fputc(k < filled ? '#' : ' ', stderr);

    fprintf(stderr, "] %6.2f%% (%d/%d)",
            percent, done, total);

    if (done == total)
        fprintf(stderr, " - completed\n");

    fflush(stderr);

    pthread_mutex_unlock(&progress_mutex);
}

/* ------------------------------------------------------------------------- */
/* worker                                                                     */
/* ------------------------------------------------------------------------- */
static void *csr_worker(void *p)
{
    CSRWorker *a = (CSRWorker *)p;

#ifdef PROFILING_ON
    TAU_REGISTER_THREAD();
    TAU_PROFILE_TIMER(timer_filter_thread, "densityFilter_eval_CSR", "", TAU_USER);
    TAU_PROFILE_START(timer_filter_thread);
#endif

    /* per-row neighbour buffer (grows as needed) */
    size_t cap = 256;
    Neighbour *nb = malloc(cap * sizeof *nb);
    int64_t *rowcol = malloc(cap * sizeof *rowcol);
    double *rowval = malloc(cap * sizeof *rowval);

    char colname[80], valname[80];
    snprintf(colname, sizeof colname, "csr_col_%d.tmp", a->id);
    snprintf(valname, sizeof valname, "csr_val_%d.tmp", a->id);
    FILE *fc = fopen(colname, "wb"), *fv = fopen(valname, "wb");
    if (!nb || !rowcol || !rowval) { perror("CSR row buffer"); a->failed = 1; goto done; }
    if (!fc || !fv) { perror("open CSR shard"); a->failed = 1; goto done; }
    const double r2 = a->radius * a->radius;
    for (int i = a->begin; i < a->end; ++i) {
        int64_t count = 0;
        double sum = 0.0;
        if (a->excludePassive && a->passive[i]) {
            int64_t j = i;
            double w = 1.0;
            if (fwrite(&j, sizeof j, 1, fc) != 1 || fwrite(&w, sizeof w, 1, fv) != 1) { a->failed = 1; break; }
            count = 1;
            sum = 1.0;
        }
        else
        {
            /* grid search: 3x3x3 cells around element i */
            const CellGrid *g = a->grid;
            const double xi = a->centroid[3*(size_t)i];
            const double yi = a->centroid[3*(size_t)i+1];
            const double zi = a->centroid[3*(size_t)i+2];
            const int64_t cx = cell_coord(xi, g->xmin, g->h);
            const int64_t cy = cell_coord(yi, g->ymin, g->h);
            const int64_t cz = cell_coord(zi, g->zmin, g->h);
            const int64_t zlo = cz > 0 ? cz - 1 : 0;
            const int64_t zhi = cz < GRID_MAXC ? cz + 1 : GRID_MAXC;
            size_t k = 0;

            for (int64_t ax = cx - 1; ax <= cx + 1; ++ax) {
                if (ax < 0 || ax > GRID_MAXC) continue;
                for (int64_t ay = cy - 1; ay <= cy + 1; ++ay) {
                    if (ay < 0 || ay > GRID_MAXC) continue;
                    /* the three z-cells of this column are consecutive keys */
                    const uint64_t klo = cell_key(ax, ay, zlo);
                    const uint64_t khi = cell_key(ax, ay, zhi);
                    for (int64_t c = lower_bound_key(g, klo);
                         c < g->ncell && g->cellKey[c] <= khi; ++c) {
                        for (int64_t e = g->cellStart[c]; e < g->cellStart[c+1]; ++e) {
                            /* identical arithmetic to the original loop */
                            double dx = xi - g->xyz[3*e];
                            double dy = yi - g->xyz[3*e+1];
                            double dz = zi - g->xyz[3*e+2];
                            double dist2 = dx*dx + dy*dy + dz*dz;
                            if (dist2 > r2) continue;
                            double w = a->radius - sqrt(dist2);
                            if (w <= 0.0) continue;
                            if (k == cap) {
                                cap *= 2;
                                Neighbour *t1 = realloc(nb, cap * sizeof *nb);
                                int64_t *t2 = realloc(rowcol, cap * sizeof *rowcol);
                                double *t3 = realloc(rowval, cap * sizeof *rowval);
                                if (!t1 || !t2 || !t3) { perror("CSR row buffer"); exit(EXIT_FAILURE); }
                                nb = t1; rowcol = t2; rowval = t3;
                            }
                            nb[k].col = g->idx[e];
                            nb[k].w = w;
                            ++k;
                        }
                    }
                }
            }
            /* ascending column order = order of the original search; it fixes
             * both col_idx order and the floating-point summation order */
            if (k > 1) {
                if (k <= 32) {          /* insertion sort for short rows */
                    for (size_t s = 1; s < k; ++s) {
                        Neighbour v = nb[s];
                        size_t t = s;
                        while (t > 0 && nb[t-1].col > v.col) { nb[t] = nb[t-1]; --t; }
                        nb[t] = v;
                    }
                } else {
                    qsort(nb, k, sizeof *nb, cmp_neighbour);
                }
            }
            for (size_t s = 0; s < k; ++s) {
                rowcol[s] = nb[s].col;
                rowval[s] = nb[s].w;
                sum += nb[s].w;
            }
            count = (int64_t)k;
            if (count <= a->maxNeighbors && k > 0) {
                if (fwrite(rowcol, sizeof *rowcol, k, fc) != k ||
                    fwrite(rowval, sizeof *rowval, k, fv) != k) { a->failed = 1; break; }
            }
        }

        if (count > a->maxNeighbors || count > INT_MAX)
        {
            fprintf(stderr, "CSR row %d has %" PRId64 " neighbors; fnnzassumed=%lld\n", i+1, count, (long long)a->maxNeighbors);
            a->failed = 1; break;
        }
        a->counts[i] = (ITG)count;
        a->sums[i] = sum;

        int completed = i - a->begin + 1;
        int total = a->end - a->begin;

        if (completed % PROGRESS_INTERVAL == 0 ||completed == total)
        {
            print_csr_progress(a->id, completed, total);
        }

    }
done:
    if (fc && fclose(fc) != 0) a->failed = 1;
    if (fv && fclose(fv) != 0) a->failed = 1;
    free(nb); free(rowcol); free(rowval);
#ifdef PROFILING_ON
    TAU_PROFILE_STOP(timer_filter_thread);
#endif
    return NULL;
}

void densityfilterFast_bin_mt_csr(double *co, ITG *nk, ITG **konp, ITG **ipkonp, char **lakonp,
                              ITG *ne, double *ttime, double *timepar, ITG *mortar,
                              double *rmin, ITG *filternnz, ITG *filternnzElems,
                              ITG itertop, ITG *fnnzassumed,
                              int *passiveIDs, int numPassive, int excludePassive) {
    (void)itertop;
    if (*ne <= 0 || *rmin <= 0 || *fnnzassumed <= 0) {
        fprintf(stderr, "Invalid CSR assembly parameters\n"); exit(EXIT_FAILURE);
    }
    const int n = (int)*ne;
    if ((ITG)n != *ne) { fprintf(stderr, "Element count exceeds int range\n"); exit(EXIT_FAILURE); }
    int nt = 1;
    const char *env = getenv("OMP_NUM_THREADS");
    if (env) nt = atoi(env);
    if (nt < 1) nt = 1;
    if (nt > n) nt = n;
    int *passive = calloc((size_t)n, sizeof *passive);
    double *centroid = NULL;
    double *sums = calloc((size_t)n, sizeof *sums);
    int64_t *rowptr = malloc(((size_t)n + 1) * sizeof *rowptr);
    pthread_t *threads = calloc((size_t)nt, sizeof *threads);
    CSRWorker *args = calloc((size_t)nt, sizeof *args);
    if (!passive || !sums || !rowptr || !threads || !args) { perror("CSR allocation"); exit(EXIT_FAILURE); }
    for (int p = 0; p < numPassive; ++p) {
        int id = passiveIDs[p] - 1;
        if (id >= 0 && id < n) passive[id] = 1;
    }

    ITG ne0 = *ne;
    double time = timepar[1];
    NNEW(centroid, double, 3 * (size_t)n);
    mafillsmmain_filter(co, nk, *konp, *ipkonp, *lakonp, ne, ttime, &time, mortar, &ne0, centroid);

    /* neighbour search structure */
    CellGrid grid;
    grid_build(&grid, centroid, n, *rmin, passive, excludePassive);

    fprintf(stderr, "\033[2J\033[H");

    for (int t = 0; t < nt; ++t)
        fprintf(stderr, "\n");

    fflush(stderr);

    int started = 0;
    for (int t = 0; t < nt; ++t) {
        args[t] = (CSRWorker){ .id=t, .ne=n, .begin=(int)((int64_t)n*t/nt),
            .end=(int)((int64_t)n*(t+1)/nt), .excludePassive=excludePassive,
            .passive=passive, .centroid=centroid, .radius=*rmin,
            .maxNeighbors=*fnnzassumed, .counts=filternnzElems, .sums=sums,
            .grid = &grid };
        if (pthread_create(&threads[t], NULL, csr_worker, &args[t]) != 0) {
            fprintf(stderr, "pthread_create failed\n");
            for (int j = 0; j < started; ++j) pthread_join(threads[j], NULL);
            exit(EXIT_FAILURE);
        }
        ++started;
    }
    int failed = 0;
    for (int t = 0; t < started; ++t) {
        pthread_join(threads[t], NULL);
        failed |= args[t].failed;
    }
    fprintf(stderr, "\033[%d;1H\n", nt + 2);
    fflush(stderr);
    grid_free(&grid);

    if (failed) { fprintf(stderr, "CSR assembly failed; shards retained for diagnosis\n"); exit(EXIT_FAILURE); }
    rowptr[0] = 0;
    for (int i = 0; i < n; ++i) {
        if ((int64_t)filternnzElems[i] > INT64_MAX - rowptr[i]) {
            fprintf(stderr, "CSR nnz overflow\n"); exit(EXIT_FAILURE);
        }
        rowptr[i+1] = rowptr[i] + (int64_t)filternnzElems[i];
    }
    /* The CSR files, not the legacy ITG output, are authoritative for nnz.
     * Never narrow a value that exceeds the current ITG range.
     * CSR consumers must read row_ptr[ne] and must not use filternnz as nnz.
     */
    if (sizeof(ITG) == 4 && rowptr[n] > INT32_MAX) {
        *filternnz = (ITG)0;  /* Sentinel: nnz must be read from row_ptr.bin. */
        fprintf(stderr,
                "CSR nnz=%" PRId64 " exceeds 32-bit ITG; "
                "legacy filternnz set to 0 (CSR readers use row_ptr.bin)\n",
                rowptr[n]);
    } else {
        *filternnz = (ITG)rowptr[n];
    }
    FILE *fr = fopen("row_ptr.bin", "wb");
    FILE *fc = fopen("col_idx.bin", "wb");
    FILE *fv = fopen("dval.bin", "wb");
    FILE *fs = fopen("dsum.bin", "wb");
    FILE *fn = fopen("dnnz.bin", "wb");
    if (!fr || !fc || !fv || !fs || !fn) { perror("open CSR output"); exit(EXIT_FAILURE); }
    if (fwrite(rowptr, sizeof *rowptr, (size_t)n+1, fr) != (size_t)n+1 ||
        fwrite(sums, sizeof *sums, (size_t)n, fs) != (size_t)n) {
        perror("write CSR metadata"); exit(EXIT_FAILURE);
    }
    /* Preserve the original dnnz.bin 32-bit integer layout. */
    for (int i = 0; i < n; ++i) {
        int32_t count = (int32_t)filternnzElems[i];
        if (fwrite(&count, sizeof count, 1, fn) != 1) { perror("write dnnz.bin"); exit(EXIT_FAILURE); }
    }
    for (int t = 0; t < nt; ++t) {
        char name[80];
        snprintf(name, sizeof name, "csr_col_%d.tmp", t);
        if (copy_shard(fc, name)) exit(EXIT_FAILURE);
        snprintf(name, sizeof name, "csr_val_%d.tmp", t);
        if (copy_shard(fv, name)) exit(EXIT_FAILURE);
    }
    int close_error = 0;
    close_error |= fclose(fr); close_error |= fclose(fc); close_error |= fclose(fv);
    close_error |= fclose(fs); close_error |= fclose(fn);
    if (close_error) {
        perror("close CSR output"); exit(EXIT_FAILURE);
    }
    /* Final output files have been closed successfully; remove temporary shards. */
    for (int t = 0; t < nt; ++t) {
        char name[80];
        snprintf(name, sizeof name, "csr_col_%d.tmp", t);
        if (remove(name) != 0) perror("remove CSR column shard");
        snprintf(name, sizeof name, "csr_val_%d.tmp", t);
        if (remove(name) != 0) perror("remove CSR value shard");
    }
    printf("CSR filter assembled: ne=%d nnz=%" PRId64 " threads=%d\n", n, rowptr[n], nt);
    printf("Files: row_ptr.bin col_idx.bin dval.bin dsum.bin dnnz.bin\n");
    free(passive); free(sums); free(rowptr); free(threads); free(args);
    SFREE(centroid);
}
