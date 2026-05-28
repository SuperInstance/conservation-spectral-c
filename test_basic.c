/*
 * test_basic.c — Basic test: 5-node graph, Laplacian, eigenvalues
 *
 * Build: gcc -DCS_IMPLEMENTATION -O2 -o test_basic test_basic.c conservation_spectral.h -lm
 */

#define CS_IMPLEMENTATION
#include "conservation_spectral.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define TOLERANCE 1e-6
#define PASS 0
#define FAIL 1

static int test_count = 0;
static int pass_count = 0;

#define ASSERT(cond, msg) do { \
    test_count++; \
    if (cond) { pass_count++; } \
    else { printf("  FAIL: %s\n", msg); } \
} while(0)

#define ASSERT_NEAR(a, b, tol, msg) do { \
    test_count++; \
    if (fabs((a) - (b)) < (tol)) { pass_count++; } \
    else { printf("  FAIL: %s (got %f, expected %f)\n", msg, (double)(a), (double)(b)); } \
} while(0)

int main(void) {
    printf("=== test_basic ===\n\n");

    /* Create a 5-node path graph: 0-1-2-3-4 */
    printf("Creating 5-node path graph...\n");
    cs_graph *g = cs_graph_create(5);
    ASSERT(g != NULL, "graph create");

    for (size_t i = 0; i < 5; i++)
        cs_graph_add_vertex(g, i, (double)i * 1.5);

    cs_graph_add_edge(g, 0, 1, 1.0);
    cs_graph_add_edge(g, 1, 2, 1.0);
    cs_graph_add_edge(g, 2, 3, 1.0);
    cs_graph_add_edge(g, 3, 4, 1.0);

    ASSERT(g->n_vertices == 5, "vertex count");
    ASSERT(g->n_edges == 4, "edge count");

    /* Build Laplacian */
    printf("Building Laplacian...\n");
    cs_laplacian lap = cs_build_laplacian(g, false);
    ASSERT(lap.values != NULL, "laplacian alloc");
    ASSERT(lap.n == 5, "laplacian size");

    /* Verify Laplacian diagonal (degree) */
    ASSERT_NEAR(lap.values[0 * 5 + 0], 1.0, TOLERANCE, "deg(0) = 1");
    ASSERT_NEAR(lap.values[1 * 5 + 1], 2.0, TOLERANCE, "deg(1) = 2");
    ASSERT_NEAR(lap.values[2 * 5 + 2], 2.0, TOLERANCE, "deg(2) = 2");
    ASSERT_NEAR(lap.values[4 * 5 + 4], 1.0, TOLERANCE, "deg(4) = 1");

    /* Verify off-diagonal */
    ASSERT_NEAR(lap.values[0 * 5 + 1], -1.0, TOLERANCE, "L(0,1) = -1");
    ASSERT_NEAR(lap.values[1 * 5 + 0], -1.0, TOLERANCE, "L(1,0) = -1");
    ASSERT_NEAR(lap.values[0 * 5 + 4],  0.0, TOLERANCE, "L(0,4) = 0");

    /* Print Laplacian */
    printf("Laplacian matrix:\n");
    for (size_t i = 0; i < lap.n; i++) {
        printf("  [");
        for (size_t j = 0; j < lap.n; j++)
            printf(" %7.3f", lap.values[i * lap.n + j]);
        printf(" ]\n");
    }

    /* Eigendecompose */
    printf("\nEigendecomposition...\n");
    cs_eigen eig = cs_eigendecompose(&lap, 0);
    ASSERT(eig.eigenvalues != NULL, "eigen alloc");
    ASSERT(eig.eigenvectors != NULL, "eigenvec alloc");

    /* Print eigenvalues */
    printf("Eigenvalues (sorted ascending):\n  ");
    for (size_t i = 0; i < eig.n; i++)
        printf(" %.6f", eig.eigenvalues[i]);
    printf("\n");

    /* For a path graph P5, expected eigenvalues:
     * 2 - 2*cos(pi*k/5) for k=0..4
     * k=0: 0.0
     * k=1: 2 - 2*cos(pi/5) = 0.381966
     * k=2: 2 - 2*cos(2pi/5) = 1.381966
     * k=3: 2 - 2*cos(3pi/5) = 2.618034
     * k=4: 2 - 2*cos(4pi/5) = 3.618034
     */
    double expected[] = {
        0.0,
        2.0 - 2.0 * cos(M_PI / 5.0),
        2.0 - 2.0 * cos(2.0 * M_PI / 5.0),
        2.0 - 2.0 * cos(3.0 * M_PI / 5.0),
        2.0 - 2.0 * cos(4.0 * M_PI / 5.0)
    };

    printf("Expected eigenvalues:\n  ");
    for (int i = 0; i < 5; i++)
        printf(" %.6f", expected[i]);
    printf("\n");

    ASSERT_NEAR(eig.eigenvalues[0], expected[0], 0.05, "eigenvalue[0] ≈ 0 (trivial)");
    ASSERT(eig.eigenvalues[0] >= -1e-6, "eigenvalue[0] >= 0 (PSD)");

    /* Check all eigenvalues non-negative */
    int all_nonneg = 1;
    for (size_t i = 0; i < eig.n; i++)
        if (eig.eigenvalues[i] < -1e-6) all_nonneg = 0;
    ASSERT(all_nonneg, "all eigenvalues >= 0");

    /* Spectral gap */
    double gap = cs_spectral_gap(&eig);
    printf("\nSpectral gap: %.6f\n", gap);
    ASSERT(gap > 0.0, "spectral gap > 0");

    /* Conservation ratio */
    double attr[] = {0.0, 1.5, 3.0, 4.5, 6.0};
    double cr = cs_conservation_ratio(&eig, attr, 5, 1);
    printf("Conservation ratio (eigvec 1): %.6f\n", cr);
    ASSERT(cr >= 0.0, "conservation ratio >= 0");

    /* Full analysis */
    printf("\nFull analysis...\n");
    cs_report rpt = cs_analyze(g, "test_attr");
    printf("Spectral gap: %.6f\n", rpt.spectral_gap);
    printf("Cheeger constant: %.6f\n", rpt.cheeger_constant);
    printf("Conservation ratios:\n");
    for (size_t i = 0; i < rpt.n_ratios; i++)
        printf("  eigvec %zu: eigenvalue=%.6f ratio=%.6f\n",
               rpt.ratios[i].eigenvector_index,
               rpt.ratios[i].eigenvalue,
               rpt.ratios[i].ratio);

    /* Fingerprint */
    char *fp = cs_fingerprint_compute(eig.eigenvalues, eig.n);
    ASSERT(fp != NULL, "fingerprint compute");
    if (fp) {
        printf("\nFingerprint: %s\n", fp);
        double sim = cs_fingerprint_compare(fp, fp);
        ASSERT_NEAR(sim, 1.0, TOLERANCE, "self-similarity = 1.0");
        free(fp);
    }

    /* Tracker */
    printf("\nTracker test...\n");
    cs_tracker *trk = cs_tracker_create(5);
    ASSERT(trk != NULL, "tracker create");

    /* Fill with consistent values */
    for (int i = 0; i < 5; i++)
        cs_tracker_feed(trk, 10.0 + (double)(i % 3) * 0.1);
    int status = cs_tracker_feed(trk, 10.1);  /* normal */
    printf("  Feed normal: status=%d (expect 0)\n", status);

    status = cs_tracker_feed(trk, 100.0);  /* outlier */
    printf("  Feed outlier: status=%d (expect 2)\n", status);
    ASSERT(status >= 1, "outlier detected");

    /* Normalized Laplacian test */
    printf("\nNormalized Laplacian test...\n");
    cs_laplacian nlap = cs_build_laplacian(g, true);
    ASSERT(nlap.normalized == true, "normalized flag");
    printf("Normalized Laplacian:\n");
    for (size_t i = 0; i < nlap.n; i++) {
        printf("  [");
        for (size_t j = 0; j < nlap.n; j++)
            printf(" %7.3f", nlap.values[i * nlap.n + j]);
        printf(" ]\n");
    }

    /* Cleanup */
    cs_report_free(&rpt);
    cs_laplacian_free(&lap);
    cs_laplacian_free(&nlap);
    cs_eigen_free(&eig);
    cs_graph_free(g);
    cs_tracker_free(trk);

    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? PASS : FAIL;
}
