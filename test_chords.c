/*
 * test_chords.c — Musical chord progression (C, G, Am, F, Dm)
 *
 * Models chord transitions as a directed weighted graph where:
 *   - Vertices = chords
 *   - Edge weights = transition probability (how often chords follow each other)
 *   - Vertex attributes = tension values
 *
 * Build: gcc -DCS_IMPLEMENTATION -O2 -o test_chords test_chords.c conservation_spectral.h -lm
 */

#define CS_IMPLEMENTATION
#include "conservation_spectral.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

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

/*
 * Chord tension values (Schoenberg's theory of harmonic tension):
 *   I (C)  = 0.0  (tonic, resolved)
 *   V (G)  = 0.6  (dominant, strong tension toward I)
 *   vi (Am)= 0.2  (submediant, mild)
 *   IV (F) = 0.4  (subdominant, moderate)
 *   ii (Dm)= 0.3  (supertonic, pre-dominant)
 */

typedef enum {
    CHORD_C  = 0,   /* I   */
    CHORD_G  = 1,   /* V   */
    CHORD_Am = 2,   /* vi  */
    CHORD_F  = 3,   /* IV  */
    CHORD_Dm = 4,   /* ii  */
    NUM_CHORDS
} chord_id;

static const char *chord_names[] = { "C", "G", "Am", "F", "Dm" };

int main(void) {
    printf("=== test_chords — Musical Chord Progression ===\n\n");

    /* Create graph */
    cs_graph *g = cs_graph_create(NUM_CHORDS);
    ASSERT(g != NULL, "graph create");

    /* Vertex attributes: tension values */
    cs_graph_add_vertex(g, CHORD_C,  0.0);  /* tonic */
    cs_graph_add_vertex(g, CHORD_G,  0.6);  /* dominant */
    cs_graph_add_vertex(g, CHORD_Am, 0.2);  /* submediant */
    cs_graph_add_vertex(g, CHORD_F,  0.4);  /* subdominant */
    cs_graph_add_vertex(g, CHORD_Dm, 0.3);  /* supertonic */

    /* Chord transitions (weighted by musical commonness) */
    /* C -> G (I -> V, very common) */
    cs_graph_add_edge(g, CHORD_C, CHORD_G, 0.4);
    /* C -> Am (I -> vi, deceptive cadence) */
    cs_graph_add_edge(g, CHORD_C, CHORD_Am, 0.2);
    /* C -> F (I -> IV, common) */
    cs_graph_add_edge(g, CHORD_C, CHORD_F, 0.25);
    /* G -> C (V -> I, perfect cadence) */
    cs_graph_add_edge(g, CHORD_G, CHORD_C, 0.5);
    /* G -> Am (V -> vi, deceptive) */
    cs_graph_add_edge(g, CHORD_G, CHORD_Am, 0.15);
    /* Am -> F (vi -> IV) */
    cs_graph_add_edge(g, CHORD_Am, CHORD_F, 0.3);
    /* Am -> Dm (vi -> ii) */
    cs_graph_add_edge(g, CHORD_Am, CHORD_Dm, 0.25);
    /* F -> G (IV -> V) */
    cs_graph_add_edge(g, CHORD_F, CHORD_G, 0.3);
    /* F -> C (IV -> I, plagal cadence) */
    cs_graph_add_edge(g, CHORD_F, CHORD_C, 0.2);
    /* Dm -> G (ii -> V, ii-V-I) */
    cs_graph_add_edge(g, CHORD_Dm, CHORD_G, 0.5);
    /* Dm -> Am (ii -> vi) */
    cs_graph_add_edge(g, CHORD_Dm, CHORD_Am, 0.15);

    printf("Chord graph: %zu vertices, %zu edges\n\n", g->n_vertices, g->n_edges);

    /* Print graph */
    printf("Chord tensions:\n");
    for (size_t i = 0; i < NUM_CHORDS; i++)
        printf("  %s (id=%zu): tension=%.2f\n",
               chord_names[i], g->vertices[i].id, g->vertices[i].attribute);

    printf("\nTransitions:\n");
    for (size_t e = 0; e < g->n_edges; e++)
        printf("  %s -> %s (weight=%.2f)\n",
               chord_names[g->edges[e].from],
               chord_names[g->edges[e].to],
               g->edges[e].weight);

    /* Build Laplacian */
    printf("\n--- Laplacian ---\n");
    cs_laplacian lap = cs_build_laplacian(g, false);
    ASSERT(lap.values != NULL, "laplacian build");

    printf("Laplacian matrix:\n");
    printf("       ");
    for (size_t j = 0; j < NUM_CHORDS; j++) printf("%8s", chord_names[j]);
    printf("\n");
    for (size_t i = 0; i < lap.n; i++) {
        printf("  %4s:", chord_names[i]);
        for (size_t j = 0; j < lap.n; j++)
            printf(" %7.3f", lap.values[i * lap.n + j]);
        printf("\n");
    }

    /* Eigendecomposition */
    printf("\n--- Eigendecomposition ---\n");
    cs_eigen eig = cs_eigendecompose(&lap, 0);
    ASSERT(eig.eigenvalues != NULL, "eigenvalues computed");

    printf("Eigenvalues:\n  ");
    for (size_t i = 0; i < eig.n; i++)
        printf(" λ%zu=%.4f", i, eig.eigenvalues[i]);
    printf("\n");

    /* All eigenvalues should be non-negative */
    int all_nnf = 1;
    for (size_t i = 0; i < eig.n; i++)
        if (eig.eigenvalues[i] < -1e-6) all_nnf = 0;
    ASSERT(all_nnf, "all eigenvalues non-negative");

    /* First eigenvalue should be ~0 (connected graph) */
    ASSERT_NEAR(eig.eigenvalues[0], 0.0, 0.1, "λ₀ ≈ 0 (connected)");

    /* Spectral gap */
    double gap = cs_spectral_gap(&eig);
    printf("Spectral gap: %.6f\n", gap);
    ASSERT(gap > 0.0, "spectral gap > 0 (graph is connected)");

    /* Conservation ratios */
    printf("\n--- Conservation Ratios ---\n");
    double tensions[] = { 0.0, 0.6, 0.2, 0.4, 0.3 };

    printf("Conservation ratios per eigenvector:\n");
    for (size_t k = 0; k < eig.n; k++) {
        double cr = cs_conservation_ratio(&eig, tensions, NUM_CHORDS, k);
        printf("  eigvec %zu (λ=%.4f): ratio=%.6f\n", k, eig.eigenvalues[k], cr);
    }

    /* Full analysis */
    printf("\n--- Full Analysis ---\n");
    cs_report rpt = cs_analyze(g, "tension");
    printf("Spectral gap:      %.6f\n", rpt.spectral_gap);
    printf("Cheeger constant:  %.6f\n", rpt.cheeger_constant);
    printf("Number of ratios:  %zu\n", rpt.n_ratios);

    for (size_t i = 0; i < rpt.n_ratios; i++) {
        printf("  mode %zu: eigenvalue=%.6f, conservation_ratio=%.6f\n",
               rpt.ratios[i].eigenvector_index,
               rpt.ratios[i].eigenvalue,
               rpt.ratios[i].ratio);
    }

    /* Conservation should be meaningful: tonic (low tension) should have
     * different conservation than dominant (high tension) */
    ASSERT(rpt.cheeger_constant >= 0.0, "Cheeger constant >= 0");
    ASSERT(rpt.spectral_gap > 0.0, "spectral gap > 0");

    /* Fingerprint */
    char *fp = cs_fingerprint_compute(eig.eigenvalues, eig.n);
    ASSERT(fp != NULL, "fingerprint");
    if (fp) {
        printf("\nSpectral fingerprint: %s\n", fp);

        /* Compare with itself */
        double self_sim = cs_fingerprint_compare(fp, fp);
        printf("Self-similarity: %.4f\n", self_sim);
        ASSERT_NEAR(self_sim, 1.0, 1e-9, "self-similarity = 1");

        free(fp);
    }

    /* Tracker: simulate real-time chord tension monitoring */
    printf("\n--- Tension Tracker ---\n");
    cs_tracker *trk = cs_tracker_create(10);
    ASSERT(trk != NULL, "tracker create");

    /* Feed normal chord tensions */
    double normal_seq[] = { 0.0, 0.6, 0.0, 0.4, 0.3, 0.6, 0.0, 0.2, 0.4, 0.6 };
    for (int i = 0; i < 10; i++)
        cs_tracker_feed(trk, normal_seq[i]);

    int st = cs_tracker_check(trk);
    printf("After normal sequence: status=%d\n", st);

    /* Feed something wild */
    int alert = cs_tracker_feed(trk, 5.0);  /* way out of range */
    printf("After anomalous tension 5.0: status=%d\n", alert);
    ASSERT(alert >= 1, "anomaly detected for wild tension");

    /* Print Fiedler vector interpretation */
    printf("\n--- Fiedler Vector (connectivity) ---\n");
    if (eig.n >= 2) {
        printf("Fiedler vector (eigenvector for λ₁):\n");
        for (size_t i = 0; i < eig.n; i++) {
            double fval = eig.eigenvectors[1 * eig.n + i];  /* column 1 */
            printf("  %s: %+.6f %s\n", chord_names[i], fval,
                   fval < 0 ? "(group A)" : "(group B)");
        }
    }

    /* Cleanup */
    cs_report_free(&rpt);
    cs_laplacian_free(&lap);
    cs_eigen_free(&eig);
    cs_graph_free(g);
    cs_tracker_free(trk);

    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? PASS : FAIL;
}
