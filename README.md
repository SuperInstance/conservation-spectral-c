# conservation-spectral-c

Header-only C library for spectral graph analysis with conservation law detection. STB-style — drop the header into your project and go.

## Quick Start

In exactly **one** `.c` file:

```c
#define CS_IMPLEMENTATION
#include "conservation_spectral.h"
```

All other files just `#include "conservation_spectral.h"`.

Compile:
```bash
gcc -O2 -DCS_IMPLEMENTATION -o myapp myapp.c -lm
```

## Example

```c
#define CS_IMPLEMENTATION
#include "conservation_spectral.h"
#include <stdio.h>

int main(void) {
    /* Build a 5-vertex path graph: 0-1-2-3-4 */
    cs_graph *g = cs_graph_create(5);

    /* Set vertex attributes */
    for (size_t i = 0; i < 5; i++)
        cs_graph_add_vertex(g, i, (double)i * 2.0);

    /* Add edges */
    cs_graph_add_edge(g, 0, 1, 1.0);
    cs_graph_add_edge(g, 1, 2, 1.0);
    cs_graph_add_edge(g, 2, 3, 1.0);
    cs_graph_add_edge(g, 3, 4, 1.0);

    /* Full analysis in one call */
    cs_report rpt = cs_analyze(g, "my_attribute");

    printf("Spectral gap:     %.4f\n", rpt.spectral_gap);
    printf("Cheeger constant: %.4f\n", rpt.cheeger_constant);

    for (size_t i = 0; i < rpt.n_ratios; i++)
        printf("  mode %zu: λ=%.4f, conservation=%.4f\n",
               rpt.ratios[i].eigenvector_index,
               rpt.ratios[i].eigenvalue,
               rpt.ratios[i].ratio);

    cs_report_free(&rpt);
    cs_graph_free(g);
    return 0;
}
```

## API

### Graph

| Function | Description |
|---|---|
| `cs_graph_create(n)` | Create graph with `n` vertices |
| `cs_graph_free(g)` | Free graph |
| `cs_graph_add_vertex(g, id, attr)` | Set vertex id and scalar attribute |
| `cs_graph_add_edge(g, from, to, weight)` | Add weighted edge |

### Laplacian

| Function | Description |
|---|---|
| `cs_build_laplacian(g, normalized)` | Build Laplacian from graph |
| `cs_laplacian_free(l)` | Free Laplacian |

### Eigendecomposition

| Function | Description |
|---|---|
| `cs_eigendecompose(l, k)` | Compute `k` eigenvalues/vectors (0 = all) |
| `cs_eigen_free(e)` | Free decomposition |

### Analysis

| Function | Description |
|---|---|
| `cs_analyze(g, attr_name)` | Full pipeline: graph → report |
| `cs_conservation_ratio(eigen, attr, n, k)` | Conservation ratio for eigenvector `k` |
| `cs_spectral_gap(eigen)` | Largest eigenvalue gap |
| `cs_cheeger_constant(lap, fiedler)` | Cheeger constant from Fiedler vector |

### Tracker

| Function | Description |
|---|---|
| `cs_tracker_create(window_size)` | Create sliding-window tracker |
| `cs_tracker_free(t)` | Free tracker |
| `cs_tracker_feed(t, observation)` | Feed observation; returns 0=ok, 1=warning, 2=critical |
| `cs_tracker_check(t)` | Check current state |

### Fingerprint

| Function | Description |
|---|---|
| `cs_fingerprint_compute(eigenvalues, n)` | Hex fingerprint string (caller frees) |
| `cs_fingerprint_compare(fp1, fp2)` | Similarity score in [0, 1] |

## Building Tests

```bash
make test
```

Runs `test_basic` (5-node path graph, eigenvalue verification) and `test_chords` (musical chord progression with tension analysis).

## Design

- **Zero dependencies** — only `math.h` and `string.h`
- **STB pattern** — `#define CS_IMPLEMENTATION` in one translation unit
- **Power iteration + deflation** for eigendecomposition (no external libs)
- **Dense matrices** — suitable for graphs up to a few thousand nodes
- **Conservation spectral theory** — detects how well attributes are "conserved" across graph spectral modes

## License

MIT

Part of the [SuperInstance OpenConstruct](https://github.com/SuperInstance/OpenConstruct) ecosystem.
