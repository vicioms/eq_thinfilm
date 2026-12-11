# eq_thinfilm

Domain-wall depinning in thin films: analysis of MOKE experiments, simulations and theory.

## Experiments (notebooks at the top level)

The input is `data/file_field<h>.csv` for fields h = 0.13–0.16 (switching-time maps of a growing bubble).

- `NB1_generate_clusters`, `NB2_plot_clusters`: avalanche clusters and their statistics.
- `NB3_generate_interface`, `NB4_plot_interface`: interfaces of the growing domain and their structure factor S(q).
- `NB5`–`NB9`: anisotropy, perimeter vs radius, arc widths, four-point susceptibility χ₄.

Intermediate results go to `clusters_data/` and `interface_data/` (git-ignored); figures go to `plots/`.

## Subprojects

- [`bubble_sim/`](bubble_sim): 2D Ginzburg–Landau simulations of bubbles and flat walls with dislocation (anisotropic) disorder, CPU and GPU, with the cluster scripts and the notes in `bubble_sim/notes/`.
- [`bubble_theory/`](bubble_theory): analytic theory of bubble depinning (interface projection of φ⁴, functional RG).
- [`inertia/`](inertia): depinning of an elastic line with mass.
- [`complexity/`](complexity): quenched complexity (number of equilibria) of a driven elastic line.

Each folder has its own README.

## Requirements

Python 3 with numpy, scipy, matplotlib, numba, scikit-image, networkx and pandas; numba-cuda for the GPU runs.
