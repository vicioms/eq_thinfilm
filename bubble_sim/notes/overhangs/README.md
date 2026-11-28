# Overhangs at depinning

Short note in the format of the phase-field wall note, extended to all flat-wall cases: isotropic (a = 0) and anisotropic (a = 1) edge, screw and 45-degree walls, at every Delta available.

Read [overhangs_note.pdf](overhangs_note.pdf).

- `measure.py`: u_o / W per case and size, arc-length spectra S_h(n) at Lx = 1024, their slopes and local exponents, from the saved contours (`runs/flat_*/walls.npz`) -> `overhang_statistics.json`.
- `arc_width.py`: width of arcs of length ell about their mean line and about a smooth cubic (spline with no interior knot), with the method of `../interface_roughness/make_bubble_arc_figure.py`, for every case at Lx = 1024 -> `arc_width_statistics.json`.
- `make_overhang_figures.py`: `fig1_force` (quenched force at Delta = 0.04 with the pinned contours, Lx = 512, seed 0; regenerated from the seed with `bubble_depinning.make_disorder`), `fig2_spectra` (qEW / qKPZ guides per scale range), `fig3_local_zeta` (local exponent versus n and L_x/n, bootstrap intervals), `fig4_arc_line` and `fig5_arc_cubic` (local exponent of the arc width).

```bash
python3 measure.py
python3 arc_width.py
python3 make_overhang_figures.py
pdflatex overhangs_note.tex && pdflatex overhangs_note.tex
```
