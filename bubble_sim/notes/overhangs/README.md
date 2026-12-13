# Overhangs at depinning

Short note in the format of the phase-field wall note, extended to all flat-wall cases: isotropic (a = 0) and anisotropic (a = 1) edge, screw and 45-degree walls, at every Delta available.

Read [overhangs_note.pdf](overhangs_note.pdf).

[overhangs_short.pdf](overhangs_short.pdf) is a two-page summary for edge walls at small Delta: overhang number per column, size-weighted size s_w versus Lx, u_o / W for every Delta (uses `delta_c_edge` and `fig10_overhang_density`).

- `measure.py`: u_o / W per case and size, arc-length spectra S_h(n) at Lx = 1024, their slopes and local exponents, and for edge walls at every Delta the spectra and local exponents at Lx = 1024 and 4096, from the saved contours (`runs/flat_*/walls.npz`) -> `overhang_statistics.json`.
- `arc_width.py`: width of arcs of length ell about a smooth cubic (spline with no interior knot), with the method of `../interface_roughness/make_bubble_arc_figure.py`, for every case and size -> `arc_width_statistics.json`.
- `make_overhang_figures.py`: `fig1_force` (quenched force at Delta = 0.04 with the pinned contours, Lx = 512, seed 0; regenerated from the seed with `bubble_depinning.make_disorder`), `fig2_spectra` (qEW / qKPZ guides per scale range), `fig3_local_zeta` (local exponent versus n and L_x/n, bootstrap intervals), `fig4_arc_isotropic` to `fig7_arc_45` and `fig9_spectra_edge_delta` (edge spectra at every Delta, Lx = 1024 and 4096, local exponent at 4096) (example arcs with their cubics, arc width w versus X for every size, local exponent), in the style of the bubble arc figures of the roughness note.
- `order_parameter.py`: test for a critical disorder Delta_c. Per orientation (edge, 45 deg, screw, isotropic), every Delta and Lx found in `runs/flat_D*_b*_A2/walls.npz`: largest overhang l_max / Lx, u_o / W, P / Lx (bootstrap intervals), brackets where a larger size significantly overtakes a smaller one, a finite-size collapse once three sizes have three Delta each, the arc length split into its single-valued (slope) and multivalued (overhang) parts, and the size exponents of <P>/Lx - 1, <l_max>/Lx and both arc parts over Lx = 512-4096 per Delta -> `order_parameter_statistics.json`, `delta_c_<orientation>` figures (`delta_c_edge` is Fig. 8 of the note).
- `overhang_density.py`: overhangs of edge walls (runs of adjacent multivalued columns) at every Delta from 0.02 to 0.08 and Lx = 256-4096: number per column, multivalued fraction, mean, size-weighted (s_w = sum s^2 / sum s) and largest size per Lx (bootstrap intervals), and fits of the number per column versus Delta at Lx = 1024 -> `overhang_density.json`, `fig10_overhang_density` (Fig. 10 of the note).

```bash
python3 measure.py
python3 arc_width.py
python3 make_overhang_figures.py
python3 order_parameter.py
python3 overhang_density.py
pdflatex overhangs_note.tex && pdflatex overhangs_note.tex
pdflatex overhangs_short.tex && pdflatex overhangs_short.tex
```
