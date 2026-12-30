# Uniqueness of the Gibbs measure for the subcritical loop O(1) model

Paper: [subcritical-loop-o1-uniqueness.pdf](paper/subcritical-loop-o1-uniqueness.pdf)

Yitzchak Shmalo

The paper proves that for every d >= 2 and every weight below the critical one the loop O(1) model on Z^d has
exactly one Gibbs measure, and finds the order of the influence of the boundary condition. The new case is
d >= 3. It also gives consequences for random currents, lattice gauge measures and the toric code, a planar
graph with one end that carries uncountably many Gibbs measures, and results on sources on lines.

- `paper/subcritical-loop-o1-uniqueness.pdf` is the compiled paper.
- `paper/` holds the LaTeX source. Build it with `tectonic main.tex` or with `pdflatex main.tex` run three
  times.
- `code/` holds the programs for the exact computations, the figures and the finite checks.

## Programs

Python 3 with NumPy.

```
cd code
python exact2d.py exact2d.json                  # exact values in the plane
python make_figures.py exact2d.json ../paper/figs
python check_sources.py && python make_fig_dimer.py
python check_inequalities.py check_inequalities.txt
python check_graph.py > check_graph.txt
python check_line_sources.py
python check_even_lines.py
```

The files ending in `.txt`, `.out` and `.json` are the outputs of these programs. The checks on small graphs
and tori test particular inequalities used in the proofs; they are not part of the proofs.
