"""Write figs/fig_dimer.tex from the table in check_sources.txt."""
import pathlib

here = pathlib.Path(__file__).resolve().parent
rows = {}
for line in (here / "check_sources.txt").read_text(encoding="utf-8").splitlines():
    p = line.split()
    if len(p) == 5 and p[0].isdigit():
        rows.setdefault(p[1], []).append((int(p[0]), float(p[4])))

styles = [
    ("0.05", "blue!75", "*"),
    ("0.25", "red!75!black", "square*"),
    ("0.35", "black", "triangle*"),
    ("0.50", "teal", "diamond*"),
    ("0.65", "orange!85!black", "o"),
]
plots = []
for x, colour, mark in styles:
    pts = " ".join("(%d,%.6f)" % (n, v) for n, v in rows[x])
    plots.append("\\addplot[%s,mark=%s] coordinates {%s};\n\\addlegendentry{$x=%s$}" % (colour, mark, pts, x))

pic = []
for k, (i, label) in enumerate(((0, "$\\eta^{(0)}$"), (1, "$\\eta^{(1)}$"))):
    y = 2.4 - 1.5 * k
    pic.append("\\draw[gray!45] (-0.45,%.2f) -- (7.45,%.2f);" % (y, y))
    for j in range(8):
        if j % 2 == i and j + 1 < 8:
            pic.append("\\draw[very thick] (%d,%.2f) -- (%d,%.2f);" % (j, y, j + 1, y))
    if i == 1:
        pic.append("\\draw[very thick] (-0.45,%.2f) -- (0,%.2f);" % (y, y))
        pic.append("\\draw[very thick] (7,%.2f) -- (7.45,%.2f);" % (y, y))
    for j in range(8):
        pic.append("\\fill (%d,%.2f) circle (2.4pt);" % (j, y))
    pic.append("\\node[left] at (-0.55,%.2f) {%s};" % (y, label))

tex = r"""\begin{figure}[tbp]
\centering
\begin{minipage}[c]{0.47\textwidth}
\centering
\resizebox{\linewidth}{!}{%
\begin{tikzpicture}
""" + "\n".join(pic) + r"""
\end{tikzpicture}
}
\end{minipage}
\hfill
\begin{minipage}[c]{0.49\textwidth}
\centering
\resizebox{\linewidth}{!}{%
\begin{tikzpicture}
\begin{axis}[width=7.6cm,height=6cm,xlabel={side of the square, in vertices},ylabel={difference},xtick={4,6,8,10,12,14},ymin=0,ymax=1.02,legend columns=1,legend style={font=\scriptsize,at={(1.03,0.5)},anchor=west}]
""" + "\n".join(plots) + r"""
\end{axis}
\end{tikzpicture}
}
\end{minipage}
\caption{Left: the two ways of pairing the sources on a line. Right: sources on the middle row of a square, with the boundary condition of $\eta^{(0)}$ or of $\eta^{(1)}$; the exact probability that an edge near the centre of the line, one of those in $\eta^{(0)}$, belongs to the configuration, under the first minus under the second. In the plane $x_c=\sqrt2-1$.}
\label{fig:dimer}
\end{figure}
"""
(here.parent / "paper" / "figs" / "fig_dimer.tex").write_text(tex, encoding="utf-8", newline="\n")
print("written", {k: len(v) for k, v in rows.items()})
