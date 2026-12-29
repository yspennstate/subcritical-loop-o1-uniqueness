"""Writes every figure of the paper as a TikZ file.

usage: python make_figures.py exact2d.json OUTDIR

The samples of the loop O(1) model are drawn by a Metropolis chain whose moves add a plaquette to the
configuration (mod 2).  In a box these moves reach every configuration with the given sources.
"""
import json
import math
import random
import sys

N_SAMPLE = 16


def edge(p, q):
    return (p, q) if p < q else (q, p)


def square_edges(x, y):
    a, b, c, d = (x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)
    return [edge(a, b), edge(b, c), edge(d, c), edge(a, d)]


def straight_path(p, q):
    """monotone lattice path from p to q"""
    out = []
    x, y = p
    while x != q[0]:
        s = 1 if q[0] > x else -1
        out.append(edge((x, y), (x + s, y)))
        x += s
    while y != q[1]:
        s = 1 if q[1] > y else -1
        out.append(edge((x, y), (x, y + s)))
        y += s
    return out


def sample(n, weight, sources, seed, sweeps=4000):
    rng = random.Random(seed)
    eta = set()
    for i in range(0, len(sources), 2):
        for e in straight_path(sources[i], sources[i + 1]):
            eta ^= {e}
    squares = [square_edges(x, y) for x in range(-n, n) for y in range(-n, n)]
    for _ in range(sweeps * len(squares)):
        s = squares[rng.randrange(len(squares))]
        k = sum(1 for e in s if e in eta)
        delta = 4 - 2 * k
        if delta <= 0 or rng.random() < weight ** delta:
            eta.symmetric_difference_update(s)
    return eta


def all_edges(n):
    out = []
    for x in range(-n, n + 1):
        for y in range(-n, n + 1):
            if x < n:
                out.append(((x, y), (x + 1, y)))
            if y < n:
                out.append(((x, y), (x, y + 1)))
    return out


def source_cluster(eta, sources):
    nbr = {}
    for p, q in eta:
        nbr.setdefault(p, []).append(q)
        nbr.setdefault(q, []).append(p)
    seen = set(sources)
    stack = list(sources)
    while stack:
        p = stack.pop()
        for q in nbr.get(p, []):
            if q not in seen:
                seen.add(q)
                stack.append(q)
    return {e for e in eta if e[0] in seen}


def draw_edges(edges, style):
    if not edges:
        return ""
    return "\\draw[%s] %s;\n" % (style, " ".join("(%d,%d)--(%d,%d)" % (p + q) for p, q in sorted(edges)))


def lattice_picture(n, eta, sources, extra=(), scale=0.145):
    body = "\\begin{tikzpicture}[scale=%.3f,line cap=round]\n" % scale
    body += "\\draw[black!8,very thin] (-%d,-%d) grid (%d,%d);\n" % (n, n, n, n)
    body += draw_edges(extra, "blue!45,line width=0.5pt")
    cl = source_cluster(eta, sources)
    body += draw_edges(eta - cl, "black,line width=0.8pt")
    body += draw_edges(cl, "red!80!black,line width=1.5pt")
    for p in sources:
        body += "\\fill[red!80!black] (%d,%d) circle (0.45);\n" % p
    body += "\\end{tikzpicture}\n"
    return body


def figure(body, caption, label):
    return ("\\begin{figure}[tbp]\n\\centering\n%s\\caption{%s}\n\\label{%s}\n\\end{figure}\n"
            % (body, caption, label))


def samples(out):
    n = N_SAMPLE
    two = [(-n, 0), (n, 0)]
    low = sample(n, 0.30, two, 1)
    out["fig_sample"] = figure(
        lattice_picture(n, low, two, scale=0.17),
        "A sample of the loop $O(1)$ model in $[-16,16]^2$ with $x=0.3$, below $x_c=\\sqrt2-1$, and two sources "
        "in the middle of opposite sides. The cluster which carries the sources is drawn thick; the other edges "
        "form small loops.", "fig:sample")
    eight = [(-n, -8), (-8, -n), (8, -n), (n, -8), (n, 8), (8, n), (-8, n), (-n, 8)]
    many = sample(n, 0.30, eight, 2)
    out["fig_sources"] = figure(
        lattice_picture(n, many, eight, scale=0.17),
        "The same box and the same $x$ with eight sources. In this sample every source is joined to another one "
        "close to the boundary and the middle of the box does not see them.", "fig:sources")
    high = sample(n, 0.65, two, 3)
    out["fig_super"] = figure(
        lattice_picture(n, high, two, scale=0.17),
        "Two opposite sources at $x=0.65$, above $x_c$. The cluster of the sources fills the box. This is the "
        "regime covered by Hansen and Klausen \\cite{HK}.", "fig:super")
    rng = random.Random(4)
    p_extra = [e for e in all_edges(n) if e not in low and rng.random() < 0.30]
    out["fig_fk"] = figure(
        lattice_picture(n, low, two, extra=p_extra, scale=0.17),
        "The coupling \\eqref{eq:coupling}: the configuration of Figure~\\ref{fig:sample} together with each "
        "further edge opened independently with probability $x$ (thin). The union $\\omega$ is a sample of the "
        "random cluster model with $p=2x/(1+x)$ in which every cluster has an even number of sources.", "fig:fk")


def schematics(out):
    hole = r"""\begin{tikzpicture}[scale=0.95]
\draw[thick] (-3,-3) rectangle (3,3);
\fill[black!8] (-1,-1) rectangle (1,1); \draw (-1,-1) rectangle (1,1);
\node at (0,0) {$B_r$};
\draw[red!80!black,line width=1.3pt] plot[smooth] coordinates {(-3,1.6) (-2.3,1.2) (-2.1,0.4) (-1.4,0.5) (-1,0.2)};
\draw[red!80!black,line width=1.3pt] plot[smooth] coordinates {(2.0,-3) (1.7,-2.2) (0.9,-1.9) (0.6,-1.3) (0.5,-1)};
\draw[blue!70,line width=1pt] plot[smooth] coordinates {(0.4,3) (0.2,2.2) (-0.5,1.8) (-0.6,1)};
\draw[blue!70,line width=1pt] plot[smooth] coordinates {(-0.5,1.8) (0.3,1.5) (0.5,1)};
\draw[blue!70,line width=1pt] plot[smooth] coordinates {(0.2,2.2) (1.2,2.4) (1.7,3)};
\draw[black!55,line width=0.8pt] plot[smooth] coordinates {(3,1.3) (2.3,1.0) (2.2,0.1) (2.7,-0.6) (3,-0.9)};
\foreach \p in {(-3,1.6),(2.0,-3),(0.4,3),(1.7,3),(3,1.3),(3,-0.9)} \fill \p circle (2pt);
\node[left] at (-3,1.6) {$A$};
\node[red!80!black] at (-2.0,-0.1) {odd};
\node[red!80!black] at (2.1,-1.8) {odd};
\node[blue!70] at (1.6,2.0) {even};
\end{tikzpicture}
"""
    out["fig_hole"] = figure(
        hole, "Clusters of $\\omega$ outside the small box $B_r$, the sources being dots on the boundary of $B_N$. "
        "A cluster is odd if it carries an odd number of sources; an odd cluster has to reach $B_r$. "
        "Lemma~\\ref{lem:twoodd} says that there are at most two of them.", "fig:hole")
    gain = r"""\begin{tikzpicture}[scale=0.95]
\begin{scope}
\draw[thick] (-2,-2) rectangle (2,2);
\fill (0,0) circle (1.5pt) node[below left] {$0$};
\fill (2,0.6) circle (2pt) node[right] {$a_1$};
\fill (0.3,2) circle (2pt) node[above] {$a_2$};
\draw[->] (0,0)--(2,0.6); \draw[->] (0,0)--(0.3,2);
\draw[dashed] (2,0.6)--(0.3,2);
\node at (0,-2.5) {gain of order $N$};
\end{scope}
\begin{scope}[xshift=6cm]
\draw[thick] (-2,-2) rectangle (2,2);
\fill (0,0) circle (1.5pt) node[below] {$0$};
\fill (2,0.6) circle (2pt) node[right] {$a_1$};
\fill (-2,-0.6) circle (2pt) node[left] {$a_2$};
\draw[->] (0,0)--(2,0.6); \draw[->] (0,0)--(-2,-0.6);
\node at (0,-2.5) {antipodal: no gain};
\end{scope}
\end{tikzpicture}
"""
    out["fig_gain"] = figure(
        gain, "The gain $\\xi(a_1)+\\xi(a_2)-\\xi(a_1-a_2)$ is of order $N$ unless $a_2$ points almost "
        "opposite to $a_1$. Among three points on the boundary at least one pair is not almost opposite "
        "(Lemma~\\ref{lem:three}).", "fig:gain")
    glue = r"""\begin{tikzpicture}[scale=1.0]
\fill[black!8] (-1.6,-1.6) rectangle (1.6,1.6); \draw (-1.6,-1.6) rectangle (1.6,1.6);
\node at (0,0) {$B_r$};
\foreach \p in {(-1.6,0.9),(-1.6,0.2),(-0.7,1.6)} \fill[red!80!black] \p circle (2.4pt);
\foreach \p in {(1.6,-0.6),(0.8,-1.6)} \fill[red!80!black] \p circle (2.4pt);
\foreach \p in {(0.5,1.6),(1.6,0.8),(-1.6,-0.9),(-0.8,-1.6)} \fill[blue!70] \p circle (2.4pt);
\draw[red!80!black,dashed,thick] (-1.6,0.2) .. controls (-2.5,0.3) and (-2.5,0.8) .. (-1.6,0.9);
\draw[red!80!black,dashed,thick] (-1.6,0.9) .. controls (-2.4,1.8) and (-1.5,2.4) .. (-0.7,1.6);
\draw[red!80!black,dashed,thick] (1.6,-0.6) .. controls (2.6,-1.3) and (1.7,-2.4) .. (0.8,-1.6);
\draw[blue!70,dashed,thick] (0.5,1.6) .. controls (1.0,2.5) and (2.5,1.6) .. (1.6,0.8);
\draw[blue!70,dashed,thick] (-1.6,-0.9) .. controls (-2.5,-1.4) and (-1.6,-2.4) .. (-0.8,-1.6);
\node[red!80!black] at (-2.5,1.6) {$g_1$};
\node[red!80!black] at (2.4,-1.8) {$g_2$};
\end{tikzpicture}
"""
    out["fig_glue"] = figure(
        glue, "The graph $H$ of Lemma~\\ref{lem:inside}: the box $B_r$ with those boundary vertices identified "
        "which lie in the same cluster of $\\omega$ outside. The odd classes $g_1,g_2$ become the sources of the "
        "loop model on $H$.", "fig:glue")
    explore = r"""\begin{tikzpicture}[scale=1.0]
\draw (-3,-3) rectangle (3,3); \node at (2.6,2.65) {$B_r$};
\draw[dashed] (-1.5,-1.5) rectangle (1.5,1.5); \node at (1.2,1.2) {$B_m$};
\draw[dotted,thick] (-0.55,-0.55) rectangle (0.55,0.55); \node[below] at (0,-0.55) {$B_\rho$};
\fill[black!35] (-0.18,-0.18) rectangle (0.18,0.18); \node at (0,0) {\tiny $W$};
\draw[red!80!black,line width=1.2pt] plot[smooth] coordinates {(-3,1.2) (-2.4,1.5) (-2.2,0.6) (-2.6,0.0) (-1.9,0.1) (-1.5,0.4)};
\draw[red!80!black,line width=1.2pt] plot[smooth] coordinates {(2.1,-3) (2.4,-2.2) (1.8,-1.8) (2.2,-1.0) (1.5,-0.7)};
\draw[blue!70,line width=1.2pt] plot[smooth] coordinates {(-1.5,0.4) (-1.0,0.9) (-0.2,1.1) (0.5,0.8) (1.0,0.2) (0.9,-0.5) (1.5,-0.7)};
\fill (-3,1.2) circle (2pt) node[left] {$g_1$};
\fill (2.1,-3) circle (2pt) node[below] {$g_2$};
\fill (-1.5,0.4) circle (2pt) node[above left] {$u$};
\fill (1.5,-0.7) circle (2pt) node[right] {$v$};
\end{tikzpicture}
"""
    out["fig_explore"] = figure(
        explore, "The path from each source is followed until it first enters $B_m$ (red). What is left has "
        "the two sources $u,v$ on the boundary of $B_m$ (blue), and its cluster rarely comes near the window "
        "$W$.", "fig:explore")
    seg = r"""\begin{tikzpicture}[scale=1.15]
\draw[thick] (-3,-2) rectangle (3,2); \node at (2.65,1.7) {$B_m$};
\fill (3,0.35) circle (2pt) node[right] {$u$};
\fill (-3,-0.55) circle (2pt) node[left] {$v$};
\fill (2.3,0.27) circle (2pt) node[below] {$u'$};
\fill (-2.3,-0.42) circle (2pt) node[above] {$v'$};
\draw (2.3,0.27)--(-2.3,-0.42);
\fill (0.55,2) circle (2pt) node[above] {$z$};
\coordinate (p) at (0.781,0.042);
\draw[dashed] (0.55,2)--(p) node[midway,left] {$h$};
\fill (p) circle (1.3pt) node[below] {$q$};
\draw[blue!70] (2.3,0.27)--(0.55,2)--(-2.3,-0.42);
\draw[<->] (0.805,-0.12)--(2.32,0.11) node[midway,below] {$t$};
\draw[<->] (2.3,-1.2)--(3,-1.2) node[midway,below] {$j$};
\draw[dotted] (2.3,0.1)--(2.3,-1.25);
\end{tikzpicture}
"""
    out["fig_segment"] = figure(
        seg, "Proof of Lemma~\\ref{lem:boxfree}. The end points are moved a distance $j$ inwards. A boundary point "
        "$z$ is at distance $h\\ge j/2+c_1t$ from the segment, so the detour through $z$ is longer by a multiple "
        "of $h$.", "fig:segment")

    def proj(x, y, z):
        return (x + 0.45 * z, y + 0.38 * z)

    lines = []
    for i in range(4):
        for j in range(4):
            for p, q in (((0, i, j), (3, i, j)), ((i, 0, j), (i, 3, j)), ((i, j, 0), (i, j, 3))):
                lines.append("(%.3f,%.3f)--(%.3f,%.3f)" % (proj(*p) + proj(*q)))
    loop = [(0.5, 0.5, 1.5), (2.5, 0.5, 1.5), (2.5, 2.5, 1.5), (1.5, 2.5, 1.5), (1.5, 1.5, 1.5), (0.5, 1.5, 1.5)]
    toric = "\\begin{tikzpicture}[scale=1.45]\n\\draw[black!18] %s;\n" % " ".join(lines)
    toric += "\\draw[red!80!black,line width=1.8pt] %s--cycle;\n" % "--".join("(%.3f,%.3f)" % proj(*p) for p in loop)
    for p in loop:
        toric += "\\fill[red!80!black] (%.3f,%.3f) circle (1.3pt);\n" % proj(*p)
    for p in ((1, 0, 0), (2, 3, 2)):
        toric += "\\fill[blue!70] (%.3f,%.3f) circle (2.6pt);\n" % proj(*p)
    toric += "\\end{tikzpicture}\n"
    out["fig_toric"] = figure(
        toric, "The two kinds of excitation of the toric code on $\\Z^3$: vertices with $A_v=-1$ (dots) and "
        "plaquettes with $B_p=-1$, which form closed loops on the dual lattice, whose vertices are the centres of the cubes. The vertex signs are independent. "
        "For $\\beta J>0$ the loops follow the loop $O(1)$ model with $x=e^{-2\\beta J}$.", "fig:toric")

    x3, x4 = 0.218, 0.149
    phase = r"""\begin{tikzpicture}
\begin{scope}
\draw[->] (0,0)--(5.4,0) node[right] {$x$};
\draw[line width=3pt,red!70!black] (0,0)--(%.3f,0);
\draw[line width=3pt,blue!70] (%.3f,0)--(5,0);
\draw (0,0.12)--(0,-0.12) node[below] {$0$};
\draw (5,0.12)--(5,-0.12) node[below] {$1$};
\draw (%.3f,0.25)--(%.3f,-0.25) node[below] {$x_c$};
\node[above,red!70!black] at (%.3f,0.3) {Theorem~\ref{thm:main}};
\node[above,blue!70] at (3.4,0.15) {Hansen--Klausen};
\node at (2.5,-1.1) {$\Z^3$};
\end{scope}
\begin{scope}[xshift=7.3cm,yshift=-1.5cm]
\draw[->] (0,0)--(3.5,0) node[right] {$x_a$};
\draw[->] (0,0)--(0,3.5) node[above] {$x_b$};
\fill[red!12] (0,0) rectangle (3,3);
\draw[line width=1.4pt] (%.3f,0)--(%.3f,3);
\draw[line width=1.4pt] (0,%.3f)--(3,%.3f);
\node[below] at (%.3f,0) {$x_c$}; \node[left] at (0,%.3f) {$x_c$};
\draw (3,0.08)--(3,-0.08) node[below] {$1$}; \draw (0.08,3)--(-0.08,3) node[left] {$1$};
\node at (1.9,1.9) {one state};
\node at (1.6,-0.8) {$\Z^4$};
\end{scope}
\end{tikzpicture}
""" % (5 * x3, 5 * x3, 5 * x3, 5 * x3, 2.5 * x3, 3 * x4, 3 * x4, 3 * x4, 3 * x4, 3 * x4, 3 * x4)
    out["fig_phase"] = figure(
        phase, "Where uniqueness is known. Left: the loop model on $\\Z^3$, and with it the toric code on $\\Z^3$ "
        "at $x=e^{-2|\\beta J|}$. Right: the toric code on $\\Z^4$ with its two couplings; only the two critical "
        "lines are left out. The critical values are placed by the numerical estimates of \\cite{FXL,LM}.",
        "fig:phase")


def plot(body_axis, caption, label):
    return figure("\\begin{tikzpicture}\n%s\\end{tikzpicture}\n" % body_axis, caption, label)


def pair(left, right):
    """Two plots side by side in one float, each with its own caption and number."""
    def half(body):
        inner = body.split("\\centering\n", 1)[1].rsplit("\\end{figure}", 1)[0]
        inner = inner.replace("width=11cm,height=6.6cm", "width=7.2cm,height=6.2cm")
        tikz, rest = inner.split("\\caption{", 1)
        return ("\\begin{minipage}[t]{0.485\\textwidth}\n\\centering\n\\resizebox{\\linewidth}{!}{%%\n%s}\n"
                "\\caption{%s\\end{minipage}\n") % (tikz, rest)
    return "\\begin{figure}[tbp]\n\\centering\n%s\\hfill\n%s\\end{figure}\n" % (half(left), half(right))


def coords(rows):
    return " ".join("(%.6g,%.8g)" % (a, b) for a, b in rows)


def plots(data, out):
    styles = {"0.20": "blue!75,mark=*", "0.30": "red!75!black,mark=square*", "0.35": "black,mark=triangle*"}

    def series(table, scale=lambda n, v: v):
        body = ""
        for beta, rows in sorted(table.items()):
            body += "\\addplot[%s] coordinates {%s};\n\\addlegendentry{$\\beta=%s$}\n" % (
                styles[beta], coords([(n, scale(n, v)) for n, v in rows]), beta)
        return body

    head = "\\begin{axis}[width=11cm,height=6.6cm,xlabel={$N$},ylabel={%s},%s]\n"
    ref = [(n, 0.29 / math.sqrt(n)) for n in range(2, 11)]
    out["fig_opposite"] = plot(
        head % ("$\\Delta_N$", "xmode=log,ymode=log,legend columns=2,legend style={at={(0.5,0.03)},anchor=south},ymin=0.025,log ticks with fixed point,"
                               "xtick={1,2,4,6,10},ytick={0.06,0.08,0.1,0.15}")
        + series(data["opposite"])
        + "\\addplot[dashed,black!60] coordinates {%s};\n\\addlegendentry{$0.29\\,N^{-1/2}$}\n" % coords(ref)
        + "\\end{axis}\n",
        "Exact values in $[-N,N]^2$ of $\\Delta_N$, the probability that the middle edge belongs to the "
        "configuration with two opposite sources, minus the same probability without sources. Double logarithmic "
        "scale.", "fig:opposite")
    out["fig_scaled"] = plot(
        head % ("$\\sqrt N\\,\\Delta_N$", "legend pos=south east")
        + series(data["opposite"], lambda n, v: math.sqrt(n) * v) + "\\end{axis}\n",
        "The same numbers multiplied by $\\sqrt N=N^{(d-1)/2}$. They change little from $N=6$ on, as they should if the power in "
        "Theorem~\\ref{thm:main} is the right one for this pair of sources.", "fig:scaled")
    out["fig_same"] = plot(
        head % ("$\\Delta'_N$", "ymode=log,legend pos=south west") + series(data["same_side"]) + "\\end{axis}\n",
        "The difference $\\Delta'_N$ for the same edge when the two sources are neighbours in the middle of one "
        "side. It decays exponentially: the path joining them stays near that side.", "fig:same")
    body = head % ("$\\Delta_N(y)$", "legend pos=north east,xlabel={height $y$ of the edge}")
    body = body.replace("xlabel={$N$},", "")
    marks = {"4": "blue!75,mark=*", "7": "red!75!black,mark=square*", "10": "black,mark=triangle*"}
    for n in ("4", "7", "10"):
        body += "\\addplot[%s] coordinates {%s};\n\\addlegendentry{$N=%s$}\n" % (
            marks[n], coords(data["profile"][n]), n)
    out["fig_profile"] = plot(
        body + "\\end{axis}\n",
        "The same difference for all vertical edges of the middle column, two opposite sources, "
        "$\\beta=0.3$. The distribution widens as $N$ grows, as it should for a path which wanders a distance of order $\\sqrt N$.", "fig:profile")


def main():
    data = json.load(open(sys.argv[1]))
    out = {}
    samples(out)
    schematics(out)
    plots(data, out)
    out["fig_opposite"] = pair(out["fig_opposite"], out.pop("fig_scaled"))
    out["fig_same"] = pair(out["fig_same"], out.pop("fig_profile"))
    for name, tex in out.items():
        with open("%s/%s.tex" % (sys.argv[2], name), "w", newline="\n") as f:
            f.write(tex)
    print(len(out), "figures written")


if __name__ == "__main__":
    main()
