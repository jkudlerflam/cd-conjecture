"""Infinite-chain interval entropy for the period-three/six Ising construction.

For m contiguous logical spins, the Majorana covariance in an even/odd basis
has off-diagonal block G[j,k] = -2 / (pi * (2*(j-k) + 1)). Its singular
values nu determine F(m) = sum h((1-nu)/2), with h the binary entropy in nats.
See Facchi et al., Eqs. (8)-(13), (24), https://arxiv.org/abs/0808.0600.
A complete-cell interval of length ell in a single registry has entropy
F(ell/3) or 2 F(ell/6), because the cell embeddings act separately on each
side of the cut. There is no average over marker positions.

Run: python ising_entropy.py [--data-only]. NumPy performs the calculation.
Figure generation also uses ReportLab, pypdfium2 and Pillow.
"""

import argparse
import math
from pathlib import Path

import numpy as np


def ising_entropy(sites):
    positions = np.arange(sites)
    difference = positions[:, None] - positions[None, :]
    correlation = -2.0 / (np.pi * (2 * difference + 1))
    nu = np.linalg.svd(correlation, compute_uv=False)
    assert np.max(nu) < 1 + 1e-11
    probability = (1 - np.minimum(nu, 1.0)) / 2
    probability = probability[probability > 0]
    return float(np.sum(-probability*np.log(probability) - (1-probability)*np.log1p(-probability)))


def data():
    lengths = 6 * 2**np.arange(10)
    logical = {2**k: ising_entropy(2**k) for k in range(11)}
    up = (1 + 2/np.pi) / 2
    assert abs(logical[1] + up*np.log(up) + (1-up)*np.log1p(-up)) < 1e-13
    # The two adjacent-spin singular values can also be obtained analytically.
    two_spin = 2 * (np.sqrt(13) + np.array([-1, 1])) / (3*np.pi)
    low = (1 - two_spin) / 2
    assert abs(logical[2] + np.sum(low*np.log(low) + (1-low)*np.log1p(-low))) < 1e-13
    entropy = np.array([[logical[ell//3] for ell in lengths],
                        [2*logical[ell//6] for ell in lengths]])
    slopes = 3 * np.diff(entropy, axis=1) / math.log(2)
    print(f"One logical site from covariance and <Z>=2/pi: {logical[1]:.12f} nats")
    print("physical sites      S(period 3)      S(period 6)       c3 from half       c6 from half")
    for i, ell in enumerate(lengths):
        pair = f"{slopes[0,i-1]:17.9f} {slopes[1,i-1]:17.9f}" if i else ""
        print(f"{ell:14d} {entropy[0,i]:16.10f} {entropy[1,i]:16.10f} {pair}")
    return lengths, entropy, slopes


def draw(lengths, entropy, slopes):
    import pypdfium2 as pdfium
    from reportlab.graphics import renderPDF
    from reportlab.graphics.charts.lineplots import LinePlot
    from reportlab.graphics.shapes import Circle, Drawing, Line, Rect, String
    from reportlab.lib.colors import HexColor

    ink, muted, grid = map(HexColor, ("#1b3038", "#435a64", "#dbe2e4"))
    colors = [HexColor("#116e69"), HexColor("#365a9e")]
    drawing = Drawing(792, 326)
    drawing.add(Rect(0, 0, 792, 326, fillColor=HexColor("#ffffff"), strokeColor=None))

    def label(x, y, message, size=11, color=ink, bold=False, anchor="start"):
        drawing.add(String(x, y, message, fontName="Helvetica-Bold" if bold else "Helvetica",
                           fontSize=size, fillColor=color, textAnchor=anchor))

    def marker(series, x, y, radius=2.9):
        color = colors[series]
        if series == 0:
            drawing.add(Circle(x, y, radius, fillColor=color, strokeColor=None))
        else:
            drawing.add(Rect(x-radius, y-radius, 2*radius, 2*radius, fillColor=color, strokeColor=None))

    label(24, 301, "Entanglement in a single translated vacuum", 18, bold=True)
    for n, (x, name) in enumerate(((25, "Period 3  ·  one Ising chain"), (236, "Period 6  ·  two Ising chains"))):
        drawing.add(Line(x, 279, x+24, 279, strokeColor=colors[n], strokeWidth=2))
        marker(n, x+12, 279)
        label(x+31, 275, name, 11.5)

    def panel(left, title, unit, xvalues, values, limits, yticks):
        bottom, width, height = 49, 307, 161
        xmin, xmax = np.log2(lengths[[0, -1]])
        ymin, ymax = limits
        def xpos(ell):
            return left + width * (math.log2(ell) - xmin) / (xmax - xmin)

        def ypos(value):
            return bottom + height * (value - ymin) / (ymax - ymin)

        label(left, 242, title, 14, bold=True)
        label(left, 223, unit, 11, muted)
        for v in yticks:
            y = ypos(v)
            drawing.add(Line(left, y, left+width, y, strokeColor=grid, strokeWidth=0.7))
            label(left-8, y-3.5, f"{v:g}", 10, muted, anchor="end")
        drawing.add(Line(left, bottom, left+width, bottom, strokeColor=muted, strokeWidth=0.7))
        for ell in (6, 24, 96, 384, 1536, 3072):
            x = xpos(ell)
            drawing.add(Line(x, bottom, x, bottom-3.5, strokeColor=muted, strokeWidth=0.7))
            label(x, bottom-16, str(ell), 10, muted, anchor="middle")
        label(left+width/2, 13, "Physical sites in the interval (log scale)", 11, anchor="middle")
        chart = LinePlot()
        chart.x, chart.y, chart.width, chart.height = left, bottom, width, height
        chart.xValueAxis.valueMin, chart.xValueAxis.valueMax = xmin, xmax
        chart.yValueAxis.valueMin, chart.yValueAxis.valueMax = ymin, ymax
        chart.xValueAxis.visible = chart.yValueAxis.visible = False
        chart.data = [[(math.log2(ell), float(v)) for ell, v in zip(xvalues, row)] for row in values]
        for series in range(2):
            chart.lines[series].strokeColor = colors[series]
            chart.lines[series].strokeWidth = 2
        drawing.add(chart)
        for n, row in enumerate(values):
            for ell, value in zip(xvalues, row):
                marker(n, xpos(ell), ypos(value))

    panel(55, "Interval entropy", "Von Neumann entropy (nats)",
          lengths, entropy, (0.35, 3.22), (0.5, 1, 1.5, 2, 2.5, 3))
    panel(449, "Central charge from the entropy slope", "3 × entropy change per doubling / ln 2",
          lengths[1:], slopes, (0.40, 1.09), (0.5, 0.75, 1.0))
    destination = Path(__file__).with_name("ising_entropy.png")
    with pdfium.PdfDocument(renderPDF.drawToString(drawing)) as document:
        document[0].render(scale=2).to_pil().save(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-only", action="store_true", help="print the numerical table only")
    options = parser.parse_args()
    result = data()
    if not options.data_only:
        draw(*result)
