"""Draw the two allowed cell alphabets and their exact bulk energy difference."""

import math
from pathlib import Path

import pypdfium2 as pdfium
from reportlab.graphics import renderPDF
from reportlab.graphics.charts.lineplots import LinePlot
from reportlab.graphics.shapes import Circle, Drawing, Line, Rect, String
from reportlab.lib.colors import HexColor


INK = HexColor("#172d36")
MUTED = HexColor("#50646c")
GRID = HexColor("#cbd5d7")
TEAL = HexColor("#00706e")
BLUE = HexColor("#355a9e")
ORANGE = HexColor("#ae4a1f")
DRAWING = Drawing(780, 358)


def label(x, y, value, size=12, color=INK, bold=False, anchor="start"):
    DRAWING.add(String(x, y, value, fontName="Helvetica-Bold" if bold else "Helvetica",
                       fontSize=size, fillColor=color, textAnchor=anchor))


def cell(x, y, period, ones, color):
    bits = "0" + "1" * ones + "0" * (period - 1 - ones)
    for offset, bit in enumerate(bits + "0"):
        next_cell = offset == period
        left = x + 29 * offset
        DRAWING.add(Rect(left, y, 24, 20, rx=3, ry=3,
                         strokeColor=GRID if next_cell else color, strokeWidth=0.8,
                         fillColor=HexColor("#f4f6f6") if bit == "0" else color))
        label(left + 12, y + 5, bit, color=MUTED if next_cell else
              (INK if bit == "0" else HexColor("#ffffff")), bold=True, anchor="middle")
    wall = x + 29 * (ones + 1) - 2.5
    DRAWING.add(Line(wall, y - 1.5, wall, y + 21.5, strokeColor=ORANGE, strokeWidth=2))


def figure():
    DRAWING.add(Rect(0, 0, 780, 358, strokeColor=None, fillColor=HexColor("#ffffff")))
    label(24, 324, "How a qubit cell gains a gapless mode", 23, bold=True)
    label(24, 300, "Each row is one allowed word between consecutive 01 boundaries.", 13, MUTED)

    label(26, 261, "3 sites", 16, TEAL, bold=True)
    label(26, 241, "2 wall positions", 12, MUTED)
    label(26, 219, "SU(2)    c = 1", 13, TEAL, bold=True)
    cell(145, 246, 3, 1, TEAL)
    cell(145, 217, 3, 2, TEAL)

    label(26, 175, "4 sites", 16, BLUE, bold=True)
    label(26, 155, "3 wall positions", 12, MUTED)
    label(26, 133, "SU(3)    c = 2", 13, BLUE, bold=True)
    for row, ones in enumerate((1, 2, 3)):
        cell(145, 160 - row * 29, 4, ones, BLUE)

    DRAWING.add(Line(29, 65, 29, 80, strokeColor=ORANGE, strokeWidth=2))
    label(40, 68, "Internal 1-to-0 wall", 11, MUTED)
    label(26, 45, "The faint final 0 belongs to the next cell.", 11, MUTED)

    left, bottom, width, height = 414, 91, 330, 154
    label(left - 32, 268, "Which spacing has lower energy?", 16, bold=True)
    label(left - 32, 249, "Difference per physical site, (e4 - e3) / J", 11, MUTED)
    low_x, high_x = -0.2, 1.2
    low_y, high_y = -0.07, 0.07
    epsilon2 = -2 * math.log(2)
    epsilon3 = -math.log(3) - math.pi / (3 * math.sqrt(3))
    crossing = 3 * epsilon3 - 4 * epsilon2
    def energy_difference(field):
        return (crossing - field) / 12

    def xpos(field):
        return left + width * (field - low_x) / (high_x - low_x)

    def ypos(energy):
        return bottom + height * (energy - low_y) / (high_y - low_y)

    for energy in (-0.05, 0, 0.05):
        y = ypos(energy)
        DRAWING.add(Line(left, y, left + width, y,
                         strokeColor=MUTED if energy == 0 else GRID, strokeWidth=0.8))
        label(left - 9, y - 3.5, f"{energy:g}", 10, MUTED, anchor="end")
    for field in (0, 0.5, 1):
        x = xpos(field)
        DRAWING.add(Line(x, bottom - 3, x, bottom, strokeColor=MUTED))
        label(x, bottom - 17, f"{field:g}", 11, MUTED, anchor="middle")
    DRAWING.add(Line(left, bottom, left + width, bottom, strokeColor=MUTED, strokeWidth=0.8))
    DRAWING.add(Line(left, bottom, left, bottom + height, strokeColor=MUTED, strokeWidth=0.8))
    chart = LinePlot()
    chart.x, chart.y, chart.width, chart.height = left, bottom, width, height
    chart.xValueAxis.valueMin, chart.xValueAxis.valueMax = low_x, high_x
    chart.yValueAxis.valueMin, chart.yValueAxis.valueMax = low_y, high_y
    chart.xValueAxis.visible = chart.yValueAxis.visible = False
    chart.data = [[(low_x, energy_difference(low_x)), (crossing, 0)],
                  [(crossing, 0), (high_x, energy_difference(high_x))]]
    chart.lines[0].strokeColor, chart.lines[1].strokeColor = TEAL, BLUE
    chart.lines[0].strokeWidth = chart.lines[1].strokeWidth = 3
    DRAWING.add(chart)
    DRAWING.add(Circle(xpos(crossing), ypos(0), 3.8, strokeColor=None, fillColor=INK))
    label(xpos(crossing) + 10, ypos(0) + 8, "0.43554", 11, INK, bold=True)
    label(left + 12, ypos(0) + 12, "3 sites win", 12, TEAL, bold=True)
    label(left + width - 12, ypos(0) - 23, "4 sites win", 12, BLUE, bold=True, anchor="end")
    label(left + width / 2, bottom - 40, "Wall energy  λ / J", 13, anchor="middle")


if __name__ == "__main__":
    figure()
    with pdfium.PdfDocument(renderPDF.drawToString(DRAWING)) as document:
        image = document[0].render(scale=2).to_pil()
        image.save(Path(__file__).with_name("wall_spacing.png"))
