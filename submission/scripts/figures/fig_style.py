"""Shared text style of the paper figures for matplotlib, in points on the printed page (Nature: 5-7 pt).

Same constants as fig_style.R. Figures are drawn at print size (1 pt in the PDF = 1 pt on the page) and
paper.tex includes them unscaled ([scale=1,abs,unit=1pt] overpic). Canvas places axes in points from the
top-left corner, so frames of the same kind get the same size and aligned edges, and writes the panel
letter positions (points from the bottom-left, the overpic origin) next to the PDF.
Usage: sys.path.insert(0, <repo>/submission/scripts/figures); import fig_style as FS; FS.setup()
"""
import matplotlib.pyplot as plt

TITLE, TICK, TEXT, SMALL = 7, 6, 6, 5       # axis titles, tick labels, in-panel text and legends, dense labels
TICK_LEN, GAP = 2, 2.5                      # tick length; gap between tick labels and axis title
FRAME_LW = 0.56                             # frame and tick width, as box(lwd = 0.75) in the R figures
TEXT_W = 338.58778                          # \textwidth of jnl.cls [pdflatex,mathphys], pt


def setup():
    plt.rcParams.update({
        "font.family": "Nimbus Sans", "mathtext.fontset": "custom", "mathtext.rm": "Nimbus Sans",
        "mathtext.it": "Nimbus Sans:italic", "mathtext.bf": "Nimbus Sans:bold",
        "font.size": TEXT, "axes.labelsize": TITLE, "xtick.labelsize": TICK, "ytick.labelsize": TICK,
        "legend.fontsize": TEXT, "legend.frameon": False, "legend.handlelength": 1.6,
        "legend.borderaxespad": 0.3, "legend.borderpad": 0.2, "legend.labelspacing": 0.3,
        "legend.columnspacing": 1.2, "legend.handletextpad": 0.5,
        "axes.linewidth": FRAME_LW, "axes.labelpad": GAP,
        "xtick.major.size": TICK_LEN, "ytick.major.size": TICK_LEN,
        "xtick.minor.size": TICK_LEN * 0.6, "ytick.minor.size": TICK_LEN * 0.6,
        "xtick.major.width": FRAME_LW, "ytick.major.width": FRAME_LW,
        "xtick.minor.width": FRAME_LW * 0.8, "ytick.minor.width": FRAME_LW * 0.8,
        "xtick.major.pad": 1.5, "ytick.major.pad": 1.5, "xtick.minor.pad": 1.5, "ytick.minor.pad": 1.5,
        "lines.linewidth": 1.0, "patch.linewidth": FRAME_LW, "hatch.linewidth": 0.5,
        "savefig.pad_inches": 0, "pdf.fonttype": 3})


class Canvas:
    """A figure W x H points; ax() takes x, y from the top-left corner, width and height, in points."""

    def __init__(self, w, h):
        self.w, self.h, self.letters = w, h, []
        self.fig = plt.figure(figsize=(w / 72, h / 72))

    def rect(self, x, y, w, h):
        return [x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h]

    def ax(self, x, y, w, h, **kw):
        return self.fig.add_axes(self.rect(x, y, w, h), **kw)

    def letter(self, name, x, y):
        """panel letter whose top-left corner is x, y (pt from the top-left); stored as the overpic
        \\put point (lower-left of a 9 pt tall \\large letter, pt from the bottom-left)"""
        self.letters.append((name, round(x, 1), round(self.h - y - 9, 1)))

    def save(self, stem, png_dpi=600):
        self.fig.savefig(stem + ".pdf")
        self.fig.savefig(stem + ".png", dpi=png_dpi)
        with open(stem + ".letters.tsv", "w") as fh:
            fh.write("letter\tput_x_pt\tput_y_pt\tfigure_w_pt\tfigure_h_pt\n")
            for n, x, y in self.letters:
                fh.write(f"{n}\t{x}\t{y}\t{self.w}\t{self.h}\n")
        print(f"wrote {stem}.pdf/.png ({self.w:.1f} x {self.h:.1f} pt) and {stem}.letters.tsv: "
              + " ".join(f"{n}=({x},{y})" for n, x, y in self.letters))
