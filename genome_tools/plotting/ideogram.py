import numpy as np

import matplotlib.pyplot as plt
import matplotlib.collections as mcollections
import matplotlib.patches as mpatches

from .utils import clear_spines

from genome_tools.plotting.colors.cm import get_vocab_color
from genome_tools.helpers import open_file


def read_ideogram(filepath):
    xranges = {}
    colors = {}
    centromeres = {}

    with open_file(filepath) as f:
        last_chrom = None
        xr = []
        for line in f:
            chrom, start, stop, label, stain = line.strip().split("\t")
            start = int(start)
            stop = int(stop)
            width = stop - start

            if stain == "acen":
                centromeres[chrom] = centromeres.get(chrom, []) + [(start, width)]
                continue

            xranges[chrom] = xranges.get(chrom, []) + [(start, width)]
            colors[chrom] = colors.get(chrom, []) + [
                (get_vocab_color(stain, "ideogram"))
            ]

    xranges = xranges
    colors = colors
    centromeres = centromeres

    return xranges, colors, centromeres


def ideogram_plot(data, chrom, pos=None, ax=None, edgecolors='black', linewidths=0.5,
                  pos_kwargs={'color': 'red', 'lw': 0.5}, **kwargs):
    """
    Plot the ideogram of a chromosome: bands colored by stain, centromere as triangles.

    Parameters
    ----------
    data : tuple
        Output of `read_ideogram`.
    chrom : str
        Chromosome to plot.
    pos : int, optional
        Mark this position with a vertical line.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on; the current axes if not given.
    edgecolors : color, default='black'
        Band outline color.
    linewidths : float, default=0.5
        Band outline width.
    pos_kwargs : dict, default={'color': 'red', 'lw': 0.5}
        Style of the `pos` line (`ax.axvline`), e.g. `{'color': 'k', 'lw': 1}`.
    **kwargs
        Other band properties (`matplotlib.collections.BrokenBarHCollection`).

    Returns
    -------
    matplotlib.axes.Axes
    """
    if ax is None:
        ax = plt.gca()

    try:
        xranges = data[0][chrom]
        colors = data[1][chrom]
    except KeyError:
        print("Error: No chromosome named: {}".format(chrom))
        return ax
    # no centromere bands for acrocentric (e.g. all mouse) chromosomes and unplaced contigs
    centromeres = data[2].get(chrom, [])

    yranges = (0, 0.5)
    band_kwargs = {'edgecolors': edgecolors, 'linewidths': linewidths, **kwargs}

    try:
        from matplotlib.collections import BrokenBarHCollection
        coll = BrokenBarHCollection(
            xranges, yranges, facecolors=colors, **band_kwargs
        )
        ax.add_collection(coll)
    except ImportError:
        ax.broken_barh(
            xranges, yranges, facecolors=colors, **band_kwargs
        )

    if pos:
        ax.axvline(pos, **pos_kwargs)
    w = xranges[-1][0] + xranges[-1][1]

    pad = w * 0.05

    ax.set_xlim(0 - pad, xranges[-1][0] + xranges[-1][1] + pad)
    ax.xaxis.set_visible(False)

    center = yranges[0] + yranges[1] / 2.0

    if len(centromeres) == 2:
        x0, y0 = centromeres[0][0], yranges[0]
        x1, y1 = centromeres[0][0], yranges[1]
        x2, y2 = centromeres[0][0] + centromeres[0][1], center
        cent = mpatches.Polygon(
            np.array([[x0, y0], [x1, y1], [x2, y2]]),
            closed=True,
            fc=get_vocab_color("acen", "ideogram"),
            ec="black",
            linewidth=0.5,
        )
        ax.add_patch(cent)

        x0, y0 = centromeres[1][0], center
        x1, y1 = centromeres[1][0] + centromeres[1][1], yranges[1]
        x2, y2 = centromeres[1][0] + centromeres[1][1], yranges[0]

        cent = mpatches.Polygon(
            np.array([[x0, y0], [x1, y1], [x2, y2]]),
            closed=True,
            fc=get_vocab_color("acen", "ideogram"),
            ec="black",
            linewidth=0.5,
        )
        ax.add_patch(cent)

    ax.set_yticks([center])
    ax.set_yticklabels([chrom])
    ax.set_ylim(-0.2, 0.7)

    clear_spines(ax)
    return ax
