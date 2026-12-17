import matplotlib.pyplot as plt

from .utils import format_axes_to_interval, rescale_data_n_points


def signal_plot(interval, data, ax=None, downsample_n_points=None, step='mid', **kwargs):
    """
    Plot a per-base signal over an interval as a filled step plot, y from 0.

    Parameters
    ----------
    interval : GenomicInterval
        Plotted region.
    data : array_like
        Per-base values, one per base of `interval`.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on; the current axes if not given.
    downsample_n_points : int, optional
        Average the signal into this many points, to avoid aliasing artifacts when many bases fall
        into one pixel (long intervals, small figures); all bases if not given.
    step : {'mid', 'pre', 'post', None}, default='mid'
        Step placement, as in `ax.fill_between`; None draws a smooth line between points.
    **kwargs
        Other `ax.fill_between` args (e.g. `color`, `lw`).

    Returns
    -------
    matplotlib.axes.Axes
    """
    if not ax:
        ax = plt.gca()

    x, y = rescale_data_n_points(interval, data, n_points=downsample_n_points)

    ax.fill_between(x, 0, y, step=step, **kwargs)

    ax.set_ylim(bottom=0)

    format_axes_to_interval(ax, interval)

    return ax
