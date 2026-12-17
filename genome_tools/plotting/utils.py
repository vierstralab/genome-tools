import numpy as np
import matplotlib.pyplot as plt
from genome_tools import GenomicInterval
from typing import List
import matplotlib.ticker as mticker

__all__ = [
    "clear_spines",
    "get_genomic_axis_tick_formatter",
    "format_axes_to_interval",
    "rescale_data",
    "cm2inch",
]


def cm2inch(*values):
    """
    Convert centimeters to inches (matplotlib sizes are in inches).

    Parameters
    ----------
    *values : float
        Sizes in cm.

    Returns
    -------
    float or tuple of float
        One value for one input, a tuple otherwise, e.g. `figsize=cm2inch(8, 3)`.
    """
    inches = tuple(v / 2.54 for v in values)
    return inches[0] if len(inches) == 1 else inches


def clear_spines(ax):
    """
    Hide all spines and the background patch of the axes.

    Parameters
    ----------
    ax : matplotlib.axes.Axes

    Returns
    -------
    matplotlib.axes.Axes
    """

    for loc, spine in ax.spines.items():
        spine.set_visible(False)

    ax.patch.set_visible(False)
    return ax


def get_genomic_axis_tick_formatter(interval):
    """
    Tick formatter for a genomic coordinate axis: Mb with 2 decimals for intervals longer
    than 100 kb, bp with thousands separators otherwise.

    Parameters
    ----------
    interval : GenomicInterval
        Plotted region; its length sets the units.

    Returns
    -------
    matplotlib.ticker.FuncFormatter
    """

    if len(interval) > 1e5:
        fmt = "{:0.2f} Mb"
        denom = 1e6
    else:
        fmt = "{:,.0f}"
        denom = 1

    def _func(x, pos):
        return fmt.format(x / denom)

    return mticker.FuncFormatter(_func)


def format_axes_to_interval(ax, interval, axis="both"):
    """
    Set the x limits to an interval and format the ticks: outward ticks; on x, 3 major ticks
    labeled in genomic coordinates (see `get_genomic_axis_tick_formatter`) and 4 minor ticks
    between them; on y, 3 major ticks.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    interval : GenomicInterval
        Plotted region.
    axis : {'both', 'x', 'y'}, default='both'
        Axes whose ticks are formatted (x limits are set in any case).

    Returns
    -------
    matplotlib.axes.Axes
    """

    ax.set_xlim(interval.start, interval.end)

    ax.tick_params(axis=axis, direction="out")

    if axis in ("x", "both"):
        ax.xaxis.set(
            major_locator=mticker.MaxNLocator(3, prune="both"),
            minor_locator=mticker.AutoMinorLocator(4),
            major_formatter=get_genomic_axis_tick_formatter(interval),
        )
    if axis in ("y", "both"):
        ax.yaxis.set(
            major_locator=mticker.MaxNLocator(3, prune="both"),
        )
    return ax


def rescale_data(interval, data, ax, downsample=0, win_fn=np.mean):
    """
    Stretch data to one value per base of an interval, optionally averaged to the figure resolution.
    Superseded by `rescale_data_n_points`, which `signal_plot` uses.

    Parameters
    ----------
    interval : GenomicInterval
        Plotted region.
    data : np.ndarray
        Values over the interval, any length (sampled to one per base).
    ax : matplotlib.axes.Axes
        Axes whose figure width and dpi set the resolution.
    downsample : int, default=0
        0 keeps every base; n > 0 averages to about (figure width in pixels) / 2**n points.
    win_fn : callable, default=np.mean
        Aggregates the values in a window.

    Returns
    -------
    x, y : np.ndarray
        Positions and values.
    """

    fig = ax.figure

    w, h = fig.get_size_inches()
    l = len(interval)

    total_pts = fig.get_dpi() * w / (2**downsample) if downsample is not None else l
    stride = int(l // total_pts)

    # Up- or downsample data
    sample_idx = np.linspace(0, len(data) - 1, l).astype(int)

    x = np.arange(interval.start, interval.end)
    y = data[sample_idx]

    if downsample > 0:
        x = x[::stride]
        y = [win_fn(y[i : i + stride]) for i in np.arange(l)[::stride]]

    assert len(x) == len(y)

    return x, y


def rescale_data_n_points(interval, data, n_points=None, win_fn=np.mean):
    """
    Stretch data to one value per base of an interval, optionally aggregated into `n_points` windows.

    Parameters
    ----------
    interval : GenomicInterval
        Plotted region.
    data : array_like
        1D values over the interval, any length (sampled to one per base).
    n_points : int, optional
        Number of equal windows to aggregate into; one point per base if not given
        or not smaller than the interval length.
    win_fn : callable, default=np.mean
        Aggregates the values in a window.

    Returns
    -------
    x, y : np.ndarray
        Positions (window centers) and values.
    """
    data = np.asarray(data)
    length = len(interval)

    if length <= 0:
        raise ValueError("interval must have positive length")
    if data.ndim != 1 or data.size == 0:
        raise ValueError("data must be a non-empty 1D array")

    x = np.arange(interval.start, interval.end)
    y = data[np.linspace(0, data.size - 1, length).astype(int)]

    if n_points is None or n_points >= length:
        return x, y

    if n_points < 1:
        raise ValueError("n_points must be positive or None")

    edges = np.linspace(0, length, n_points + 1).astype(int)

    x = interval.start + (edges[:-1] + edges[1:] - 1) / 2
    y = np.asarray([
        win_fn(y[start:end])
        for start, end in zip(edges[:-1], edges[1:])
    ])

    return x, y


def add_axes_at_intervals(
    genomic_intervals: List[GenomicInterval],
    interval: GenomicInterval,
    row_pad=0,
    ax=None
):
    """
    Add a new axes over each genomic interval, inside `ax`: spanning the interval in x and its
    row (`row_index`, e.g. from `pack_rows`; 0 if missing) in y. The new axes have no ticks or spines.

    Parameters
    ----------
    genomic_intervals : list of GenomicInterval
        Intervals to add axes at.
    interval : GenomicInterval
        Region shown by `ax` (its x range).
    row_pad : float, default=0
        Vertical padding of each new axes, fraction of a row on each side.
    ax : matplotlib.axes.Axes, optional
        Parent axes; the current axes if not given.

    Returns
    -------
    list of matplotlib.axes.Axes
        One axes per genomic interval, in the same order.
    """
    if ax is None:
        ax = plt.gca()

    parent_pos = ax.get_position()
    nrows = max(
        getattr(gi, "row_index", 0) for gi in genomic_intervals
    ) + 1
    row_height = parent_pos.height / nrows * (1 - 2 * row_pad)

    axes = []
    for genomic_interval in genomic_intervals:
        # work in start coordinates
        x0_rel = (genomic_interval.start - interval.start) / (interval.end - interval.start)
        x1_rel = (genomic_interval.end - interval.start) / (interval.end - interval.start)

        new_axes_width = parent_pos.width * (x1_rel - x0_rel)
        new_axes_height = row_height
        new_axes_x = parent_pos.x0 + (x0_rel * parent_pos.width)
        r = getattr(genomic_interval, "row_index", 0)
        new_axes_y = parent_pos.y0 + ((nrows - 1 - r) + row_pad) * (parent_pos.height / nrows)

        new_ax = ax.get_figure().add_axes([new_axes_x, new_axes_y, new_axes_width, new_axes_height])
        new_ax.set_xticks([])
        new_ax.set_yticks([])
        clear_spines(new_ax)

        axes.append(new_ax)
    return axes


class RowElement:
    """An interval in a `Row`, widened by `pad` on each side; linked to its neighbors."""
    def __init__(self, interval, prev=None, next=None, pad=0):
        self.interval = interval
        self.start = interval.start - pad
        self.end = interval.end + pad
        self.prev = prev
        self.next = next


class Row:
    """One row of `pack_rows`: non-overlapping elements as a linked list sorted by start."""
    def __init__(self, i):
        self.i = i
        self.first = None
        self.last = None

    def add(self, e):
        """Insert element `e` if it overlaps no element of the row; returns 1 if added, 0 otherwise."""
        if self.first is None:
            e.prev = None
            e.next = None
            self.first = self.last = e
            return 1

        curr = self.first
        while curr and curr.start < e.start:
            curr = curr.next

        if curr is None:
            if self.last.end < e.start:
                e.prev = self.last
                e.next = None
                self.last.next = e
                self.last = e
                return 1
            else:
                return 0

        prev = curr.prev
        if prev is None:
            if e.end < curr.start:
                e.prev = None
                e.next = curr
                curr.prev = e
                self.first = e
                return 1
            else:
                return 0

        if prev.end < e.start and curr.start > e.end:
            e.prev = prev
            e.next = curr
            prev.next = e
            curr.prev = e
            return 1

        return 0


def pack_rows(intervals: List[GenomicInterval], pad=5):
    """
    Assign intervals to rows so that intervals in a row don't overlap (greedy, first row that fits).

    Parameters
    ----------
    intervals : list of GenomicInterval
        Intervals to pack; not modified.
    pad : int, default=5
        Each interval is widened by `pad` bp on both sides before checking overlap.

    Returns
    -------
    row_indices : dict
        Interval -> row index.
    intervals : list of GenomicInterval
        Copies of the intervals with a `row_index` field, in the input order.
    """
    rows: List[Row] = []
    row_indices = {}
    curr_row = -1

    result_intervals = []
    for interval in intervals:
        e = RowElement(interval, pad=pad)

        placed = False

        for r in rows:
            if r.add(e):
                placed = True
                break

        if not placed:
            curr_row += 1
            r = Row(curr_row)
            r.add(e)
            rows.append(r)
        
        row_indices[e.interval] = r.i
        interval_copy = interval.copy()
        interval_copy.row_index = r.i
        result_intervals.append(interval_copy)

    assert len(row_indices) == len(intervals)
    return row_indices, result_intervals
