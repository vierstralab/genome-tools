from typing import List

import matplotlib.collections as mcollections
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms

from genome_tools import GenomicInterval

from .utils import pack_rows, format_axes_to_interval


def _infer_pad_bp(pad_points, interval, ax):
    trans_left = ax.transData + mtransforms.ScaledTranslation(
    -1 * pad_points / 72.0, 0, ax.figure.dpi_scale_trans
    )
    trans_right = ax.transData + mtransforms.ScaledTranslation(
        pad_points / 72.0, 0, ax.figure.dpi_scale_trans
    )
    x0 = ax.transData.inverted().transform(trans_left.transform((interval.start, 0)))[0]
    x1 = ax.transData.inverted().transform(trans_right.transform((interval.start, 0)))[0]
    pad_bp = (x1 - x0) // 2
    return pad_bp


def arrow(x, y_mid, height, dx, **interval_rectprops):
    tri = mpatches.Polygon(
        [
            (x + dx,          y_mid),
            (x, y_mid - height/2),
            (x, y_mid + height/2)
        ],
        closed=True,
        **interval_rectprops,
    )
    return tri
    

def _parse_bed_list(value):
    """BED12 list field ('1,2,3,' or a sequence) -> list of ints"""
    if isinstance(value, str):
        return [int(x) for x in value.split(",") if x]
    return [int(x) for x in value]


def _segment_blocks_and_parts(segment):
    """
    Blocks (start, end) and drawn parts (start, end, is_thick) of a segment.
    Uses BED12 fields of the segment if present (`thickStart`, `thickEnd`, `blockSizes`, `chromStarts`);
    otherwise the segment is one thick block.
    """
    thick_start = getattr(segment, "thickStart", segment.start)
    thick_end = getattr(segment, "thickEnd", segment.end)
    if hasattr(segment, "blockSizes") and hasattr(segment, "chromStarts"):
        blocks = sorted(
            (segment.start + block_start, segment.start + block_start + block_size)
            for block_start, block_size in zip(_parse_bed_list(segment.chromStarts), _parse_bed_list(segment.blockSizes))
        )
    else:
        blocks = [(segment.start, segment.end)]
    parts = []
    for block_start, block_end in blocks:
        for part_start, part_end, is_thick in [
            (block_start, min(block_end, thick_start), False),
            (max(block_start, thick_start), min(block_end, thick_end), True),
            (max(block_start, thick_end), block_end, False),
        ]:
            if part_end > part_start:
                parts.append((part_start, part_end, is_thick))
    return blocks, parts


def segment_plot(interval: GenomicInterval, segments: List[GenomicInterval], ax=None, color='k', rect_height=0.4,
                 pack=True, pad_points=1, pad_bp=None, min_width_points=0, show_strand=False, strand_kwargs={'size': 1},
                 bed12_kwargs={'gap_lw': 0.5}, **kwargs):
    """
    Plot segments as rectangles, packed into rows.

    Segments with BED12 fields (`thickStart`, `thickEnd`, `blockSizes`, `chromStarts`) are drawn
    as in the UCSC browser: blocks are `rect_height` tall inside thickStart-thickEnd and thinner
    outside, gaps between blocks are lines.

    Parameters
    ----------
    interval : GenomicInterval
        Plotted region (x limits).
    segments : list of GenomicInterval
        Segments to draw. Optional fields: `rectprops` (dict, overrides the rectangle properties
        for this segment), `is_reverse` (arrow direction), `summit` (drawn as a vertical tick),
        `row_index` (row, used when `pack=False`; set to 0 if missing).
    ax : matplotlib.axes.Axes, optional
        Axes to draw on; the current axes if not given.
    color : color, default='k'
        Segment color, fill and edge (rectangles have a 1 pt edge, `lw=0` removes it).
    rect_height : float, default=0.4
        Height of a segment, fraction of a row (0 < rect_height <= 1).
    pack : bool, default=True
        Pack overlapping segments into rows.
    pad_points : float, default=1
        Min gap between segments in a row when packing, in points.
    pad_bp : int, optional
        Min gap between segments in a row, in bp; overrides `pad_points`.
    min_width_points : float, default=0
        Rectangles narrower than this (points) are widened around their center, so that short
        blocks stay visible when zoomed out.
    show_strand : bool, default=False
        Draw a strand arrow (triangle) at the 3' end of each segment (at the start if `is_reverse`).
    strand_kwargs : dict, default={'size': 1}
        Strand arrow style. By default an arrow has the properties of its segment (color etc.).
        `size`: arrow length in `rect_height` (1 if left out); other keys are passed to
        `matplotlib.patches.Polygon` and override the segment's properties.
        E.g. `{'size': 2}` for twice longer arrows, `{'color': 'k', 'size': 0.5}` for short black
        arrows on any segment color.
    bed12_kwargs : dict, default={'gap_lw': 0.5}
        BED12 drawing, keys left out keep their defaults: `thin_rect_height` (height outside
        thickStart-thickEnd, default `rect_height / 2`), `gap_lw` (line width of gaps, default 0.5).
    **kwargs
        Other `matplotlib.patches.Rectangle` properties, e.g. `lw=0`, `alpha`.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if not ax:
        ax = plt.gca()

    assert 0 < rect_height <= 1
    rect_pad = (1 - rect_height) / 2
    bed12_kwargs = bed12_kwargs or {}
    thin_rect_height = bed12_kwargs.get('thin_rect_height', rect_height / 2)
    gap_lw = bed12_kwargs.get('gap_lw', 0.5)
    strand_kwargs = dict(strand_kwargs or {})  # copy: 'size' is popped
    arrow_size = strand_kwargs.pop('size', 1)

    rectprops = {'color': color, **kwargs}

    ax.set_xlim(interval.start, interval.end)
    min_width_bp = _infer_pad_bp(min_width_points, interval, ax)

    if pack:
        if pad_bp is None:
            pad_bp = _infer_pad_bp(pad_points, interval, ax)

        _, segments = pack_rows(segments, pad=pad_bp)
    else:
        for segment in segments:
            if not hasattr(segment, "row_index"):
                segment.row_index = 0
    summit_lines = []
    gap_lines = []
    patches = []
    for segment in segments:
        start, end, row_index = segment.start, segment.end, segment.row_index
        interval_rectprops = rectprops.copy()
        interval_rectprops.update(getattr(segment, "rectprops", {}))
        blocks, parts = _segment_blocks_and_parts(segment)
        for part_start, part_end, is_thick in parts:
            height = rect_height if is_thick else thin_rect_height
            if part_end - part_start < min_width_bp:
                part_center = (part_start + part_end) / 2
                part_start, part_end = part_center - min_width_bp / 2, part_center + min_width_bp / 2
            patches.append(
                mpatches.Rectangle(
                    (part_start, row_index + (1 - height) / 2), part_end - part_start, height, **interval_rectprops
                )
            )
        for (_, prev_end), (next_start, _) in zip(blocks[:-1], blocks[1:]):
            if next_start > prev_end:
                gap_lines.append(
                    mlines.Line2D(
                        [prev_end, next_start],
                        [row_index + 0.5, row_index + 0.5],
                        color=interval_rectprops.get("facecolor", interval_rectprops["color"]),
                        lw=gap_lw,
                    )
                )
        if show_strand:
            if segment.is_reverse:
                arrow_patch = arrow(
                    x=start,
                    y_mid=row_index + 0.5,
                    height=rect_height,
                    dx=-rect_height * arrow_size,
                    **{**interval_rectprops, **strand_kwargs}
                )
            else:
                arrow_patch = arrow(
                    x=end,
                    y_mid=row_index + 0.5,
                    height=rect_height,
                    dx=rect_height * arrow_size,
                    **{**interval_rectprops, **strand_kwargs}
                )
            patches.append(arrow_patch)
            
        if hasattr(segment, "summit"):
            summit_lines.append(
                mlines.Line2D(
                    [segment.summit, segment.summit],
                    [row_index + rect_pad - rect_height * 0.2, row_index + rect_pad + rect_height * 1.2],
                    color="k",
                    lw=0.25,
                )
        )

    pc = mcollections.PatchCollection(patches, match_original=True)
    ax.add_collection(pc)

    for line in gap_lines + summit_lines:
        ax.add_line(line)

    ax.set_ylim(
        min([segment.row_index for segment in segments], default=0),
        max([segment.row_index for segment in segments], default=0) + 1
    )
    ax.invert_yaxis()

    # ax.yaxis.set_ticks(np.array(list(set(row_idxs)))+0.5)
    # ax.yaxis.set_ticklabels([])

    format_axes_to_interval(ax, interval)

    return ax
