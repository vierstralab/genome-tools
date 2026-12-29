import os, string
import functools
import numpy as np

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Circle

from fontTools.ttLib import TTFont
from fontTools.pens.basePen import BasePen

from shapely.geometry import Polygon as ShapelyPolygon, MultiPolygon, GeometryCollection
from shapely.ops import unary_union
from shapely.geometry.polygon import orient

from genome_tools.plotting.colors.cm import VOCAB_COLOR_MAPS
from genome_tools.data.pwm import relative_info_content, delta_energy, reverse_complement_pwm


class RingPen(BasePen):
    """
    Records glyph outlines as a list of rings (each ring = list of (x,y) points, closed).
    Cubic curves are approximated by line segments (no forced min segment count).
    """
    def __init__(self, glyphSet, approximation_scale):
        super().__init__(glyphSet)
        self.rings = []
        self.cur = []
        self.approximation_scale = float(approximation_scale)

    def _moveTo(self, p):
        if self.cur:
            self.rings.append(self.cur)
            self.cur = []
        self.cur = [p]

    def _lineTo(self, p):
        self.cur.append(p)

    def _get_bezier_point(self, t, start, p1, p2, p3):
        x = (1 - t)**3 * start[0] + 3 * (1 - t)**2 * t * p1[0] + 3 * (1 - t) * t**2 * p2[0] + t**3 * p3[0]
        y = (1 - t)**3 * start[1] + 3 * (1 - t)**2 * t * p1[1] + 3 * (1 - t) * t**2 * p2[1] + t**3 * p3[1]
        return (x, y)

    def _curve_length(self, start, p1, p2, p3, steps=10):
        length = 0.0
        last = start
        for k in range(1, steps + 1):
            t = k / steps
            cur = self._get_bezier_point(t, start, p1, p2, p3)
            length += np.linalg.norm(np.array(cur) - np.array(last))
            last = cur
        return length

    def _curveToOne(self, p1, p2, p3):
        start = self.cur[-1] if self.cur else (0.0, 0.0)
        num_segments = int(self._curve_length(start, p1, p2, p3) * self.approximation_scale)

        if num_segments <= 0:
            self.cur.append(p3)
            return

        for i in range(1, num_segments + 1):
            t = i / num_segments
            self.cur.append(self._get_bezier_point(t, start, p1, p2, p3))

    def _closePath(self):
        if self.cur and self.cur[0] != self.cur[-1]:
            self.cur.append(self.cur[0])
        if self.cur:
            self.rings.append(self.cur)
        self.cur = []

    def get_rings(self):
        if self.cur:
            self._closePath()
        return self.rings


def standardize_rings(rings, preserve_aspect_ratio=False):
    """
    Normalize glyph rings so that vertical extent is exactly 1.
    Horizontal extent is either scaled proportionally or independently.
    """
    pts = [p for r in rings for p in r]
    if not pts:
        return rings

    xs, ys = zip(*pts)
    minx, maxx = min(xs), max(xs)
    miny, maxy = min(ys), max(ys)

    w = maxx - minx
    h = max(maxy - miny, 1e-3)
    
    if h == 1e-3:
        return rings

    sy = 1.0 / h

    if preserve_aspect_ratio:
        sx = sy
    else:
        sx = 1.0 / w if w > 0 else sy

    cx = (minx + maxx) / 2.0
    cy = miny

    return [
        [((x - cx) * sx + 0.5, (y - cy) * sy) for x, y in ring]
        for ring in rings
    ]


def signed_area(ring):
    """
    Signed area: >0 means CCW, <0 means CW (for typical coordinate systems).
    Works if ring is closed or not.
    """
    n = len(ring)
    if n < 3:
        return 0.0
    s = 0.0
    for i in range(n - 1):
        x1, y1 = ring[i]
        x2, y2 = ring[i + 1]
        s += x1 * y2 - x2 * y1
    if ring[0] != ring[-1]:
        x1, y1 = ring[-1]
        x2, y2 = ring[0]
        s += x1 * y2 - x2 * y1
    return 0.5 * s

def _valid_ring(r):
    if len(r) < 4:
        return False
    # remove duplicates
    uniq = set(r)
    if len(uniq) < 3:
        return False
    return True

def rings_to_geometry_winding(rings, repair_invalid=True, try_swap_if_empty=True):
    """
    Build a SINGLE geometry from rings using winding:
        G = union(pos_winding) - union(neg_winding)

    Returns Polygon/MultiPolygon/GeometryCollection.
    """
    pos, neg = [], []
    for r in rings:
        if not _valid_ring(r):
            continue
        p = ShapelyPolygon(r)
        if repair_invalid and (not p.is_valid):
            p = p.buffer(0)
        if p.is_empty:
            continue
        (pos if signed_area(r) > 0 else neg).append(p)

    if not pos and not neg:
        return GeometryCollection()

    Upos = unary_union(pos) if pos else GeometryCollection()
    Uneg = unary_union(neg) if neg else GeometryCollection()

    g = Upos.difference(Uneg)

    # Some fonts flip winding convention; optionally try swapping once.
    if try_swap_if_empty and g.is_empty and (not Upos.is_empty or not Uneg.is_empty):
        g2 = Uneg.difference(Upos)
        if (not g2.is_empty) and (g2.area > g.area):
            g = g2

    # Normalize for stable export/path building (outer CCW, holes CW)
    if g.geom_type == "Polygon":
        g = orient(g, sign=1.0)
    elif g.geom_type == "MultiPolygon":
        g = MultiPolygon([orient(p, sign=1.0) for p in g.geoms])

    return g


def get_glyph_geometry(char, glyph_set, approximation_scale, **kwargs):
    pen = RingPen(glyph_set, approximation_scale=approximation_scale)
    glyph_set[char].draw(pen)
    rings = standardize_rings(pen.get_rings(), **kwargs)
    return rings_to_geometry_winding(rings)


def get_letter_geometries(font_name, letters=None, **kwargs):
    """
    dict: char -> shapely geometry
    """
    font = TTFont(font_name) if os.path.isfile(font_name) else TTFont(font_manager.findfont(font_name))
    glyph_set = font.getGlyphSet()
    out = {}

    for ch in glyph_set:
        out[ch] = get_glyph_geometry(ch, glyph_set, **kwargs)

    if letters is not None:
        letters_set = set(x for x in letters)
        if letters_set - set(out.keys()):
            missing = letters_set - set(out.keys())
            raise ValueError(f"Font {font_name} is missing glyphs for: {missing}")
    return out


class LetterGeometries(dict):
    """
    dict: glyph name -> shapely geometry, built on first use and kept.
    Building a glyph takes milliseconds; building every glyph of a font takes seconds.
    """
    def __init__(self, font_name, **kwargs):
        super().__init__()
        self._font = TTFont(font_name) if os.path.isfile(font_name) else TTFont(font_manager.findfont(font_name))
        self._glyph_set = self._font.getGlyphSet()
        self._kwargs = kwargs

    def __missing__(self, ch):
        if ch not in self._glyph_set:
            raise KeyError(f"Font {self._font.reader.file.name} is missing glyph {ch!r}")
        geom = self[ch] = get_glyph_geometry(ch, self._glyph_set, **self._kwargs)
        return geom


required_symbols = string.ascii_uppercase + string.ascii_lowercase

default_font = "Arial"
default_approximation_scale = 0.02  # line segments per font unit of curve length


def _ring_to_path(ring):
    pts = list(ring)
    if not pts:
        return [], []
    if pts[0] != pts[-1]:
        pts.append(pts[0])

    verts = [(pts[0][0], pts[0][1])]
    codes = [Path.MOVETO]
    for x, y in pts[1:]:
        verts.append((x, y))
        codes.append(Path.LINETO)

    # CLOSEPOLY wants a final vertex
    verts.append((pts[0][0], pts[0][1]))
    codes.append(Path.CLOSEPOLY)
    return verts, codes


def geometry_to_path(geom):
    """
    Convert Shapely Polygon/MultiPolygon into one compound Path:
    includes exteriors and interiors (holes).
    """
    if geom.is_empty:
        return Path([], [])

    verts, codes = [], []

    def add_polygon(poly):
        nonlocal verts, codes
        v, c = _ring_to_path(list(poly.exterior.coords))
        verts += v; codes += c
        for interior in poly.interiors:
            v, c = _ring_to_path(list(interior.coords))
            verts += v; codes += c

    if geom.geom_type == "Polygon":
        add_polygon(geom)
    elif geom.geom_type == "MultiPolygon":
        for poly in geom.geoms:
            add_polygon(poly)
    else:
        return Path([], [])

    return Path(verts, codes)


def transform_path(path, width_scale=1.0, height_scale=1.0, x_offset=0.0, y_offset=0.0):
    """
    Standardized glyph is in ~[0,1]x[0,1].
    Scale x about 0.5, scale y about 0 (same behavior as your original y*height + y_offset).
    """
    if path.vertices.size == 0:
        return path
    v = path.vertices.copy()
    v[:, 0] = (v[:, 0] - 0.5) * width_scale + 0.5 + x_offset
    v[:, 1] = v[:, 1] * height_scale + y_offset
    return Path(v, path.codes)


def add_geometry_to_axis(ax, geom, color, x, y, height, width_scale=1.0):
    path = geometry_to_path(geom)
    path = transform_path(path, width_scale=width_scale, height_scale=height, x_offset=x, y_offset=y)

    patch = PathPatch(path, facecolor=color, edgecolor="none", linewidth=0)

    ax.add_patch(patch)
    return patch

@functools.lru_cache(maxsize=None)
def get_geoms(font, preserve_aspect_ratio=False, approximation_scale=default_approximation_scale):
    """Letter geometries of a font, one cached instance per (font, preserve_aspect_ratio, approximation_scale)."""
    return LetterGeometries(font, preserve_aspect_ratio=preserve_aspect_ratio, approximation_scale=approximation_scale)


default_letter_geoms = get_geoms(default_font)


def plot_letter(letter, x, y, height=1.0, width=1.0, preserve_aspect_ratio=False,
                vocab="dna", color=None, font=default_font, approximation_scale=default_approximation_scale, ax=None):
    """
    Draw a letter as a filled glyph.

    Parameters
    ----------
    letter : str
        Letter to draw.
    x, y : float
        Lower left corner, data units.
    height, width : float, default=1.0
        Letter size, data units.
    font : str, default='Arial'
        Font name (matplotlib font manager).
    preserve_aspect_ratio : bool, default=False
        Keep the glyph width/height ratio of the font instead of stretching letters to the box.
    approximation_scale : float, default=0.02
        Line segments per font unit of curve length used to approximate glyph outlines.
    vocab : str, default='dna'
        Letter colors, name in `VOCAB_COLOR_MAPS`; ignored if `color` is given.
    color : color, optional
        Letter color.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on; the current axes if not given.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if ax is None:
        ax = plt.gca()

    geoms = get_geoms(font, preserve_aspect_ratio=preserve_aspect_ratio, approximation_scale=approximation_scale)

    geom = geoms[letter]
    if color is None:
        color = VOCAB_COLOR_MAPS[vocab].get(letter, "black")

    add_geometry_to_axis(ax, geom, color, x, y, height, width_scale=width)
    return ax


def plot_variant_alleles(variant_interval, ax=None, vocab="dna", shift=0.5, width_scale=1.0, font=default_font,
                         preserve_aspect_ratio=False, approximation_scale=default_approximation_scale):
    """
    Draw the alleles of an SNV at its position: ref shifted up and alt shifted down.
    Letters are not clipped to the axes.

    Parameters
    ----------
    variant_interval : VariantInterval
        SNV to draw; x position is its start.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on; the current axes if not given.
    vocab : str or dict, default='dna'
        Letter colors: name in `VOCAB_COLOR_MAPS` or {letter: color}.
    shift : float, default=0.5
        Vertical shift of each allele from 0, in letter heights.
    width_scale : float, default=1.0
        Letter width, data units.
    font : str, default='Arial'
        Font name (matplotlib font manager).
    preserve_aspect_ratio : bool, default=False
        Keep the glyph width/height ratio of the font instead of stretching letters to the box.
    approximation_scale : float, default=0.02
        Line segments per font unit of curve length used to approximate glyph outlines.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if ax is None:
        ax = plt.gca()
    if isinstance(vocab, str):
        vocab = VOCAB_COLOR_MAPS[vocab]
    geoms = get_geoms(font, preserve_aspect_ratio=preserve_aspect_ratio, approximation_scale=approximation_scale)
    for allele, y in [(variant_interval.ref.upper(), shift), (variant_interval.alt.upper(), -shift)]:
        patch = add_geometry_to_axis(ax, geoms[allele], vocab.get(allele, "black"), variant_interval.start, y, 1.0,
                                     width_scale=width_scale)
        patch.set_clip_on(False)
    return ax


def plot_allele_marker(allele, ax=None, marker='letter', circle_size=0.9, letter_size=0.5, font='IBM Plex Mono', vocab='dna'):
    """
    Draw an allele as a marker filling the axes.

    Parameters
    ----------
    allele : str
        Allele letter.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on (the marker fills it); the current axes if not given.
    marker : {'letter', 'circle'}, default='letter'
        'letter': the letter in a white circle; 'circle': a circle filled with the allele color.
    circle_size : float, default=0.9
        Circle diameter, fraction of the axes.
    letter_size : float, default=0.5
        Letter size, fraction of the axes.
    font : str, default='IBM Plex Mono'
        Letter font.
    vocab : str or dict, default='dna'
        Allele colors: name in `VOCAB_COLOR_MAPS` or {letter: color}.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if ax is None:
        ax = plt.gca()
    if isinstance(vocab, str):
        vocab = VOCAB_COLOR_MAPS[vocab]
    circ = Circle(
        (0.5, 0.5),
        0.5 * circle_size,
        facecolor='white' if marker == 'letter' else vocab.get(allele, 'grey'),
        edgecolor='k',
        linewidth=0.3,
        transform=ax.transAxes,
        clip_on=False,
    )
    ax.add_patch(circ)
    ax.set_aspect('equal', adjustable='box')
    if marker == 'letter':
        plot_letter(
            letter=allele,
            x=0.0,
            y=(1 - letter_size) / 2,
            height=letter_size,
            width=letter_size,
            preserve_aspect_ratio=True,
            color=vocab.get(allele, 'black'),
            font=font,
            ax=ax,
        )
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.0)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.axis('off')
    return ax


def seq_plot(
        letter_heights: np.ndarray,
        ax=None,
        vocab="dna",
        offset=0,
        width_scale=1.0,
        font=default_font,
        preserve_aspect_ratio=False,
        approximation_scale=default_approximation_scale,
        geoms=None,
        placeholder=None,
        variant_interval=None,
        variant_kwargs=None,
    ):
    """
    Draw letters from a matrix of letter heights (sequence logo), starting at x = `offset`.

    Parameters
    ----------
    letter_heights : np.ndarray
        (length, n_letters) matrix, columns in the order of `vocab`; negative heights are drawn below 0.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on; the current axes if not given.
    vocab : str or dict, default='dna'
        Letters and their colors: name in `VOCAB_COLOR_MAPS` or {letter: color}.
    offset : float, default=0
        x of the first position.
    width_scale : float, default=1.0
        Letter width, data units.
    font : str, default='Arial'
        Font name (matplotlib font manager).
    preserve_aspect_ratio : bool, default=False
        Keep the glyph width/height ratio of the font instead of stretching letters to the box.
    approximation_scale : float, default=0.02
        Line segments per font unit of curve length used to approximate glyph outlines.
    geoms : LetterGeometries, optional
        Precomputed letter geometries (`get_geoms`); built from the font args if not given.
    placeholder : str, optional
        Letter drawn in black at positions where all heights are 0 (e.g. 'N').
    variant_interval : VariantInterval, optional
        SNV within the sequence; its alleles are drawn at its position instead of the letters there
        (see `plot_variant_alleles`).
    variant_kwargs : dict, optional
        Passed to `plot_variant_alleles` (e.g. `vocab`, `shift`); defaults to the sequence's `vocab`
        and font args. Ignored without `variant_interval`.

    Returns
    -------
    matplotlib.axes.Axes
    """
    variant_idx = None
    if variant_interval is not None:
        if not variant_interval.is_snv:
            raise ValueError(f"variant_interval must be an SNV, got {variant_interval.to_ucsc()} {variant_interval.ref}>{variant_interval.alt}")
        variant_idx = variant_interval.start - offset
        if not 0 <= variant_idx < len(letter_heights):
            raise ValueError(f"variant_interval {variant_interval.to_ucsc()} is outside the sequence ({offset}-{offset + len(letter_heights)})")
        letter_heights = letter_heights.copy()
        letter_heights[variant_idx] = 0

    if geoms is None:
        geoms = get_geoms(
            font,
            preserve_aspect_ratio=preserve_aspect_ratio,
            approximation_scale=approximation_scale
        )

    if ax is None:
        ax = plt.gca()

    if isinstance(vocab, str):
        vocab = VOCAB_COLOR_MAPS[vocab]

    letters = list(vocab.keys())
    assert letter_heights.shape[1] == len(letters)

    max_pos_h = 0.0
    min_neg_h = 0.0

    for x_pos, heights in enumerate(letter_heights):
        y_pos = 0.0
        y_neg = 0.0

        for h, letter in sorted(zip(heights, letters)):
            if h == 0:
                continue
            geom = geoms[letter]
            col = vocab[letter]

            if h > 0:
                add_geometry_to_axis(ax, geom, col, x_pos + offset, y_pos, h,
                                     width_scale=width_scale)
                y_pos += h
            else:
                add_geometry_to_axis(ax, geom, col, x_pos + offset, y_neg, h,
                                     width_scale=width_scale)
                y_neg += h

        max_pos_h = max(max_pos_h, y_pos)
        min_neg_h = min(min_neg_h, y_neg)

    if placeholder is not None:
        all_zero_pos = np.sum(letter_heights, axis=1) == 0
        if variant_idx is not None:
            all_zero_pos[variant_idx] = False
        for x_pos in np.where(all_zero_pos)[0]:
            add_geometry_to_axis(
                geom=geoms[placeholder],
                x=x_pos + offset,
                y=0,
                height=1,
                width_scale=width_scale,
                ax=ax,
                color='k'
            )

    ax.set_xlim(left=offset, right=len(letter_heights) + offset)
    ax.set_ylim(bottom=min_neg_h, top=max_pos_h)

    if variant_interval is not None:
        variant_kwargs = {
            'vocab': vocab, 'width_scale': width_scale, 'font': font,
            'preserve_aspect_ratio': preserve_aspect_ratio, 'approximation_scale': approximation_scale,
            **(variant_kwargs or {})
        }
        plot_variant_alleles(variant_interval, ax=ax, **variant_kwargs)
    return ax


def plot_motif_logo(pfm: np.ndarray, ax=None, offset=-0.5, rc=False, type="relative_info", **kwargs):
    """
    Plot a motif logo from a position frequency matrix, starting at x = `offset`.

    Parameters
    ----------
    pfm : np.ndarray
        (4, length) position frequency matrix, rows A, C, G, T.
    ax : matplotlib.axes.Axes, optional
        Axes to draw on; the current axes if not given.
    offset : float, default=-0.5
        x of the first position.
    rc : bool, default=False
        Plot the reverse complement.
    type : {'relative_info', 'delta_energy', None}, default='relative_info'
        Letter heights: information content, delta energy, or None to plot the matrix values as is
        (e.g. a PWM or attributions; negative values are drawn below 0).
    **kwargs
        Passed to `seq_plot` (e.g. `vocab`, `font`).

    Returns
    -------
    matplotlib.axes.Axes
    """
    if rc:
        pfm = reverse_complement_pwm(pfm)
    if type == "relative_info":
        letter_heights = relative_info_content(pfm.T)
    elif type == "delta_energy":
        letter_heights = delta_energy(pfm.T)
    elif type is None:
        letter_heights = pfm.T
    else:
        raise ValueError(f"Unknown motif plot type: {type}. Expected 'relative_info', 'delta_energy' or None")
    return seq_plot(letter_heights, ax=ax, offset=offset, **kwargs)
