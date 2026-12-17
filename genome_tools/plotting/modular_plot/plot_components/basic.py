from genome_tools.plotting.utils import clear_spines
from genome_tools.plotting import signal_plot
from genome_tools.plotting.gene_annotation import gene_annotation_plot
from genome_tools.plotting.ideogram import ideogram_plot
from genome_tools.plotting.utils import clear_spines


from genome_tools.plotting.modular_plot import IntervalPlotComponent, uses_loaders

from genome_tools.plotting.modular_plot.loaders.basic import IdeogramLoader, GencodeLoader, SignalLoader, FigwigSignalLoader, SegmentsLoader, SegmentsTabixLoader, SegmentsBigBedLoader

from .abstract import SegmentPlotComponent


class EmptyComponent(IntervalPlotComponent):
    """
    Placeholder class to use as Plot component without modifying the ax
    
    Returns: `matplotlib.axes.Axes`
    """
    def _plot(self, data, ax, **kwargs):
        return ax

@uses_loaders(IdeogramLoader)
class IdeogramComponent(IntervalPlotComponent):
    """Render a chromosome ideogram at the interval position.

    Loaders: `IdeogramLoader`

    Required loader args:
    - `ideogram_data`: pre-loaded ideogram data (see `genome_tools.plotting.ideogram.read_ideogram`)

    Plot kwargs passed to `genome_tools.plotting.ideogram.ideogram_plot`, e.g.
    `pos_kwargs`: style of the red line at the interval start (default `{'color': 'red', 'lw': 0.5}`)

    Returns: `matplotlib.axes.Axes`
    """
    
    def _plot(self, data, ax, **kwargs):
        ideogram_plot(data.ideogram_data, data.interval.chrom, pos=data.interval.start, ax=ax, **kwargs)
        return ax


@uses_loaders(GencodeLoader)
class GencodeComponent(IntervalPlotComponent):
    """Plot GENCODE gene annotations overlapping the interval.

    Loaders: `GencodeLoader`

    Required loader args:
    - `gencode_annotation_file`: path to a GENCODE GTF

    Plot kwargs:
    - `gene_symbol_exclude_regex`: regex to exclude labels (default provided)
    - additional kwargs are passed to `genome_tools.plotting.gene_annotation.gene_annotation_plot`:
      `color`, `lw` for the genes, overrides per part (`utr_kwargs`, `cds_kwargs`, `strand_kwargs`),
      `label_kwargs`, flags `show_strand`, `show_labels`

    Returns: `matplotlib.axes.Axes`
    """
    def _plot(self, data, ax, gene_symbol_exclude_regex=r'^ENSG|^MIR|^LINC|.*-AS.*', **kwargs):
        try:
            gene_annotation_plot(
                data.interval,
                data.gencode_annotation_file,
                ax=ax,
                gene_symbol_exclude_regex=gene_symbol_exclude_regex,
                **kwargs
            )
        except ValueError:
            self.logger.warning("No gene annotations found for the interval.")
        ax.set_xticks([])
        ax.set_yticks([])
        clear_spines(ax)
        return ax


@uses_loaders(SignalLoader)
class TrackComponent(IntervalPlotComponent):
    """Plot a continuous per-base signal track (e.g. DNase density) over an interval.

    Loaders: `SignalLoader`

    Required loader args (via `SignalLoader`):
    - `signal_file`: path to a BigWig file. NaNs are replaced with 0.

    Plot kwargs passed to `genome_tools.plotting.signal_plot`, e.g.
    `color`, `lw`, `fill`. Set y-limits on the returned axes.

    Subclasses that keep this `_plot` and only swap loaders
    (`FigwigTrackComponent`, `PredictedSignalComponent`) need a loader that sets
    `data.signal` to a 1D array of length `len(interval)`.

    Example:
        TrackComponent(signal_file='sample.normalized_density.bw',
                       height=0.5, margins=(0.05, 0.1), color='tab:blue')

    Returns: `matplotlib.axes.Axes`
    """
    def _plot(self, data, ax, **kwargs):
        signal_plot(data.interval, data.signal, ax=ax, **kwargs)
        return ax


FigwigTrackComponent = TrackComponent.with_loaders(
    FigwigSignalLoader,
    new_class_name='FigwigTrackComponent',
    doc="""Plot one track of a figwig (.fw) file over an interval.

    Same as `TrackComponent`, but the signal is read from a multi-track figwig
    file (https://github.com/jmschrei/figwig, requires python >= 3.10).

    Loaders: `FigwigSignalLoader`

    Required loader args:
    - `figwig_file`: path to the .fw file
    - `track`: name of the track to plot

    Plot kwargs passed to `genome_tools.plotting.signal_plot`

    Example:
        FigwigTrackComponent(figwig_file='samples.fw', track='AG80080',
                             height=0.5, color='tab:blue')

    Returns: `matplotlib.axes.Axes`
    """
)


SegmentBedComponent = SegmentPlotComponent.with_loaders(
    SegmentsLoader,
    new_class_name='SegmentBedComponent',
    doc="""Plot the rows of a BED-like DataFrame overlapping the interval as segments.

    Loaders: `SegmentsLoader`

    Required loader args:
    - `segments_df`: pd.DataFrame with `#chr` or `chrom`, `start`, `end` columns

    Optional loader args:
    - `extra_columns`: columns kept as fields of the segments
    - `rectprops_columns`: columns used as per-segment rectangle properties (e.g. `color`)

    Plot kwargs passed to `genome_tools.plotting.segment_plot`

    Example:
        SegmentBedComponent(segments_df=peaks_df, height=0.1, color='tab:green')

    Returns: `matplotlib.axes.Axes`
    """
)


SegmentsTabixComponent = SegmentPlotComponent.with_loaders(
    SegmentsTabixLoader,
    new_class_name='SegmentsTabixComponent',
    doc="""Plot the records of a tabix-indexed BED file overlapping the interval as segments.

    Loaders: `SegmentsTabixLoader`

    Required loader args:
    - `tabix_file`: path or URL of the bgzipped, tabix-indexed file (.bed.gz)

    Optional loader args:
    - `tabix_column_names`: column names; if None, taken from the file's header line
    - `extra_columns`: columns kept as fields of the segments
    - `rectprops_columns`: columns used as per-segment rectangle properties (e.g. `color`)

    Plot kwargs passed to `genome_tools.plotting.segment_plot`

    Example:
        SegmentsTabixComponent(tabix_file='AG95384.peaks.fdr0.05.bed.gz',
                               height=0.1, color='tab:green')

    Returns: `matplotlib.axes.Axes`
    """
)


SegmentsBigBedComponent = SegmentPlotComponent.with_loaders(
    SegmentsBigBedLoader,
    new_class_name='SegmentsBigBedComponent',
    doc="""Plot the records of a bigBed file overlapping the interval as segments.

    Same as `SegmentsTabixComponent`, but reads a bigBed (.bb) file.

    Loaders: `SegmentsBigBedLoader`

    Required loader args:
    - `bigbed_file`: path or URL of the .bb file

    Optional loader args:
    - `use_item_rgb`: color each segment by its itemRgb field (default False)
    - `extra_columns`: columns kept as fields of the segments (named after the
      file's autoSql, see `genome_tools.data.extractors.BigBedExtractor`)
    - `rectprops_columns`: columns used as per-segment rectangle properties (e.g. `color`)

    Plot kwargs passed to `genome_tools.plotting.segment_plot`. BED12 fields
    (thickStart, thickEnd, blockSizes, chromStarts) are passed to the segments
    and drawn as in the UCSC browser (see `bed12_kwargs`, `min_width_points`).

    Example:
        SegmentsBigBedComponent(bigbed_file='AG95384.peaks.fdr0.05.bb',
                                height=0.1, use_item_rgb=True)

    Returns: `matplotlib.axes.Axes`
    """
)
