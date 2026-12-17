import numpy as np
from typing import List

import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.offsetbox import AnnotationBbox, TextArea, HPacker

from genome_tools import VariantInterval, GenomicInterval
from genome_tools.plotting.colors.cm import get_vocab_color
from genome_tools.plotting import segment_plot
from genome_tools.plotting.sequence import plot_allele_marker
from genome_tools.plotting.utils import format_axes_to_interval, pack_rows, add_axes_at_intervals

from genome_tools.plotting.modular_plot import IntervalPlotComponent, uses_loaders
from genome_tools.plotting.modular_plot.loaders.variant import (
    FinemapLoader,
    AggregatedCAVLoader,
    PerSampleCAVLoader,
    ReadsLoader,
    AllelicReadsLoader,
    VariantGenotypeLoader,
    VariantIntervalLoader,
    GroupsByGenotypeLoader
)
from genome_tools.plotting.modular_plot.loaders.basic import GroupsDataLoader
from genome_tools.plotting.modular_plot.plot_components.sequence import MotifHitsComponent


VariantDdgMotifHitsComponent = MotifHitsComponent.with_loaders(
    VariantIntervalLoader,
    *MotifHitsComponent.__required_loaders__,
    new_class_name="VariantDdgMotifHitsComponent",
)

# TODO fix other components
class LolipopVariantsComponent(IntervalPlotComponent):
    """
    A vertical plot component that plots single base pair objects
    within a genomic interval.
    self.plot accepts a data object with 'positions' and 'values' fields
    to plot them on the x-axis and y-axis, respectively as scatter points
    and vertical lines from the x-axis.

    kwargs are passed to the scatter plot function.
    """
    def _plot(self, data, ax, **kwargs):
        self.plot_single_bp_objects(data.positions, data.values, data.interval, ax=ax, **kwargs)
        return ax
    
    @staticmethod
    def plot_single_bp_objects(variant_intervals, interval, abs_es=True, ax=None, s=1.0, **kwargs):
        if ax is None:
            ax = plt.gca()

        positions = [v.pos - 0.5 for v in variant_intervals]
        values = [v.value for v in variant_intervals]
        if abs_es:
            values = [abs(v) for v in values]
        colors = [getattr(v, 'color', 'k') for v in variant_intervals]
        annotations = [getattr(v, 'annotation', None) for v in variant_intervals]

        ax.scatter(x=positions, y=values, s=s, c=colors, **kwargs)
        for val, pos, annotation, color in zip(values, positions, annotations, colors):
            ax.plot([pos, pos], [0, val], lw=0.5, color=color)
            if annotation is not None:
                ax.text(s=annotation, x=pos + (interval.end - interval.start) * 0.01,
                        y=val, fontsize=5, ha='left', va='center')
        if all(val >= 0 for val in values):
            ax.set_ylim(0, max(values) * 1.1)
        return ax
    
    @staticmethod
    def annotate_variant_alleles(variant_intervals, ax=None, box_alignment=(0.5, -0.6), **kwargs):
        if ax is None:
            ax = plt.gca()

        for v in variant_intervals:
            x = v.pos - 0.5
            y = v.value
            a1, a2 = v.ref, v.alt

            text_areas = []
            for text, color in zip([a1, '/', a2], [get_vocab_color(a1, 'dna'), 'k', get_vocab_color(a2, 'dna')]):
                text_area = TextArea(text, textprops=dict(color=color, fontsize=5, ha='center', va='center'))
                text_areas.append(text_area)
            
            hp = HPacker(children=text_areas, align="bottom", pad=0, sep=1)
            ab = AnnotationBbox(hp, (x, y), frameon=False, box_alignment=box_alignment, xycoords='data', **kwargs)
            ax.add_artist(ab)
            
        return ax



@uses_loaders(FinemapLoader)
class FinemapComponent(LolipopVariantsComponent):
    def _plot(self, data, ax, **kwargs):
        data.positions = data.unique_finemap_df['start'] + 0.5
        data.values = data.unique_finemap_df['pip']
        return super().plot(data, ax, **kwargs)


@uses_loaders(AggregatedCAVLoader)
class CAVComponent(LolipopVariantsComponent):
    """CAV effect sizes as lollipops, with the alleles of each variant drawn above it.

    Plot kwargs:
    - `abs_es`: plot absolute effect sizes
    - other kwargs are passed to `matplotlib.offsetbox.AnnotationBbox` (the alleles)

    Returns: `matplotlib.axes.Axes`
    """

    def _plot(self, data, ax, abs_es=True, **kwargs):

        self.plot_single_bp_objects(
            data.cavs_intervals,
            data.interval,
            abs_es=abs_es,
            ax=ax
        )
        self.annotate_variant_alleles(data.cavs_intervals, ax=ax, **kwargs)
        max_value = max(data.cavs_intervals, key=lambda x: x.value).value
        ax.set_ylim(0, max(max_value * 1.2, 2.0))
        ax.set_xticks([])
        ax.set_ylabel("CAV\neffect size")
        return ax
    

NonAggregatedCAVComponent = CAVComponent.with_loaders(PerSampleCAVLoader, new_class_name="NonAggregatedCAVComponent")

@uses_loaders(GroupsDataLoader, ReadsLoader)
class CutcountsComponent(IntervalPlotComponent):
    """Cut counts as bars, one panel per track of `data.cutcount_tracks` (one per allele).

    Plot kwargs:
    - `vocab`: colors of the alleles
    - `window`: running mean window, bp
    - other kwargs are passed to `ax.bar`

    Returns: tuple (ax, list of per-track axes)
    """

    def _plot(self, data, ax: plt.Axes, vocab='dna', window=1, **kwargs):
        from hotspot3.connectors.bottleneck import BottleneckWrapper

        tracks = data.cutcount_tracks
        bn = BottleneckWrapper()

        # Total reads for labeling
        tot_reads = sum(t["cutcounts"].sum() for t in tracks)

        # Plotting
        gs = gridspec.GridSpecFromSubplotSpec(
            len(tracks),
            1,
            subplot_spec=ax.get_subplotspec(), 
            hspace=0.25
        )
        ax.axis("off")
        fig = ax.get_figure()

        axes = []
        x = np.arange(data.interval.start, data.interval.end) + 0.5

        for i, track in enumerate(tracks):
            
            cuts: np.ndarray = track["cutcounts"]
            aggregated_cuts = bn.centered_running_nanmean(cuts, window=window)
            allele: str = track["allele"]

            ax_bar = fig.add_subplot(gs[i, :])
            ax_bar.bar(
                x,
                aggregated_cuts,
                width=1,
                color=get_vocab_color(allele, vocab),
                label=f"{allele}: {cuts.sum()} ({round(cuts.sum() / tot_reads * 100, 2)}%)",
                **kwargs
            )
            ax_bar.xaxis.set_visible(False)
            format_axes_to_interval(ax_bar, data.interval, axis='x')
            axes.append(ax_bar)
        return ax, axes


AllelicCutcountsComponent = CutcountsComponent.with_loaders(VariantIntervalLoader, VariantGenotypeLoader, GroupsByGenotypeLoader, AllelicReadsLoader, new_class_name="AllelicCutcountsComponent")


@uses_loaders(VariantIntervalLoader, VariantGenotypeLoader, GroupsByGenotypeLoader, AllelicReadsLoader)
class AllelicReadsComponent(IntervalPlotComponent):
    """Plot the reads overlapping a variant, packed in rows and colored by the allele they carry,
    optionally with the allele of each read marked at the variant position (`allele_marker`).

    Reads are loaded only from the samples chosen by their genotype at the variant: `groups`
    sets which genotypes (homozygous `AA`/`BB` by default, `["AB"]` for heterozygous samples).
    The genotypes are read dynamically from a VCF, hence `genotypes_vcf_path` and `indiv_id` in `samples_metadata`.
    To give the samples directly, without a VCF, use `SampleAllelicReadsComponent`.

    Loaders:
    - `VariantIntervalLoader`: the variant (`variant_interval`)
    - `VariantGenotypeLoader`: genotypes of all samples in the interval, read from a VCF
    - `GroupsByGenotypeLoader`: chooses the samples with one of `groups` genotypes at the variant
    - `AllelicReadsLoader`: reads at the variant from the CRAM files of the chosen samples

    Required loader args:
    - `variant_interval`: `VariantInterval` (SNV) inside the plotted interval
    - `genotypes_vcf_path`: VCF with genotypes, sample names are `indiv_id`
    - `samples_metadata`: pd.DataFrame indexed by sample_id with `indiv_id` and `cram_file` (CRAM/BAM path)

    Optional loader args:
    - `groups`: genotypes of the samples to load reads from (default `["AA", "BB"]`,
      homozygous samples); `groups=["AB"]` for heterozygous samples

    Plot kwargs:
    - `subsample_reads`: int, plot at most this many reads, randomly chosen with `subsample_seed` (42).
      Default None: all reads
    - `max_distance_to_read_ends`: int, bp. Drop reads with an end further than this from the
      variant, to hide long reads that stretch the plot. Default None: all reads
    - `pad_bp`: min gap between reads in a row, bp (5)
    - `allele_marker`: mark the allele of each read at the variant: `'letter'` (the letter in a
      white circle), `'circle'` (a circle filled with the allele color) or None (default, no marker)
    - `allele_marker_kwargs`: dict passed to `genome_tools.plotting.sequence.plot_allele_marker`
      (`circle_size`, `letter_size`, `font`)
    - additional kwargs are passed to `genome_tools.plotting.segment_plot` (e.g. `rect_height`, `show_strand=True`, `strand_kwargs`)

    Example:
        AllelicReadsComponent(height=0.5, groups=['AB'], subsample_reads=50,
                              genotypes_vcf_path='genotypes.vcf.gz', allele_marker='letter')

    Returns: (`matplotlib.axes.Axes`, list of the marker axes, empty without `allele_marker`)
    """

    def _plot(self, data, ax, subsample_reads=None, subsample_seed=42, max_distance_to_read_ends=None, pad_bp=5, allele_marker=None, allele_marker_kwargs=None, **kwargs):
        if allele_marker not in (None, 'letter', 'circle'):
            raise ValueError(f"allele_marker is expected to be 'letter', 'circle' or None. Got {allele_marker!r}")
        if allele_marker_kwargs is None:
            allele_marker_kwargs = {}
        reads: List[GenomicInterval] = data.reads
        variant_interval: VariantInterval = data.variant_interval

        if max_distance_to_read_ends is not None:
            reads = [
                read for read in reads
                if (
                    abs(read.start - variant_interval.start) <= max_distance_to_read_ends
                    and abs(read.end - variant_interval.end) <= max_distance_to_read_ends
                )
            ]
        for r in reads:
            r.rectprops = dict(color=get_vocab_color(r.base, 'dna', default='grey'))

        if subsample_reads is not None and len(reads) > subsample_reads:
            rng = np.random.default_rng(seed=subsample_seed)
            idx = rng.choice(len(reads), size=subsample_reads, replace=False)
            idx.sort()
            reads = [reads[i] for i in idx]

        _, reads = pack_rows(reads, pad=pad_bp)
        segment_plot(data.interval, reads, pack=False, ax=ax, **kwargs)
        ax.set_yticks([])
        ax.axis('off')

        if allele_marker is None or len(reads) == 0:
            return ax, []

        nrows = max(read.row_index for read in reads) + 1
        dx_bp = self.frac_axis_height_to_bp_x(
            frac=1.0 / nrows,
            ax=ax,
        )

        letter_intervals = [
            GenomicInterval(
                chrom=variant_interval.chrom,
                start=variant_interval.start + 0.5 - dx_bp / 2.0,
                end=variant_interval.end + 0.5 + dx_bp / 2.0,
                row_index=read.row_index,
                base=read.base,
            ) for read in reads
        ]

        # Add axes for markers
        letter_axes = add_axes_at_intervals(
            letter_intervals,
            data.interval,
            row_pad=0.0,
            ax=ax,
        )
        for letter_interval, letter_ax in zip(letter_intervals, letter_axes):
            plot_allele_marker(letter_interval.base, ax=letter_ax, marker=allele_marker, **allele_marker_kwargs)
        return ax, letter_axes

    @staticmethod
    def frac_axis_height_to_bp_x(frac, ax):
        fig = ax.figure
        fig.canvas.draw_idle()

        bbox = ax.get_window_extent()
        height_px = bbox.height
        disp_len_px = frac * height_px

        x0, x1 = ax.get_xlim()
        x_ref = 0.5 * (x0 + x1)
        y0, y1 = ax.get_ylim()
        y_ref = 0.5 * (y0 + y1)

        trans = ax.transData
        inv   = trans.inverted()

        p0_disp = trans.transform((x_ref, y_ref))
        p1_disp = (p0_disp[0] + disp_len_px, p0_disp[1])

        (x1_data, _) = inv.transform(p1_disp)

        dx_bp = x1_data - x_ref
        return dx_bp


SampleAllelicReadsComponent = AllelicReadsComponent.with_loaders(
    VariantIntervalLoader,
    GroupsDataLoader,
    AllelicReadsLoader,
    new_class_name='SampleAllelicReadsComponent',
    doc="""Plot the reads overlapping a variant in the given samples, colored by the allele they carry.

    Same plot as `AllelicReadsComponent`, but the samples are given as `groups_data`
    instead of being chosen by genotype, so no VCF is needed.

    Loaders: `VariantIntervalLoader`, `GroupsDataLoader`, `AllelicReadsLoader`

    Required loader args:
    - `variant_interval`: `VariantInterval` (SNV) inside the plotted interval
    - `groups_data`: pd.Series indexed by sample_id, the samples to load reads from; values are
      their genotypes at the variant ('AA', 'AB' or 'BB'). Reads of both alleles are plotted
      whatever the genotype; it only sets which allele cut counts `AllelicReadsLoader` keeps
      (used by `AllelicCutcountsComponent`, not by this plot)
    - `samples_metadata`: pd.DataFrame indexed by sample_id with `cram_file` (CRAM/BAM path)

    Plot kwargs:
    - `subsample_reads`: int, plot at most this many reads, randomly chosen with `subsample_seed` (42).
      Default None: all reads
    - `max_distance_to_read_ends`: int, bp. Drop reads with an end further than this from the
      variant, to hide long reads that stretch the plot. Default None: all reads
    - `pad_bp`: min gap between reads in a row, bp (5)
    - `allele_marker`: mark the allele of each read at the variant: `'letter'` (the letter in a
      white circle), `'circle'` (a circle filled with the allele color) or None (default, no marker)
    - `allele_marker_kwargs`: dict passed to `genome_tools.plotting.sequence.plot_allele_marker`
      (`circle_size`, `letter_size`, `font`)
    - additional kwargs are passed to `genome_tools.plotting.segment_plot` (e.g. `rect_height`, `show_strand=True`, `strand_kwargs`)

    Example:
        SampleAllelicReadsComponent(height=0.5, groups_data=pd.Series({'AG79953': 'AB'}),
                                    samples_metadata=samples_metadata, show_strand=True)

    Returns: (`matplotlib.axes.Axes`, list of the marker axes, empty without `allele_marker`)
    """
)
