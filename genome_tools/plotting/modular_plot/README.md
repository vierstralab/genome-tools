# Modular Plot Framework
The modular plot framework provides a flexible, composable system for creating complex genomic interval visualizations. It separates data loading from plotting logic, enabling reusable components that can be easily combined and configured. Details on individual components along with examples are in [Available Plot Components](#available-plot-components).

Example notebooks (public regulome data): [`examples/Debugging.ipynb`](examples/Debugging.ipynb) (what is set, what will be loaded, what was loaded) and [`examples/SetLoaderAndPlotKwargs.ipynb`](examples/SetLoaderAndPlotKwargs.ipynb) (an example for each level where loader args and plot kwargs can be set).

Using plot components to plot model predictions and peak calls: the [vinson tutorials](https://github.com/vierstralab/vinson/tree/main/tutorials) ([predicted vs true signal](https://github.com/vierstralab/vinson/blob/main/tutorials/2.Predict_density.ipynb), [attributions and motif hits](https://github.com/vierstralab/vinson/blob/main/tutorials/3.Interpretation.ipynb)) and regulome figure notebooks: [hotspot3](https://github.com/vierstralab/regulome/blob/master/Figure1.index/hotspot3.ipynb), [per-sample](https://github.com/vierstralab/regulome/blob/master/Figure7.SequenceModel/SeqModel.PerSampleDHSValidation.ipynb) and [cell-selective](https://github.com/vierstralab/regulome/blob/master/Figure7.SequenceModel/SeqModel.CellSelectiveValidation.ipynb) DHS validation, [between-species predictions](https://github.com/vierstralab/regulome/blob/master/Figure8.SpeciesPrediction/SeqModel.BetweenSpeciesPredictions.ipynb), [mouse tracks](https://github.com/vierstralab/regulome/blob/master/Figure8.SpeciesPrediction/SeqModel.CellSelective.tracks_mouse.ipynb).

## Table of contents
- [Key concepts](#key-concepts)
- [Basic functionality](#basic-functionality)
  - [Quick start](#quick-start)
  - [Two-step workflow (load then plot)](#two-step-workflow-load-then-plot)
  - [Different intervals for components](#different-intervals-for-components)
  - [Adding connectors](#adding-connectors)
  - [(Not fully tested) Parallel Data Loading](#not-fully-tested-parallel-data-loading)
- [Available Plot Components](#available-plot-components)
  - [Basic Components](#basic-components)
  - [Sequence Components](#sequence-components)
  - [Footprint components](#footprint-components)
  - [Variant components](#variant-components)
  - [Prediction components](#prediction-components)
  - [hotspot3 components](#hotspot3-components)
  - [DHS components](#dhs-components)
- [Overriding loader parameters](#overriding-loader-parameters)
- [Debugging Data Loading](#debugging-data-loading)
- [Accessing Component Axes](#accessing-component-axes)
  - [Using the same component multiple times](#using-the-same-component-multiple-times)
- [Developing your own components](#developing-your-own-components)

# Key concepts
- **IntervalPlotter**: The main orchestrator that manages components and creates figures

- **IntervalPlotComponent**: A plot component that renders data for a genomic interval

- **PlotDataLoader**: A data loader that fetches and processes data for components

- **DataBundle**: A container that holds data passed between loaders and components

# Basic functionality
## Quick start

```python
from genome_tools import GenomicInterval
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.basic import (
    IdeogramComponent,
    GencodeComponent,
    TrackComponent,
)
from genome_tools.plotting.ideogram import read_ideogram

# Define the genomic interval to visualize
interval = GenomicInterval('chr1', 1_350_000, 1_400_000)

signal_file = 'https://regulome.altius.org/data/per_sample/AG95384/AG95384.normalized_density.bw'
gencode_file = 'https://resources.altius.org/~sabramov/collaborations/vinson/examples/gencode.v49.basic.annotation.sorted.gff3.gz'
ideogram_file = 'http://hgdownload.cse.ucsc.edu/goldenpath/hg38/database/cytoBandIdeo.txt.gz'

# Define plot components with their heights and margins
plot_components = [
    IdeogramComponent(height=0.1, margins=0),
    GencodeComponent(height=0.2, margins=0),
    TrackComponent(height=0.5, margins=(0.1, 0.1)),
]

# Create the plotter
plotter = IntervalPlotter(
    plot_components,
    signal_file=signal_file,  # Required by TrackComponent
    gencode_annotation_file=gencode_file,  # Required by GencodeComponent
    ideogram_data=read_ideogram(ideogram_file),  # Required by IdeogramComponent (pre-loaded object)
)

# Plot in one step (load data + plot)
data, axes = plotter.plot(
    interval,
    fig_width=3
)
```
![PlotExample1](example_images/PlotExample1.png)

## Two-step workflow (load then plot)

For more control, separate data loading from plotting:

```python
# Step 1: Load data
data = plotter.get_interval_data(
    interval,
)

# Step 2: Plot the data
axes = plotter.plot_interval(data, fig_width=3)
```
![PlotExample1](example_images/PlotExample1.png)

This is useful when you want to either cache data for interactive exploration
or debug data loading separately from plotting

## Plotting into an existing figure

By default `plot_interval()` creates a new figure. Pass `subplot_spec` (e.g. a cell of
your gridspec) to place the components into that region of an existing figure instead.
`fig_width`, `fig_height` and `height_scale` are ignored in this case.

```python
fig = plt.figure(figsize=(8, 4))
outer_gs = fig.add_gridspec(1, 2)
other_ax = fig.add_subplot(outer_gs[0, 0])

axes = plotter.plot_interval(data, subplot_spec=outer_gs[0, 1])
```

## Different intervals for components

Components can visualize different genomic intervals using `interval_key`:

```python
# Components with different interval keys
plot_components = [
    IdeogramComponent(height=0.1, interval_key='gene', margins=0),
    GencodeComponent(height=0.2, interval_key='gene', margins=0),
    TrackComponent(height=0.3, interval_key='zoomed'),
]

plotter = IntervalPlotter(
    plot_components,
    signal_file=signal_file,
    gencode_annotation_file=gencode_file,
    ideogram_data=read_ideogram(ideogram_file),
)

# Provide a dict of intervals
intervals = {
    'gene': GenomicInterval('chr1', 1_350_000, 1_400_000),
    'zoomed': GenomicInterval('chr1', 1_385_000, 1_395_000),  # Zoomed in
}

data, axes = plotter.plot(
    intervals,
)
```
![PlotExample2](example_images/PlotExample2.png)

## Adding connectors

Connect components with lines or shaded areas to highlight specific regions:

```python
# Plot the interval
data, axes = plotter.plot(intervals)
highlight_interval = intervals['zoomed'].zoom(2)

# Add an area connector highlighting a regulatory region
plotter.plot_connector(
    axes,
    interval=highlight_interval,
    end_component='TrackComponent',
    type='area',
    alpha=0.2,
    extend_to_top=False,
    extend_to_bottom=True,
)

plotter.plot_connector(
    axes,
    interval=highlight_interval,
    end_component='TrackComponent',
    type='line',
    ls='--',
    linewidth=0.5,
    c='grey',
    extend_to_bottom=True,
)

# Add line connectors at specific positions
plotter.plot_connector(
    axes,
    positions=[1_388_000, 1_389_000],
    extend_to_bottom=True,
    extend_to_top=False,
    type='line',
    c='red'
)
```
![PlotExample3](example_images/PlotExample3.png)

**Connector types:**
- `'area'` - Shaded region between two x-coordinates (requires `interval` or `positions=[start, end]`)
- `'line'` - Vertical lines at specific positions (requires `positions=[x1, x2, ...]`, `interval` gets converted to `[x1, x2]`)

## (Not fully tested) Parallel Data Loading

For large datasets or slow loaders, enable parallel processing:

```python
data, axes = plotter.plot(
    interval,
    n_cpus=4,  # Use up to 4 processes for data loading (one per component)
    loaders_kwargs=dict(),  # runtime loader arguments, if any
)

# or, in the two-step workflow
data = plotter.get_interval_data(interval, n_cpus=4)  # runtime loader arguments go to **kwargs
```

**Note:** Due to multiprocessing overhead, parallel loading may be slower for fast loaders. Best for I/O-bound operations.
In a script (not a notebook), call it under `if __name__ == '__main__':`, otherwise worker processes started with `spawn` (default on macOS and Windows) fail to start.

# Available Plot Components

## Basic Components

### **IdeogramComponent**
Displays chromosome ideogram with cytobands.

**Loaders:** `IdeogramLoader`

**Required arguments:**
- `ideogram_data` dict: Result of `genome_tools.plotting.ideogram.read_ideogram()`

**Example:**
```python
from genome_tools.plotting.modular_plot.plot_components.basic import IdeogramComponent
from genome_tools.plotting.ideogram import read_ideogram

ideogram_file = 'http://hgdownload.cse.ucsc.edu/goldenpath/hg38/database/cytoBandIdeo.txt.gz'
IdeogramComponent(
    height=0.1,
    margins=(0.1, 0.0),
    ideogram_data=read_ideogram(ideogram_file),
)
```

![IdeogramComponent](example_images/IdeogramComponent.png)
### **GencodeComponent**
Plots gene annotations from a tabix-indexed GENCODE annotation file (e.g. GFF3).

**Loaders:** `GencodeLoader`

**Required arguments:**
- `gencode_annotation_file` (str): Path or URL of the GENCODE annotation file

**Optional plotting arguments:**
- `gene_symbol_exclude_regex` (str): Regex to exclude certain gene symbols (default: `r'^ENSG|^MIR|^LINC|.*-AS.*'`)

**Example:**
```python
from genome_tools.plotting.modular_plot.plot_components.basic import GencodeComponent

gencode_file = 'https://resources.altius.org/~sabramov/collaborations/vinson/examples/gencode.v49.basic.annotation.sorted.gff3.gz'
GencodeComponent(
    height=0.3,
    margins=(0.05, 0.05),
    gencode_annotation_file=gencode_file,
    gene_symbol_exclude_regex=r'^ENSG',  # Exclude Ensembl IDs
)
```
![GencodeComponent](example_images/GencodeComponent.png)

### **TrackComponent**
Plots signal track from bigWig files.

**Loaders:** `SignalLoader`

**Required arguments:**
- `signal_file` (str): Path to bigwig file

**Example:**
```python
from genome_tools.plotting.modular_plot.plot_components.basic import TrackComponent
signal_file = 'https://regulome.altius.org/data/per_sample/AG95384/AG95384.normalized_density.bw'
TrackComponent(
    height=1.5,
    margins=(0.1, 0.1),
    signal_file=signal_file,
)
```
![TrackComponent](example_images/TrackComponent.png)

### **FigwigTrackComponent**
Same as `TrackComponent`, but plots one track of a multi-track [figwig](https://github.com/jmschrei/figwig) (`.fw`) file. Requires `pip install "genome-tools[figwig]"` (python >= 3.10).

**Loaders:** `FigwigSignalLoader`

**Required arguments:**
- `figwig_file` (str): Path to the `.fw` file
- `track` (str): Name of the track to plot

**Example:**
```python
from genome_tools.plotting.modular_plot.plot_components.basic import FigwigTrackComponent
FigwigTrackComponent(
    height=1.5,
    margins=(0.1, 0.1),
    figwig_file='samples.fw',
    track='AG95384',
)
```

### **SegmentBedComponent**
Plots the rows of a BED-like DataFrame as segments, packed into rows when they overlap.

**Loaders:** `SegmentsLoader`

**Required arguments:**
- `segments_df` (pd.DataFrame): `#chr` or `chrom`, `start`, `end` columns

**Optional arguments:**
- `extra_columns` (list): Columns kept as fields of the segments (a `summit` field is drawn as a line)
- `rectprops_columns` (list): Columns used as per-segment rectangle properties (e.g. `color`)

Plot kwargs are passed to `genome_tools.plotting.segment_plot` (`color`, `rect_height`, `pack`, ...).

**Example:**
```python
import pandas as pd
from genome_tools import GenomicInterval
from genome_tools.plotting import cm2inch
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.basic import SegmentBedComponent

segments_df = pd.DataFrame({
    'chrom': ['chr2', 'chr2', 'chr2'],
    'start': [60_489_000, 60_494_900, 60_498_100],
    'end': [60_491_000, 60_495_600, 60_498_600],
    'color': ['tab:blue', 'tab:orange', 'tab:orange'],
})
plotter = IntervalPlotter([
    SegmentBedComponent(
        height=cm2inch(0.3),
        segments_df=segments_df,
        rectprops_columns=['color'],  # per-segment colors
    ),
], width=cm2inch(12))
data, axes = plotter.plot(GenomicInterval.from_ucsc('chr2:60485000-60505000'))
```
![SegmentBedComponent](example_images/SegmentBedComponent.png)

### **SegmentsTabixComponent**
Same as `SegmentBedComponent`, but reads the segments overlapping the interval from a tabix-indexed file (`.bed.gz`).

**Loaders:** `SegmentsTabixLoader`

**Required arguments:**
- `tabix_file` (str): Path or URL of the bgzipped, tabix-indexed file

**Optional arguments:**
- `tabix_column_names` (list): Column names; if None, taken from the file's header line
- `extra_columns`, `rectprops_columns`: as in `SegmentBedComponent`

**Example:**
```python
from genome_tools import GenomicInterval
from genome_tools.plotting import cm2inch
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.basic import SegmentsTabixComponent

plotter = IntervalPlotter([
    SegmentsTabixComponent(
        height=cm2inch(0.3),
        tabix_file='https://regulome.altius.org/data/per_sample/AG95384/peaks/fdr0.05/AG95384.peaks.fdr0.05.bed.gz',
        extra_columns=['summit'],  # segments with a `summit` field get a line at the summit
        color='tab:green',
    ),
], width=cm2inch(12))
data, axes = plotter.plot(GenomicInterval.from_ucsc('chr2:60485000-60505000'))
```
![SegmentsTabixComponent](example_images/SegmentsTabixComponent.png)

### **SegmentsBigBedComponent**
Plots the records of a bigBed (`.bb`) file as segments, like `SegmentsTabixComponent` does for a tabix-indexed `.bed.gz`. Columns are named after the file's autoSql (see `BigBedExtractor`). BED12 records are drawn as in the UCSC browser: blocks are `rect_height` tall between thickStart and thickEnd and thinner outside, gaps between blocks are lines; `bed12_kwargs` sets `thin_rect_height` (default `rect_height / 2`) and `gap_lw` (default 0.5). `min_width_points` widens blocks narrower than that, e.g. 1 bp summits when zoomed out (plot kwargs of `segment_plot`).

**Loaders:** `SegmentsBigBedLoader`

**Required arguments:**
- `bigbed_file` (str): Path or URL of the `.bb` file

**Optional arguments:**
- `use_item_rgb` (bool): Color each segment by its itemRgb field (e.g. hotspot3 colors by FDR). Default False
- `extra_columns`, `rectprops_columns`: as in `SegmentBedComponent`

**Example:** hotspot3 hotspots at FDR 0.1%: blocks are the stretches passing the FDR, with 1 bp blocks at the ends.
```python
from genome_tools import GenomicInterval
from genome_tools.plotting import cm2inch
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.basic import SegmentsBigBedComponent

plotter = IntervalPlotter([
    SegmentsBigBedComponent(
        height=cm2inch(0.3),
        bigbed_file='https://regulome.altius.org/data/per_sample/AG95384/peaks/fdr0.001/AG95384.hotspots.fdr0.001.bb',
        use_item_rgb=True,
        lw=0,
        min_width_points=0.5,
    ),
], width=cm2inch(12))
data, axes = plotter.plot(GenomicInterval.from_ucsc('chr2:60494500-60499000'))
```
![SegmentsBigBedComponent](example_images/SegmentsBigBedComponent.png)


## Sequence Components

### **SequencePlotComponent**
Plots DNA sequence as colored nucleotides.

**Loaders:** `FastaLoader`, `OHESequenceLoader`

**Required arguments:**
- `fasta_file` (str): Path to genome FASTA file

**Optional loader arguments:**
- `variant_interval` (`genome_tools.VariantInterval`): SNV within the interval. Its alleles are drawn at its position instead of the reference base: ref shifted up, alt shifted down. Same argument as in [VariantDdgMotifHitsComponent](#variantddgmotifhitscomponent), so one `variant_interval` passed to `IntervalPlotter` is used by both

**Optional plotting arguments:**
- `vocab` (dict): Dictionary for vocabulary ({letter: color}). Expected order of keys is ACGT. E.g. `vocab = {x: 'k' for x in 'ACGT'}` to plot all letters as black
- `variant_kwargs` (dict): For the alleles of `variant_interval`, ignored without it: `vocab` (colors, default: the sequence `vocab`), `shift` (vertical shift in letter heights, default 0.5)

**Example:**
```python
from genome_tools import GenomicInterval
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.sequence import SequencePlotComponent

fasta_file = 'https://resources.altius.org/~sabramov/collaborations/vinson/examples/GRCh38_no_alts.fa'

plotter = IntervalPlotter([
    SequencePlotComponent(
        height=0.2,
        fasta_file=fasta_file,
    ),
])
data, axes = plotter.plot(GenomicInterval('chr1', 1_000_000, 1_000_020))
```
![SequencePlotComponent](example_images/SequencePlotComponent.png)

With a variant:
```python
from genome_tools import GenomicInterval, VariantInterval
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.sequence import SequencePlotComponent

fasta_file = 'https://resources.altius.org/~sabramov/collaborations/vinson/examples/GRCh38_no_alts.fa'

plotter = IntervalPlotter([
    SequencePlotComponent(
        height=0.2,
        fasta_file=fasta_file,
        variant_interval=VariantInterval('chr1', 1_000_010, 1_000_011, ref='C', alt='A'),
    ),
])
data, axes = plotter.plot(GenomicInterval('chr1', 1_000_000, 1_000_020))
```
![SequencePlotComponent with a variant](example_images/SequencePlotComponent_variant.png)

### Motif hits components
This section describes `MotifHitsComponent` and its derivatives with various motif selection criteria.

#### MotifHitsComponent
Base component that displays transcription factor motif hits as sequence logos.

**Loaders:** `AnnotationRegionsLoader`, `MotifHitsLoader`, `MotifHitsSelectorLoader`

**Required arguments:**
- `annotation_regions` (List[GenomicInterval]): Regions to search for motifs
- `motif_annotations_path` (str): Path to motif hits tabix file. Has a `motif_id` column
- `motif_meta` (pd.DataFrame): DataFrame with `motif_id` set as index 

**Optional loader arguments:**
- `min_motif_overlap`: Minimal overlap of motif hit and any annotation_region (default 0.9)
- `choose_by`: metric to sort motif hits by. This component has only basic `ΔG` scoring (default: 'dg')
- `motif_hits_threshold`: lower bound of metric (as defined by `choose_by`) (default: None)
- `n_top_hits`: # of top motif hits per annotation region. (default: 1)

**Optional plotting arguments:**
- `pack` (bool): Whether to pack overlapping motifs into non-overlapping rows (similar to `genome_tools.plotting.segment_plot`). Useful when extracting several motifs per region. (default: False)

**Example:** with the sequence on top (black letters)
```python
import pandas as pd
from genome_tools import GenomicInterval
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.sequence import SequencePlotComponent, MotifHitsComponent

fasta_file = 'https://resources.altius.org/~sabramov/collaborations/vinson/examples/GRCh38_no_alts.fa'
motif_annotations_path = 'https://resources.altius.org/~sabramov/collaborations/vinson/examples/moods_scans_ref.merged.sorted.bed.gz'   # tabix-indexed annotations. Motif hits at 1e-4 p-value
motif_meta_df = pd.read_table('https://resources.altius.org/~sabramov/collaborations/vinson/examples/motifs_meta.tsv').set_index('motif_id')
# PFM paths in the table are on the cluster; use their public copies
motif_meta_df['pfm'] = motif_meta_df['pfm'].str.replace('/home/jvierstra/public_html/', 'https://resources.altius.org/~jvierstra/')
min_motif_overlap = 0.8
n_top_hits = 2

interval = GenomicInterval('chr1', 1_000_000, 1_000_020)
annotation_regions = [interval]

plotter = IntervalPlotter([
    SequencePlotComponent(
        height=0.2,
        fasta_file=fasta_file,
        vocab={x: 'k' for x in 'ACGT'},  # black letters
    ),
    MotifHitsComponent(
        height=1.0,
        annotation_regions=annotation_regions,
        motif_annotations_path=motif_annotations_path,
        motif_meta=motif_meta_df,  # DataFrame indexed by motif_id with metadata
        pack=True,
        choose_by='dg',
        min_motif_overlap=min_motif_overlap,
        n_top_hits=n_top_hits,
    )
])
data, axes = plotter.plot(interval)
```
![MotifHitsComponent](example_images/MotifHitsComponent.png)

#### VariantDdgMotifHitsComponent
Extension of MotifHitsComponent. Has two alternative methods for choosing best motif hits -
`choose_by='ddg'` or `choose_by='concordant_ddg'`. The best motif hit is chosen based on the highest change in dg caused by a variant. For `concordant_ddg` the `variant_interval.value` is used for inferring the sign. 

**Loaders:** `VariantIntervalLoader`, `AnnotationRegionsLoader`, `MotifHitsLoader`, `MotifHitsSelectorLoader`

**Required loader arguments**
`variant_interval`: `genome_tools.VariantInterval` - variant interval based on which alleles and position the delta dg score is calculated. Should be within `data.interval`


**Example:** a C>A variant in the region of the [MotifHitsComponent](#motifhitscomponent) example: the motif hits whose dG changes the most. The same `variant_interval` draws the alleles in `SequencePlotComponent`.
```python
import pandas as pd
from genome_tools import GenomicInterval, VariantInterval
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.sequence import SequencePlotComponent
from genome_tools.plotting.modular_plot.plot_components.variant import VariantDdgMotifHitsComponent

fasta_file = 'https://resources.altius.org/~sabramov/collaborations/vinson/examples/GRCh38_no_alts.fa'
motif_annotations_path = 'https://resources.altius.org/~sabramov/collaborations/vinson/examples/moods_scans_ref.merged.sorted.bed.gz'
motif_meta_df = pd.read_table('https://resources.altius.org/~sabramov/collaborations/vinson/examples/motifs_meta.tsv').set_index('motif_id')
motif_meta_df['pfm'] = motif_meta_df['pfm'].str.replace('/home/jvierstra/public_html/', 'https://resources.altius.org/~jvierstra/')

interval = GenomicInterval('chr1', 1_000_000, 1_000_020)
variant_interval = VariantInterval('chr1', 1_000_010, 1_000_011, ref='C', alt='A')

plotter = IntervalPlotter([
    SequencePlotComponent(
        height=0.2,
        fasta_file=fasta_file,
        vocab={x: 'k' for x in 'ACGT'},  # black sequence
        variant_kwargs={'vocab': 'dna'},  # colored alleles
    ),
    VariantDdgMotifHitsComponent(
        height=1.0,
        annotation_regions=[interval],
        motif_annotations_path=motif_annotations_path,
        motif_meta=motif_meta_df,
        pack=True,
        choose_by='ddg',  # motif hits with the largest |dG(ref) - dG(alt)|
        min_motif_overlap=0.8,
        n_top_hits=2,
    )
], variant_interval=variant_interval)  # used by both components
data, axes = plotter.plot(interval)
plotter.plot_connector(axes, interval=variant_interval.gi(), type='area', color='red', alpha=0.2,
                       extend_to_top=True, extend_to_bottom=True)
```
![VariantDdgMotifHitsComponent](example_images/VariantDdgMotifHitsComponent.png)

#### Footprint-weighted motif hits

`FPWeightedMotifHitsComponent` (in `plot_components.footprint`) chooses motif hits weighted by TF protected nucleotides. See [FPWeightedMotifHitsComponent](#fpweightedmotifhitscomponent) in Footprint components.

#### Attribution-weighted motif hits

`AttributionsWeightedMotifHitsFromBatchComponent`, `AttributionsWeightedMotifHitsFromRegionComponent` and `AttributionsFromAnndataWeightedMotifHitsComponent` (in `plot_components.prediction`) choose motif hits weighted by vinson attributions. See [Prediction components](#prediction-components).

## Footprint components

### FootprintsIndexComponent
...

### PosteriorHeatmapComponent
...

### DifferentialFootprintsComponent
...

### DifferentialFootprintsByGenotypeComponent
...

### TFProtectedNucleotidesComponent
...

### FPWeightedMotifHitsComponent

Extension of MotifHitsComponent. Has an alternative method for choosing best motif hits -
`choose_by='weighted_dg'`. In this case heights of the TF protected nucleotides treated as per-position weights (see [TFProtectedNucleotidesComponent](#tfprotectednucleotidescomponent) for more details)

! Note: weighted_dg works only if motif hits *fully* overlap `data.interval`. The motif hits on the edges of the `data.interval` are filtered out.

**Loaders:** `GroupsDataLoader`, `PosteriorLoader`, `FastaLoader`, `ProtectedNucleotidesLoader`, `SequenceWeightsFromProtectedNucleotidesLoader`, `AnnotationRegionsLoader`, `MotifHitsLoader`, `MotifHitsSelectorLoader`

**Required loader arguments**

In addition to [MotifHitsComponent](#motifhitscomponent) required arguments: `groups_data`, `posterior_file`, `fasta_file`.

**Optional loader arguments**

In addition to [MotifHitsComponent](#motifhitscomponent) loader arguments the following options are available:
`protected_nuc_sample_ids`: subset of sample_ids to take into account when calculating protected nucleotides (useful when want to get protected nucleotides only for a subset of samples, e.g. a certain cell type). (default: None)


**Example:**
```python
from genome_tools.plotting.modular_plot.plot_components.footprint import FPWeightedMotifHitsComponent

FPWeightedMotifHitsComponent(
    ...FIXME
)
TODO: Add example
```


## Variant components

### CAVComponent
...

### NonAggregatedCAVComponent
...

### AllelicCutcountsComponent
...

### AllelicReadsComponent
Reads overlapping a variant, packed in rows and colored by the allele they carry, optionally with the allele of each read marked at the variant position. Samples are those with one of `groups` genotypes at the variant in a VCF.

**Loaders:** `VariantIntervalLoader`, `VariantGenotypeLoader`, `GroupsByGenotypeLoader`, `AllelicReadsLoader`

**Required arguments:** `variant_interval`, `genotypes_vcf_path`, `samples_metadata` (indexed by sample_id, with `indiv_id` and `cram_file`, the CRAM/BAM path)

**Optional arguments:** `groups` (`['AA', 'BB']`; `['AB']` for heterozygous samples); plot kwargs `subsample_reads` (int, max reads to plot; None, default: all), `subsample_seed` (42), `max_distance_to_read_ends` (int, bp; drops long reads; None, default: all), `allele_marker` (`'letter'`, `'circle'` or None, default), `allele_marker_kwargs`, `show_strand`, `strand_kwargs` (`size`, `color`, ...; see `segment_plot`)

### SampleAllelicReadsComponent
Same plot as `AllelicReadsComponent` for samples given directly, no VCF needed.

**Loaders:** `VariantIntervalLoader`, `GroupsDataLoader`, `AllelicReadsLoader`

**Required arguments:** `variant_interval`, `groups_data` (Series of the samples' genotype, e.g. `pd.Series({'AG79953': 'AB'})`; reads of both alleles are plotted whatever the genotype), `samples_metadata` (with `cram_file`)

**Example:**
```python
from genome_tools.plotting.modular_plot.plot_components.variant import SampleAllelicReadsComponent

SampleAllelicReadsComponent(
    height=0.5,
    groups_data=pd.Series({sample_id: 'AB'}),
    samples_metadata=samples_metadata,
    subsample_reads=15,
    show_strand=True,
    allele_marker='letter',
)
```

## Prediction components

Components that run a [vinson](https://github.com/vierstralab/vinson) model on the fly (requires `vinson` and `torch`). For these components used to plot vinson predictions and attributions, see the vinson tutorials [`2.Predict_density`](https://github.com/vierstralab/vinson/blob/main/tutorials/2.Predict_density.ipynb) (true vs predicted signal tracks) and [`3.Interpretation`](https://github.com/vierstralab/vinson/blob/main/tutorials/3.Interpretation.ipynb) (attribution logos, motif hits and connectors). All of them need `model_wrapper` ([`vinson.postprocessing.interpretation.ModelWrapper`](https://github.com/vierstralab/vinson/blob/main/src/vinson/postprocessing/interpretation.py)), which is usually passed once to `IntervalPlotter`.

### PredictedSignalComponent
Predicted signal for one sample. The model is run every `step` bp across the interval and predictions are interpolated to per-base resolution; plotted like `TrackComponent`.

**Loaders:** `BatchFromSteppedIntervalLoader`, `PredictedSignalLoader`

**Required arguments:** `sample_id`, `embeddings` (DataFrame indexed by sample_id), `fasta_file`, `model_wrapper`

**Optional arguments:** `step` (20), `genotype_file` (None), `interp1d_kind` ('linear')

### AttributionsFromBatchComponent
Per-nucleotide DeepLIFT/SHAP attributions as a sequence logo, for a single-example `batch` (e.g. from `vinson.inference.assemble_batch`). The component interval must overlap the model input (1344 bp); use a small interval (tens of bp).

**Loaders:** `BatchLoader`, `AttributionsLoader`, `AlignedAttributionsLoader`

**Required arguments:** `batch`, `model_wrapper`

**Optional arguments:** `n_shuffles` (20), `random_state` (42), `print_convergence_deltas` (False)

### AttributionsWeightedMotifHitsFromBatchComponent
Motif logos for the best motif hit in each of `annotation_regions`, computed from the same attributions. Use `choose_by='weighted_dg'` to rank hits by attribution-weighted dG.

**Loaders:** attribution loaders above + `AnnotationRegionsLoader`, `MotifHitsLoader`, `MotifHitsSelectorLoader`

**Required arguments:** `batch`, `model_wrapper`, `annotation_regions`, `motif_annotations_path`, `motif_meta`

**Optional arguments:** `choose_by` ('dg'), `n_top_hits` (1), `motif_hits_threshold` (None), `min_motif_overlap` (0.9); plot kwargs `pack`, `pad`

**Example** (from `3.Interpretation`):
```python
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.basic import TrackComponent, IdeogramComponent, GencodeComponent
from genome_tools.plotting.modular_plot.plot_components.prediction import (
    PredictedSignalComponent,
    AttributionsFromBatchComponent,
    AttributionsWeightedMotifHitsFromBatchComponent,
)

plot_components = [
    IdeogramComponent(interval_key='big', height=0.03, margins=0),
    GencodeComponent(interval_key='big', height=0.05, margins=(0, 0.02)),
    TrackComponent(name='TrueSignal', interval_key='big', signal_file=bw_file,
                   color='tab:blue', height=0.1, margins=(0, 0.05)),
    PredictedSignalComponent(name='PredictedSignal', interval_key='big', sample_id=sample_id,
                             color='tab:orange', height=0.1, margins=(0, 0.05)),
    AttributionsFromBatchComponent(interval_key='small', height=0.06, margins=0, n_shuffles=100),
    AttributionsWeightedMotifHitsFromBatchComponent(interval_key='small', height=0.06, margins=0,
                                                    n_shuffles=100, motif_annotations_path=motif_annotations_path),
]

plotter = IntervalPlotter(
    plot_components,
    ideogram_data=idg,
    model_wrapper=model_wrapper,
    motif_meta=motif_metadata,
    fasta_file=fasta_file,
    gencode_annotation_file=gencode_annotation_file,
)

data = plotter.get_interval_data(
    {'big': interval.zoom(-7), 'small': interval.zoom(10)},
    batch=assemble_batch(sample_id, interval=interval, embeddings=embeddings, fasta=fasta_file),
    embeddings=embeddings,
    annotation_regions=annotation_regions,
)
axes = plotter.plot_interval(data)
```

Variants of the same components:
- `PredictedSignalFromBatchComponent` — predicted signal from a pre-built `batch`
- `AttributionsFromRegionComponent` / `AttributionsWeightedMotifHitsFromRegionComponent` — build a single-example batch centered on the interval from `sample_id`, `embeddings`, `fasta_file`
- `BetweenSpeciesAlignedAttributionsFromBatchComponent` / `...WeightedMotifHitsFromBatchComponent` — map attributions to another species' coordinates through a `BetweenSpeciesMap` built with `BetweenSpeciesMap.from_maf` from a MAF file of the region (output of `hal2maf`).

## hotspot3 components

Components for inspecting [hotspot3](https://github.com/vierstralab/hotspot3) peak calls (requires `hotspot3`), in `plot_components.hotspot3`. Files in `debug/` are written to the hotspot3 output directory and are not in the regulome release, so components that need them require a local hotspot3 run.

| Component | Shows | Required arguments |
|---|---|---|
| `DensityAndBackgroundComponent` | normalized density, colored above the background (dotted line, shaded) | `signal_file` (`{id}.normalized_density.bw`), `background_bw` (`{id}.background.bw`) |
| `SignalAndMeanBGComponent` | the same for per-base cut counts and the fitted background threshold | `cutcounts_tabix_file` (`{id}.cutcounts.bed.gz`), `chrom_sizes` (`pd.DataFrame` indexed by chromosome with a `len` column), `parquet_bg_file` (`debug/{id}.fit_params.parquet`); optional `mappable_bases_tabix` (hotspot3 `--mappable_bases` file) |
| `SmoothedSignalAndMeanBGComponent` | `SignalAndMeanBGComponent` plus the smoothed signal used for peak calling | as above + `smoothed_signal_parquet` (`debug/{id}.smoothed_signal.parquet`) |
| `FdrComponent` | -log10 FDR with the `fdr_tr` threshold and stretches above it in red | `signal_file` (`debug/{id}.fdrs.parquet`), `column='log10_fdr'`; plot kwarg `fdr_tr` (0.001) |

Example usages of all of them (browser shots, peak delineation) are in the hotspot3 figures notebook [`vierstralab/regulome/Figure1.index/hotspot3.ipynb`](https://github.com/vierstralab/regulome/blob/master/Figure1.index/hotspot3.ipynb).

Example with the hotspot3 output of a sample on regulome (online files): normalized density colored above the background (dotted line), hotspots (purple) and peaks (green) at FDR 0.1%, 1% and 5%, in the colors of hotspot3's bigBed files (darker for stricter FDR).

```python
import matplotlib.pyplot as plt
from genome_tools import GenomicInterval
from genome_tools.plotting import cm2inch
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.basic import SegmentsTabixComponent
from genome_tools.plotting.modular_plot.plot_components.hotspot3 import DensityAndBackgroundComponent

base = 'https://regulome.altius.org/data/per_sample/AG95384'
density_bw = f'{base}/AG95384.normalized_density.bw'
background_bw = f'{base}/peaks/AG95384.background.bw'

fdrs = {'0.001': '0.1%', '0.01': '1%', '0.05': '5%'}
cmap = plt.get_cmap('tab20c')
components = [
    DensityAndBackgroundComponent(name='DensityAndBackground', signal_file=density_bw, background_bw=background_bw,
                                  height=cm2inch(1.2), axes_kwargs=dict(ylim=(0, 4), yticks=[0, 2, 4])),
]
for kind, first_color in [('hotspots', 12), ('peaks', 8)]:
    for i, fdr in enumerate(fdrs):
        components.append(
            SegmentsTabixComponent(
                name=f'{kind}_fdr{fdr.replace(".", "_")}',
                tabix_file=f'{base}/peaks/fdr{fdr}/AG95384.{kind}.fdr{fdr}.bed.gz',
                height=cm2inch(0.3),
                margins=(cm2inch(0.4) if i == 0 else cm2inch(0.05), 0),  # gap between groups, tight within
                color=cmap(first_color + i),
                rect_height=0.8,
            )
        )

plotter = IntervalPlotter(components, width=cm2inch(12))
data, axes = plotter.plot(GenomicInterval.from_ucsc('chr2:60485000-60505000'))
axes.DensityAndBackground.tick_params(labelsize='small')
for ax, label in zip(axes[1:], [*fdrs.values()] * 2):
    ax.set_ylabel(label, rotation=0, ha='right', va='center', fontsize='small')
for name, ax in [('Hotspots', axes.hotspots_fdr0_01), ('Peaks', axes.peaks_fdr0_01)]:
    ax.text(-0.09, 0.5, name, transform=ax.transAxes, ha='right', va='center', rotation=90, fontsize='small')
```
![DensityAndBackgroundComponent](example_images/DensityAndBackgroundComponent.png)

The same plot from the bigBed (`.bb`) files of the release with `SegmentsBigBedComponent`: colors are taken from the itemRgb of the files. Peaks are thin between their 1 bp start, summit (thick) and end blocks; hotspots show the stretches passing the FDR as blocks.
```python
import matplotlib.pyplot as plt
from genome_tools import GenomicInterval
from genome_tools.plotting import cm2inch
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.basic import SegmentsBigBedComponent
from genome_tools.plotting.modular_plot.plot_components.hotspot3 import DensityAndBackgroundComponent

base = 'https://regulome.altius.org/data/per_sample/AG95384'
density_bw = f'{base}/AG95384.normalized_density.bw'
background_bw = f'{base}/peaks/AG95384.background.bw'

fdrs = {'0.001': '0.1%', '0.01': '1%', '0.05': '5%'}
components = [
    DensityAndBackgroundComponent(name='DensityAndBackground', signal_file=density_bw, background_bw=background_bw,
                                  height=cm2inch(1.2), axes_kwargs=dict(ylim=(0, 4), yticks=[0, 2, 4])),
]
for kind in ['hotspots', 'peaks']:
    for i, fdr in enumerate(fdrs):
        components.append(
            SegmentsBigBedComponent(
                name=f'{kind}_fdr{fdr.replace(".", "_")}',
                bigbed_file=f'{base}/peaks/fdr{fdr}/AG95384.{kind}.fdr{fdr}.bb',
                use_item_rgb=True,  # colors stored in the file by hotspot3
                height=cm2inch(0.3),
                margins=(cm2inch(0.4) if i == 0 else cm2inch(0.05), 0),
                rect_height=0.6,
                bed12_kwargs={'thin_rect_height': 0.6},  # same height of thin and thick blocks
                lw=0,
                min_width_points=0.5,  # keep 1 bp blocks (summits, ends) visible when zoomed out
            )
        )

plotter = IntervalPlotter(components, width=cm2inch(12))
data, axes = plotter.plot(GenomicInterval.from_ucsc('chr2:60485000-60505000'))
axes.DensityAndBackground.tick_params(labelsize='small')
for ax, label in zip(axes[1:], [*fdrs.values()] * 2):
    ax.set_ylabel(label, rotation=0, ha='right', va='center', fontsize='small')
for name, ax in [('Hotspots', axes.hotspots_fdr0_01), ('Peaks', axes.peaks_fdr0_01)]:
    ax.text(-0.09, 0.5, name, transform=ax.transAxes, ha='right', va='center', rotation=90, fontsize='small')
```
![DensityAndBackgroundComponent bigBed](example_images/DensityAndBackgroundComponent_bigbed.png)

## DHS components

### DHSIndexComponent
Displays DHS index regions as genomic segments.

**Loaders:** `DHSIndexLoader`

**Required arguments:**
- `dhs_index` (pd.DataFrame): DHS index rows within interval

**Optional arguments:**
- `extra_columns`, `rectprops_columns`: as in [SegmentBedComponent](#segmentbedcomponent)

**Example:** core regions (`core_start`-`core_end`) of the DHSs of the regulome DHS index. The index is saved as a table next to the anndata (`human_reference_dhs_meta.tsv.gz`, the same as its `var`), faster to read than the anndata.
```python
import pandas as pd
from genome_tools import GenomicInterval
from genome_tools.plotting import cm2inch
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.dhs import DHSIndexComponent

# download it locally to speed it up
dhs_meta = pd.read_table(
    'https://regulome.altius.org/data/latest_release/human/consensus_dhs/human_reference/human_reference_dhs_meta.tsv.gz',
    low_memory=False,  # nmf_* columns are empty for some DHSs
)

# core region of each DHS (core_end is the last base, 0-based: +1 for a half-open end)
dhs_cores = dhs_meta.assign(start=dhs_meta['core_start'], end=dhs_meta['core_end'] + 1)

plotter = IntervalPlotter([
    DHSIndexComponent(
        height=cm2inch(0.3),
        dhs_index=dhs_cores,
        lw=1.5,  # edges make short cores visible
        pad_bp=30,  # cores closer than 30 bp go to separate rows
    ),
], width=cm2inch(12))
data, axes = plotter.plot(GenomicInterval.from_ucsc('chr2:60485000-60505000').zoom(10 / 3))  # 6 kb
axes.DHSIndexComponent.set_ylabel('DHS cores', rotation=0, ha='right', va='center')
```
![DHSIndexComponent](example_images/DHSIndexComponent.png)

### NMFTracksComponent (not used)
Plots multiple NMF component tracks stacked vertically.

**Loaders:** `ComponentTracksLoader`

**Required arguments:**
- `cutcounts_files` (dict[int, list[str]]): Map component index -> list of bigWig paths
- `nmf_components` (List[int]): Component indices to plot

**Optional plot arguments:**
- `common_lim` (bool): Use common y-axis limits across tracks
- `component_data` (pd.DataFrame): Metadata with 'index', 'color', 'name' (passed as plot kwarg)

**Example:**
```python
from genome_tools.plotting.modular_plot.plot_components.dhs import NMFTracksComponent

NMFTracksComponent(
    height=1.0,
    nmf_components=[0, 1, 2],
    cutcounts_files={0: files0, 1: files1, 2: files2},
    component_data=metadata_df,  # plot kwarg
)
```


# Overriding loader parameters

Loader parameters can be overridden at multiple levels (from lowest to highest priority): everything set when creating the plotter and components is overridden by what is passed at runtime, and within each, the more specific wins. Examples below; [`examples/SetLoaderAndPlotKwargs.ipynb`](examples/SetLoaderAndPlotKwargs.ipynb) has an example for each level on regulome files, together with plot kwargs and `axes_kwargs`:

1. **Loader defaults** - Defined in the loader's `_load` method signature
2. **Global overrides** - Passed to `IntervalPlotter.__init__`. Recommended for metadata files and anything that any component can safely use
3. **Component-level overrides** - Passed to component `__init__`. Recommended when these overrides define the component.
4. **Loader-specific component overrides** - Using loader name as key in component `__init__`. Generally, shouldn't be used.
5. **Runtime overrides** - Passed to `get_interval_data(**kwargs)` or `plot(loaders_kwargs=...)`. Recommended for passing variable args that should change with the data.interval (e.g. variant_interval, annotation_regions, etc.)
6. **Runtime component overrides** - Using component name as key at runtime: `get_interval_data(ComponentName={...})`.
7. **Runtime loader-specific overrides** - Using loader name as key at runtime, for all components (`get_interval_data(SignalLoader={...})`) or for one (`get_interval_data(ComponentName={'SignalLoader': {...}})`). Generally, shouldn't be used.

```python
from genome_tools import GenomicInterval
from genome_tools.plotting.modular_plot import IntervalPlotter
from genome_tools.plotting.modular_plot.plot_components.basic import TrackComponent

bw = 'https://regulome.altius.org/data/per_sample/{s}/{s}.normalized_density.bw'
interval = GenomicInterval('chr1', 1_350_000, 1_400_000)

plotter = IntervalPlotter(
    [
        TrackComponent(name='Global'),  # uses signal_file from IntervalPlotter
        TrackComponent(name='Component', signal_file=bw.format(s='AG95384')),  # overrides IntervalPlotter
        # Only for SignalLoader, useful when there is a conflict of param names, which generally should be avoided
        TrackComponent(name='LoaderSpecific', SignalLoader=dict(signal_file=bw.format(s='AG95451'))),
    ],
    signal_file=bw.format(s='AG80080'),  # Global override, used by all components
)

# Runtime override: replaces everything set at init, including the loader-specific
# override of 'LoaderSpecific'
data, axes = plotter.plot(
    interval,
    loaders_kwargs=dict(
        signal_file=bw.format(s='AG80853'),
    )
)

# Runtime loader-specific override for one component: the highest priority
data, axes = plotter.plot(
    interval,
    loaders_kwargs=dict(
        LoaderSpecific=dict(
            SignalLoader=dict(
                signal_file=bw.format(s='AG80853'),
            )
        )
    )
)
```

# Debugging Data Loading

The `DataBundle` tracks which loaders have processed it:

```python
# plotter from the Quick start
data = plotter.get_interval_data(interval)

# Check loaded data for a component
component_data = data.TrackComponent
print(component_data)  # Shows all attached attributes
print(component_data.processed_loaders)  # Shows loader execution order

# Access specific attributes
print(component_data.interval)
print(component_data.signal)
```

In a notebook, show `plotter`, a component, `data` or `plotter.get_loading_workflow(interval)` as the last line of a cell for a readable summary: resolved loader args and where each was set, missing args, the loader calls that will run (and which components share them), and the fields that were loaded. See [`examples/Debugging.ipynb`](examples/Debugging.ipynb).

# Accessing Component Axes

The `plot()` and `plot_interval()` methods return a named tuple of axes (and `data` is a named tuple of `DataBundle`s with the same names):

```python
data, axes = plotter.plot(interval)

# Access by component name (the class name, or `name=` if set)
ideogram_ax = axes.IdeogramComponent
gencode_ax = axes.GencodeComponent

# Name in a variable
name = 'TrackComponent'
track_ax = getattr(axes, name)  # or axes._asdict()[name]

# Access by index (top to bottom)
first_ax = axes[0]
second_ax = axes[1]

axes[-1].set_xlabel('Genomic Position')
```

## Using the same component multiple times

By default, components are named after their class. Multiple components within one plot can't have the same name. Customize names to use multiple instances:

```python
plotter = IntervalPlotter([
    TrackComponent(name='AG95384', signal_file='https://regulome.altius.org/data/per_sample/AG95384/AG95384.normalized_density.bw', height=1.0),
    TrackComponent(name='AG95451', signal_file='https://regulome.altius.org/data/per_sample/AG95451/AG95451.normalized_density.bw', height=1.0),
    TrackComponent(name='AG80853', signal_file='https://regulome.altius.org/data/per_sample/AG80853/AG80853.normalized_density.bw', height=1.0),
])

data, axes = plotter.plot(interval)
axes.AG95451
```

# Developing your own components

Step-by-step guide, multiple loaders, abstract base components and a complete heatmap component on public data: [README_develop.md](README_develop.md).
