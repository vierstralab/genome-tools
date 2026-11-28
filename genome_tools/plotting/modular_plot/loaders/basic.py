from typing import List
import pandas as pd
import numpy as np

from genome_tools.data.extractors import TabixExtractor, BigBedExtractor, BigwigExtractor, FigwigExtractor, ChromParquetExtractor
from genome_tools.utils.signal import smooth_and_aggregate_per_nucleotide_signal
from genome_tools import GenomicInterval, df_to_genomic_intervals

from genome_tools.plotting.modular_plot import PlotDataLoader
from genome_tools.plotting.modular_plot.utils import DataBundle


class AnnotationRegionsLoader(PlotDataLoader):
    def _load(self, data: DataBundle, annotation_regions: List[GenomicInterval]):
        for region in annotation_regions:
            assert region.overlaps(data.interval), f"Annotation regions must overlap with interval. Got non-overlapping region {region.to_ucsc()} (interval={data.interval.to_ucsc()})"

        data.annotation_regions = annotation_regions
        return data

# TODO: wrap as class factory
class IdeogramLoader(PlotDataLoader):
    required_loader_kwargs = ['ideogram_data']


class GencodeLoader(PlotDataLoader):
    required_loader_kwargs = ['gencode_annotation_file']


class SignalLoader(PlotDataLoader):
    """Read per-base signal for the interval from a BigWig (`signal_file`). Sets `data.signal`
    (override `__signal_attr__` in a subclass to set another field)."""
    __signal_attr__ = 'signal'

    def _load(self, data, signal_file):
        with BigwigExtractor(signal_file) as extractor:
            signal = np.nan_to_num(extractor[data.interval])
        setattr(data, self.__signal_attr__, signal)
        return data


class FigwigSignalLoader(PlotDataLoader):
    """Read per-base signal for the interval from one `track` of a figwig file (`figwig_file`). Sets `data.signal`."""
    def _load(self, data, figwig_file, track):
        with FigwigExtractor(figwig_file, tracks=track) as extractor:
            data.signal = np.nan_to_num(extractor[data.interval])
        return data


class ParquetSignalLoader(PlotDataLoader):
    def _load(self, data, signal_file, column):
        with ChromParquetExtractor(signal_file, columns=[column]) as pqt:
            data.signal = pqt[data.interval][column].values
        return data


class AverageSignalLoader(PlotDataLoader):
    
    def _load(self, data, signal_files, smooth=True, step=20, bandwidth=150):
        if not smooth:
            bandwidth = 1
        segs = smooth_and_aggregate_per_nucleotide_signal(
            data.interval,
            signal_files,
            step=step,
            bandwidth=bandwidth
        )
        data.signal = segs
        return data


class SegmentsLoader(PlotDataLoader):
    __intervals_attr__ = 'intervals'

    def _load(self, data: DataBundle, segments_df: pd.DataFrame, extra_columns=None, rectprops_columns=None):
        if rectprops_columns is None:
            rectprops_columns = []
        if extra_columns is None:
            extra_columns = []
        setattr(
            data,
            self.__intervals_attr__, 
            df_to_genomic_intervals(
                segments_df.reset_index(drop=True).reset_index(),
                data.interval,
                extra_columns=['index'] + extra_columns + rectprops_columns
            )
        )

        if rectprops_columns:
            for interval in getattr(data, self.__intervals_attr__):
                interval.rectprops = {
                    col: getattr(interval, col) for col in rectprops_columns
                    }
        return data


class SegmentsTabixLoader(SegmentsLoader):
    def _load(self, data: DataBundle, tabix_file: str, extra_columns=None, rectprops_columns=None, tabix_column_names=None):
        with TabixExtractor(tabix_file, columns=tabix_column_names) as extractor:
            segments_df = extractor[data.interval]
        return super()._load(
            data,
            segments_df=segments_df,
            extra_columns=extra_columns,
            rectprops_columns=rectprops_columns
        )


class SegmentsBigBedLoader(SegmentsLoader):
    def _load(self, data: DataBundle, bigbed_file: str, extra_columns=None, rectprops_columns=None, use_item_rgb=False):
        with BigBedExtractor(bigbed_file) as extractor:
            segments_df = extractor[data.interval]
        # BED12 fields, drawn by segment_plot
        extra_columns = [*(extra_columns or [])]
        extra_columns += [
            col for col in ['thickStart', 'thickEnd', 'blockSizes', 'chromStarts']
            if col in segments_df.columns and col not in extra_columns
        ]
        if use_item_rgb:
            segments_df = segments_df.assign(color=[self.item_rgb_to_color(x) for x in segments_df['itemRgb']])
            rectprops_columns = [*(rectprops_columns or []), 'color']
        return super()._load(
            data,
            segments_df=segments_df,
            extra_columns=extra_columns,
            rectprops_columns=rectprops_columns
        )

    @staticmethod
    def item_rgb_to_color(item_rgb):
        """'r,g,b' (0-255) -> matplotlib color; black for 0 (no color), as in the UCSC browser"""
        rgb = str(item_rgb).split(',')
        if len(rgb) != 3:
            return 'k'
        return tuple(int(c) / 255 for c in rgb)


class GroupsDataLoader(PlotDataLoader):
    required_loader_kwargs = ['groups_data']