import numpy as np
import pandas as pd

from genome_tools import filter_df_to_interval, df_to_intervals, VariantInterval, GenomicInterval

from genome_tools.data.extractors import TabixExtractor, VariantGenotypeExtractor, AllelicReadsExtractor

from genome_tools.plotting.modular_plot import PlotDataLoader
from genome_tools.plotting.modular_plot.utils import DataBundle


class VariantIntervalLoader(PlotDataLoader):
    required_loader_kwargs = ['variant_interval']


class OptionalVariantIntervalLoader(PlotDataLoader):
    def _load(self, data: DataBundle, variant_interval: VariantInterval = None):
        data.variant_interval = variant_interval
        return data


class VariantGenotypeLoader(PlotDataLoader):
    
    def _load(self, data: DataBundle, genotypes_vcf_path, samples_metadata: pd.DataFrame):
        with VariantGenotypeExtractor(genotypes_vcf_path) as extractor:
            variants = extractor[data.interval].rename(columns={'pos': 'end'})
        variants['start'] = variants['end'] - 1
        
        gt_mapping = {
            (0, 0): "AA",
            (1, 1): "BB",
            (0, 1): "AB",
            (1, 0): "AB",
        }
        
        variants["parsed_genotype"] = variants["gt"].map(gt_mapping)
        variants = variants.dropna(subset=["parsed_genotype"])

        variants_with_sample_id = samples_metadata.dropna(
            subset='indiv_id'
        ).reset_index(
            names='sample_id'
        ).merge(
            variants
        ).set_index(
            "sample_id"
        )

        data.variant_genotypes = variants_with_sample_id
        return data


class GroupsByGenotypeLoader(PlotDataLoader):
    """
    Chooses the samples to plot by their genotype at `data.variant_interval`: keeps the samples
    whose genotype is in `groups` ('AA', 'AB', 'BB').

    Sets `groups_data` (pd.Series of genotypes indexed by sample_id) and `genotype_groups`
    (the genotypes of `groups` that have samples, in the order given).
    """
    def _load(self, data: DataBundle, groups=["AA", "BB"]):
        variant_interval: VariantInterval = data.variant_interval
        interval: GenomicInterval = data.interval
        variant_genotypes: pd.DataFrame = data.variant_genotypes # sample_id, variant pairs

        assert variant_interval.overlaps(interval), f"variant_interval must overlap data.interval. Got {variant_interval.to_str()} and {interval.to_ucsc()}"
        # groups
        variant_genotypes = filter_df_to_interval(variant_genotypes, variant_interval)
        if variant_genotypes.empty:
            raise ValueError("No genotypes found for the specified variant interval.")

        filtered_genotypes = variant_genotypes[variant_genotypes['parsed_genotype'].isin(groups)]

        if filtered_genotypes.empty:
            gts = variant_genotypes['parsed_genotype'].unique().tolist()
            raise ValueError(f"No samples with GT={groups} in interval. Available genotypes: {gts}")

        data.groups_data = filtered_genotypes['parsed_genotype']
        data.genotype_groups = [g for g in groups if g in set(data.groups_data)]
        return data


class FinemapLoader(PlotDataLoader):

    def _load(self, data: DataBundle, finemap_df: pd.DataFrame, region, trait, cs_id):
        finemap_df = finemap_df.query(
            f'region == "{region}" & trait == "{trait}" & cs_id == {cs_id}'
        ).drop_duplicates('end')
        data.unique_finemap_df = finemap_df
        return data


class AggregatedCAVLoader(PlotDataLoader):

    def _load(self, data: DataBundle, aggregated_cavs_df, fdr_tr=0.1, color='k', choose_best_by='sig_es', notsignif_color='#C0C0C0'):
        filtered_cavs = filter_df_to_interval(aggregated_cavs_df, data.interval)
        filtered_cavs['is_significant'] = filtered_cavs['min_fdr'] <= fdr_tr
        filtered_cavs['sig_es'] = np.clip(np.where(filtered_cavs['is_significant'], np.abs(filtered_cavs['logit_es_combined']), 0), 0, 2)
        significant_groups = filtered_cavs.query('is_significant').groupby(
            ['#chr', 'start', 'end', 'ref', 'alt']
        )['group_id'].apply(
            lambda x: ','.join(map(str, x))
        )
        if choose_best_by == "sig_es":
            filtered_cavs = (
                filtered_cavs
                .sort_values('sig_es', key=lambda s: s.abs(), ascending=False)
                .drop_duplicates(subset=['#chr', 'start', 'end', 'ref', 'alt'], keep='first')
            )
        filtered_cavs = filtered_cavs.set_index(['#chr', 'start', 'end', 'ref', 'alt'])
        filtered_cavs['significant_groups'] = significant_groups
        
        filtered_cavs['value'] = filtered_cavs['logit_es_combined']
        filtered_cavs['color'] = np.where(filtered_cavs['is_significant'], color, notsignif_color)
        data.cavs_intervals = df_to_intervals(
            filtered_cavs.reset_index(),
            extra_columns=['value', 'is_significant', 'color', 'significant_groups'],
            interval_type='variant_interval'
        )
        return data
    

class PerSampleCAVLoader(PlotDataLoader):
    __required_fields__ = ['nonaggregated_cavs_data']

    def _load(self, data: DataBundle, nonaggregated_cavs_tabix, sample_id, fdr_tr=0.1, color='k', notsignif_color='#C0C0C0'):
        with TabixExtractor(nonaggregated_cavs_tabix) as extractor:
            filtered_cavs = extractor[data.interval].query(f'sample_id == "{sample_id}"')

        filtered_cavs['is_significant'] = filtered_cavs['FDR_sample'] <= fdr_tr
        filtered_cavs['sig_es'] = np.clip(np.where(filtered_cavs['is_significant'], np.abs(filtered_cavs['logit_es']), 0), 0, 2)
        
        filtered_cavs['value'] = filtered_cavs['logit_es']
        filtered_cavs['color'] = np.where(filtered_cavs['is_significant'], color, notsignif_color)
        data.cavs_intervals = df_to_intervals(
            filtered_cavs,
            extra_columns=['value', 'color'],
            interval_type='variant_interval'
        )
        return data


class ReadsParser:
    @staticmethod
    def _convert_cutcounts(reads_dict, allele, interval):
        cuts = np.zeros(len(interval), dtype=np.float32)
        for sample_reads in reads_dict.values():
            cuts += sample_reads[allele]['+']
            cuts += sample_reads[allele]['-']
        return cuts

    @staticmethod
    def _convert_read_list(reads_dict, allele):
        out = []
        for sid, sample_reads in reads_dict.items():
            for read in sample_reads[allele]["fragments"]:
                read.sample_id = sid
                read.base = allele
                out.append(read)
        return out


class ReadsLoader(PlotDataLoader, ReadsParser):
    def _load(self, data: DataBundle, samples_metadata: pd.DataFrame):

        groups_data: pd.Series = data.groups_data
        
        reads = {}
        for sid in groups_data.index:
            cram_path = samples_metadata.loc[sid, "cram_file"]
            reads[sid] = self.get_reads_from_cram(
                cram_path,
                data.interval,
            )
        
        cuts = self._convert_cutcounts(reads, 'N', data.interval)
        reads = self._convert_read_list(reads, 'N')
        data.cutcount_tracks = [{"allele": "N", "cutcounts": cuts}]
        data.reads = np.array(reads)
        return data
    
    def get_reads_from_cram(
        self,
        cram_path,
        interval: GenomicInterval,
    ):
        from footprint_tools.cutcounts import BamFileExtractor
        extractor = BamFileExtractor(cram_path)
        result = {'N': extractor.lookup(interval)}
        extractor.close()
        # {'N': {'+': np.array, '-': np.array, 'fragments': List[GenomicInterval]}}

        return result


class AllelicReadsLoader(PlotDataLoader, ReadsParser):
    """
    Reads at `data.variant_interval` from the CRAM of every sample in `data.groups_data`,
    split by the allele they carry. Sets `reads` and per-allele `cutcount_tracks`: the ref allele
    if any sample is AA or AB, the alt allele if any sample is BB or AB.

    `samples_metadata`: pd.DataFrame indexed by sample_id with a `cram_file` column (CRAM/BAM path);
    may hold more samples than `groups_data`.
    """
    def _load(self, data: DataBundle, samples_metadata: pd.DataFrame):

        groups_data: pd.Series = data.groups_data
        interval: GenomicInterval = data.interval

        genotypes = set(groups_data)
        unknown = genotypes - {"AA", "AB", "BB"}
        if unknown:
            raise ValueError(f"Unknown genotypes: {unknown}. Expected AA, AB or BB")
        variant_interval: VariantInterval = data.variant_interval
        assert variant_interval.overlaps(interval), f"variant_interval must overlap interval. Got {variant_interval.to_str()} and {interval.to_ucsc()}"

        reads = {}
        for sid in groups_data.index:
            reads[sid] = self.allelic_reads_from_cram(
                samples_metadata.loc[sid, 'cram_file'],
                interval,
                variant_interval,
            )

        allele_ref = variant_interval.ref
        allele_alt = variant_interval.alt

        ref_cuts = self._convert_cutcounts(reads, allele_ref, data.interval)
        alt_cuts = self._convert_cutcounts(reads, allele_alt, data.interval)

        cutcount_tracks = []
        if genotypes & {"AA", "AB"}:
            cutcount_tracks.append({"allele": allele_ref, "cutcounts": ref_cuts})
        if genotypes & {"BB", "AB"}:
            cutcount_tracks.append({"allele": allele_alt, "cutcounts": alt_cuts})

        data.reads = np.array(
            self._convert_read_list(reads, allele_ref)
            + self._convert_read_list(reads, allele_alt)
        )

        data.cutcount_tracks = cutcount_tracks

        return data
    
    def allelic_reads_from_cram(
        self,
        cram_path,
        interval: GenomicInterval,
        variant_interval: VariantInterval,
    ):
        # Workaround to get the same output as footprint_tools cutcounts extractor
        with AllelicReadsExtractor(cram_path) as extractor:
            reads = extractor[variant_interval] # array of genomic intervals

        result = {
            variant_interval.ref: {
                '+': np.zeros(len(interval), dtype=np.float32),
                '-': np.zeros(len(interval), dtype=np.float32),
                'fragments': []
            },
            variant_interval.alt: {
                '+': np.zeros(len(interval), dtype=np.float32),
                '-': np.zeros(len(interval), dtype=np.float32),
                'fragments': []
            },
        }
        for read_interval in reads:
            allele = read_interval.base
            result[allele]['fragments'].append(read_interval)
            offset_start = read_interval.start - interval.start
            offset_end = read_interval.end - interval.start

            strand = '+' if not read_interval.is_reverse else '-'
            cutcounts_array = result[allele][strand]
            if offset_start >= 0:
                cutcounts_array[offset_start] += 1
            if offset_end < len(interval):
                cutcounts_array[offset_end] += 1
        return result
