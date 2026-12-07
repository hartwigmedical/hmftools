# Qsee

Qsee collects/calculates QC metrics from pipeline outputs, and [visualises](#visualisation) these metrics against an existing cohort. 
Metrics not meeting warn/fail QC thresholds are flagged. 

## Contents

<!-- TOC -->
* [Input files](#input-files)
* [Running Qsee](#running-qsee)
  * [Single sample mode](#single-sample-mode)
  * [Multi-sample mode](#multi-sample-mode)
* [Visualisation](#visualisation)
  * [General format](#general-format)
  * [Plot descriptions](#plot-descriptions)
  * [Consensus read types](#consensus-read-types)
* [Variant detection metrics](#variant-detection-metrics)
  * [Missed variant likelihood](#missed-variant-likelihood)
  * [Limit of detection of variants per exon](#limit-of-detection-of-variants-per-exon)
* [Advanced usage](#advanced-usage)
  * [Generating cohort percentiles](#generating-cohort-percentiles)
  * [Generating the exon exclusions file](#generating-the-exon-exclusions-file)
  * [Input files in separate directories](#input-files-in-separate-directories)
  * [Custom thresholds](#custom-thresholds)
* [All arguments](#all-arguments)
<!-- TOC -->

## Input files

Qsee accepts the below pipeline files as input:

- [**PURPLE**](https://github.com/hartwigmedical/hmftools/tree/master/purple)
  - `.purple.purity.tsv`: tumor only (mandatory)
  - `.purple.qc`: tumor only (mandatory)
- [**BamTools (BamMetrics)**](https://github.com/hartwigmedical/hmftools/tree/master/bam-tools#bammetrics)
  - `.bam_metric.summary.tsv`: tumor (mandatory), normal
  - `.bam_metric.coverage.tsv`: tumor (mandatory), normal
  - `.bam_metric.flag_counts.tsv`: tumor (mandatory), normal
  - `.bam_metric.frag_length.tsv`: tumor, normal
  - `.bam_metric.exon_coverage.tsv`: tumor, normal
- [**COBALT**](https://github.com/hartwigmedical/hmftools/tree/master/cobalt)
  - `.cobalt.gc.median.tsv`: tumor, normal
- [**ESVEE**](https://github.com/hartwigmedical/hmftools/tree/master/esvee)
  - `.esvee.prep.disc_stats.tsv`: tumor only
- [**REDUX**](https://github.com/hartwigmedical/hmftools/tree/master/redux)
  - `.redux.bqr.tsv`: tumor, normal
  - `.redux.duplicate_freq.tsv`: tumor only
  - `.redux.ms_table.tsv.gz`: tumor, normal

Only (some of) the PURPLE and BamTools files for the tumor sample are mandatory. This allows Qsee to run in tumor-only mode, as well as
to be flexible to missing input data.

## Running Qsee

### Single sample mode

1) Put all input files in a single directory (or provide [inputs in separate directories](#input-files-in-separate-directories)):

```
inputs/
├── TUMOR_ID.cobalt.gc.median.tsv
├── REFERENCE_ID.cobalt.gc.median.tsv
...
```

2) Run Qsee:

```
java -jar qsee.jar \
-tumor TUMOR_ID \
-reference REFERENCE_ID \
-sample_data_dir input/ \
-driver_gene_panel DriverGenePanel.38.tsv \
-cohort_percentiles_file qsee.cohort.percentiles.tsv.gz \
-output_dir output/
```

This will generate the following files:
- `TUMOR_ID.qsee.status.tsv.gz`: QC status (PASS/WARN/FAIL) per sample and per feature with a QC threshold defined
- `TUMOR_ID.qsee.exon_coverage_qc.tsv.gz`: Coverage QC (median depth, variant limit of detection and detectability status) per exon in reportable driver genes (see [Limit of detection of variants per exon](#limit-of-detection-of-variants-per-exon))
- `TUMOR_ID.qsee.vis.data.tsv.gz`: Visualisation raw data
- `TUMOR_ID.qsee.vis.report.{png,pdf}`: Visualisation comparing samples to an existing cohort, and highlighting samples not meeting QC thresholds (see [**example**](#visualisation))

Some key optional arguments:
- `-reference`: Can be omitted to run Qsee in tumor-only mode.
- `-cohort_percentiles_file`: If omitted, cohort percentiles will not be plotted. This is useful for panels with too few samples to generate cohort percentiles.
- `-targeted_mode`: Use default QC thresholds for targeted mode.
- `-thresholds_file`: If provided, replaces the default thresholds (see [Custom thresholds](#custom-thresholds)).
- `-allow_missing_input`: If provided, Qsee will not fail if input files are missing. This is useful if for example only some BamMetrics 
  output files are available due to running an older pipeline version

### Multi-sample mode

Qsee can be run for multiple samples all at once.

1) Put all input files in a single directory (or provide [inputs in separate directories](#input-files-in-separate-directories)):

```
inputs/
├── TUMOR_1.cobalt.gc.median.tsv
├── REFERENCE_1.cobalt.gc.median.tsv
...
├── TUMOR_1.esvee.prep.disc_stats.tsv
├── REFERENCE_1.esvee.prep.disc_stats.tsv
...
├── TUMOR_1.purple.purity.tsv
├── TUMOR_1.purple.qc
...
├── TUMOR_1.bam_metric.summary.tsv
├── REFERENCE_1.bam_metric.summary.tsv
...
├── TUMOR_1.redux.ms_table.tsv.gz
├── REFERENCE_1.redux.ms_table.tsv.gz
...
```

2) Create a sample IDs file (in tumor-only mode, column ReferenceId can be omitted):

```
TumorId	 ReferenceId
TUMOR_1  REFERENCE_1
TUMOR_2  REFERENCE_2
TUMOR_3  REFERENCE_3
...      ...
```

3) Run Qsee:

```
java -jar qsee.jar \
-tumor TUMOR_ID \
-reference REFERENCE_ID \
-sample_data_dir pipeline_output/ \
-driver_gene_panel DriverGenePanel.38.tsv \
-cohort_percentiles_file qsee.cohort.percentiles.tsv.gz \
-output_dir output/ \
-threads 12 \
-merge_plots
```

This will generate the following files:
```
multisample.qsee.status.tsv.gz
multisample.qsee.vis.data.tsv.gz
multisample.qsee.vis.report.pdf
```

If `-merge_plots` is omitted, Qsee will generate a separate PDF for each sample.

## Visualisation

![](src/main/resources/COLO829v004T.qsee.vis.report.png)

_Note: Thresholds for "Mean coverage" and "Mapped proportion" were artificially increased to demonstrate WARN/FAIL annotations._

### General format

**Plots**
- Tumor sample values are <span style="color:#D1392C">red</span>. Tumor cohort percentiles are <span style="color:#e89c95">light red</span>.
- Normal sample values are <span style="color:#4A7DB4">blue</span>. Normal cohort percentiles are <span style="color:#92b1d2">light blue</span>.
  - In tumor-only mode, normal sample and cohort statistics are not shown
- Cohort percentiles are shown as:
    - Boxplots showing the 5th, 25th (Q1), 50th (median), 75th (Q3), and 95th percentiles
    - Ribbons or vertical dotted lines showing the 5th and 95th percentiles

**QC status annotations**
- In the summary table (i.e. with stats for mapping, copy number, etc), sample values not meeting WARN/FAIL thresholds are highlighted with a coloured box
- Overall status: FAIL if any FAIL, else WARN if any WARN, else PASS.
- All WARN and FAIL statuses are shown in the header subtitle.

### Plot descriptions

- **Coverage**: % of bases in genome at each coverage level.

- **Fragment length**: % of total reads per discordant fragment type.

- **Duplicate frequency**: % of read groups containing N duplicate reads. Read groups where N=1 have no duplicate reads.

- **GC bias**: For each GC% bin, the median read depth across all windows determined to have a particular GC%, normalised (i.e. divided) by 
the global median read depth.

- **Discordant fragment frequency**: Discordant fragment type refers to the orientation/spacing of the paired end reads, and does not 
necessary represent a structural variant.

- **Genes with potential missed variants**: Likelihood that a variant is missed within the respective gene, adjusted for tumor purity 
(see [Missed variant likelihood](#missed-variant-likelihood)). Only genes 
(up to 20) with missed variant likelihood >2% are shown.

- **Base quality recalibration (BQR)**: Adjusting base quality of SNVs to account for sequencer-specific base quality biases. 
  - `+`: base quality boosted (original quality underestimated). `-`: base quality reduced (original quality overestimated)
  - **BQR by original base quality**: Mean BQR across all variants with a given original base quality bin, SNV type and [consensus read type](#consensus-read-types).
  - **BQR by SNV96 context**: Mean BQR across all variants with a given 96-trinucleotide context and [consensus read type](#consensus-read-types).

- **Microsatellite (MS) indels**: 
  - **MS indel error rates**: Variation in repeat units ("error") amongst reads mapping to sites in the reference genome with a particular repeat type.
  - **MS indel error bias**: For each reference genome repeat type, whether there are more reads with deletion errors vs insertion errors.

### Consensus read types

A read group with duplicate reads is collapsed into a consensus read with one of the following methods:

- DUAL: Read deduplication based on both forward and reverse strands
- SINGLE: Read deduplication based on one strand (forward or reverse)
- NONE: No read deduplication (only 1 read in group)

## Variant detection metrics

Qsee estimates how reliably variants can be detected in reportable driver genes, based on the per exon depth distributions 
(number of bases per depth range) from [BamTools](https://github.com/hartwigmedical/hmftools/tree/master/bam-tools#gene-panel-coverage). 

"Reliably detected" is defined as >= 3 alt read support by default. This threshold can be increased with arg `-lod_min_alt_reads` if you 
expect higher sequencing error rates (e.g. in FFPE samples). Lowering the threshold from the default is not recommended.

### Missed variant likelihood

Missed variant likelihood (MVLH) is the probability that a clonal variant on 1 allele cannot be reliably detected. MVLH is first 
calculated per depth range:

```
theoreticalSampleVaf = purity / alleles
mvlhForDepth = binomialCDF(x = lod_min_alt_reads - 1, n = depth, p = theoreticalSampleVaf)
```

where `depth` is the depth range midpoint, and `alleles` is 1 for sex chromosomes in male samples and 2 otherwise. Tumor samples use the 
Purple purity, while reference samples use a purity of 1.

Then, the final MVLH is the mean across depth ranges, weighted by base count:

```
mvlh = weightedMean(values = mvlhForDepths, weights = baseCountsForDepths)
```

Gene depth distributions are the sum of the exon depth distributions, excluding exons in the
[exon exclusions file](#limit-of-detection-of-variants-per-exon). Genes with all exons excluded have no MVLH.

### Limit of detection of variants per exon

Qsee computes the minimum sample VAF at which a variant is reliably detected >=95% of the time given the exon's depth distribution.

This is the inverse calculation of MVLH: find the `theoreticalSampleVaf` where MVLH is 5%. The result (`LodVaf`) is floored at 0.01 to avoid
overly optimistic estimates - lower VAFs likely fall below the noise floor where variants are more likely artifacts (e.g. sequencing errors).

Exons are marked in `VariantDetectabilityStatus` with:
- `WARN` when `LodVaf` fails its threshold
- `PASS` otherwise
- `EXCLUDED` when the exon is listed in the exon exclusions file (e.g. exons known to have systematically poor mappability due to repetitive
  sequences)

The proportion of `WARN` exons (excluding `EXCLUDED` exons) is shown in the summary table as "Low coverage exons".

The exon exclusions file can be provided to arg `exon_exclusions_file` and has the below format (one row per exon). Excluded exons
are also left out of the [missed variant likelihood](#missed-variant-likelihood) calculation. This file can be generated from a cohort
(see [Generating the exon exclusions file](#generating-the-exon-exclusions-file)):

```
GeneName  ExonRank
GENE_A    1
GENE_A    2
GENE_B    3
```

## Advanced usage

### Generating cohort percentiles

Qsee can compare samples to an existing cohort. The cohort percentiles file stores the percentiles for each metric for the tumor and/or
normal samples in the cohort. It is recommended to have >=50 samples when generating the cohort percentiles file.

As with [multi-sample mode](#multi-sample-mode), create a sample IDs file and put all input files in a single directory. Then run:

```
java -cp qsee.jar com.hartwig.hmftools.qsee.cohort.CohortPercentilesTrainer \
-sample_id_file sample_ids.txt \
-sample_data_dir inputs/ \
-driver_gene_panel DriverGenePanel.38.tsv \
-output_dir output/ \
-threads 12
```

Other optional arguments:
- `-write_cohort_features` If provided, write the raw feature values used to calculate the percentiles.
- `-allow_missing_input`: If provided, Qsee will not fail if input files are missing This is useful if e.g. only some BamMetrics files are
  available due to running an older pipeline version

### Generating the exon exclusions file

The [exon exclusions file](#limit-of-detection-of-variants-per-exon) can be generated from a cohort by running:

```
java -cp qsee.jar com.hartwig.hmftools.qsee.coverage.ExonExclusionsFileBuilder \
-sample_id_file sample_ids.txt \
-sample_data_dir inputs/ \
-driver_gene_panel DriverGenePanel.38.tsv \
-output_dir output/
```

where `sample_data_dir` contains the `*.bam_metric.exon_coverage.tsv` files for multiple tumor samples.

This writes:
- `multisample.qsee.exon_coverage_qc.tsv.gz`: Per sample/exon `LodVaf` values used to derive the exclusions
- `qsee.exon_exclusions.tsv`: Exon exclusions file

By default, exons are excluded if `LodVaf` >= 0.07 (`-min_low_coverage_lod_vaf`) in >= 0.3 of tumor samples 
(`-min_low_coverage_cohort_fraction`). These defaults are for ~100x tumor WGS. For panels, consider decreasing `-min_low_coverage_lod_vaf` 
since higher depths enable a lower limit of detection of variants.

### Input files in separate directories

For [Multi-sample mode](#multi-sample-mode), [Generating cohort percentiles](#generating-cohort-percentiles) or 
[Generating the exon exclusions file](#generating-the-exon-exclusions-file), 
if input files are located in different tool directories, tool dir args can be used to provide those paths:

```
java -jar qsee.jar \
-sample_id_file sample_ids.txt \
-cobalt_dir cobalt/*/ \
-esvee_dir esvee/*/ \
-purple_dir purple/*/ \
-redux_tumor_dir redux/*/ \
-redux_ref_dir redux/*/ \
-bam_metrics_tumor_dir bamtools/*/ \
-bam_metrics_ref_dir bamtools/*/ \
... ## other required args
```

Wildcard (`*`) directories are optional and are substituted with the tumor IDs and normal IDs from the sample IDs file. 
Qsee will for example expect the REDUX MS table files at:
- `redux/TUMOR_1/TUMOR_1.redux.ms_table.tsv.gz`
- `redux/REFERENCE_1/REFERENCE_1.redux.ms_table.tsv.gz`

### Custom thresholds

Default thresholds are bundled with Qsee in [qsee.default_thresholds.tsv](src/main/resources/thresholds/qsee.default_thresholds.tsv),
with one threshold value column per sequencing type and mode (e.g. `ILLUMINA_WGS`, `ILLUMINA_TARGETED`). The column is selected using
args `-sequencing_type` and `-targeted_mode`.

Custom thresholds can be provided to arg `-thresholds_file`, which replaces the default thresholds. This file has the below format.
`NaN` can be provided under column `ThresholdValue` to set no threshold (i.e. always PASS).

```
FeatureName        SampleType  QcStatusType  ComparisonOperator  ThresholdValue
MEAN_COVERAGE      TUMOR       WARN          LESS_THAN           NaN
MAPPED_PROPORTION  TUMOR       FAIL          LESS_THAN           0.95
...
```

The file must contain every threshold in the default thresholds file, each with a `ComparisonOperator` in the same direction 
(e.g. `LESS_THAN` may be replaced by `LESS_THAN_OR_EQUAL`). Qsee will fail if thresholds are missing, duplicated or unknown. The default
thresholds file can be used as a template, keeping one threshold value column renamed to `ThresholdValue`.

## All arguments

**Sample IDs**
- `-tumor`: Tumor ID
- `-reference`: Reference ID
- `-sample_id_file`: Sample ID TSV file containing columns TumorId and optionally ReferenceId

**Input/output**
- `-output_dir`: Output directory
- `-output_id`: Suffix to add to all output files
- `-sample_data_dir`: Directory containing all input files
- `-bam_metrics_tumor_dir`: Directory containing BamMetrics output for the tumor sample
- `-bam_metrics_ref_dir`: Directory containing BamMetrics output for the reference sample
- `-redux_tumor_dir`: Directory containing REDUX output for the tumor sample
- `-redux_ref_dir`: Directory containing REDUX output for the reference sample
- `-cobalt_dir`: Directory containing COBALT output
- `-esvee_dir`: Directory containing ESVEE output
- `-purple_dir`: Directory containing PURPLE output

**Resource files**
- `-driver_gene_panel`: Path to driver gene panel
- `-cohort_percentiles_file`: Path to cohort percentiles file (see [Generating cohort percentiles](#generating-cohort-percentiles))
- `-exon_exclusions_file`: Path to exon exclusions file (see [Limit of detection of variants per exon](#limit-of-detection-of-variants-per-exon))
- `-thresholds_file`: Path to custom thresholds file (see [Custom thresholds](#custom-thresholds))

**Other options**
- `-allow_missing_input`: If provided, Qsee will not fail if input files are missing
- `-merge_plots`: In multi-sample mode produce a single PDF with all samples.
- `-sequencing_type`: Can be `ILLUMINA`, `SBX` or `ULTIMA`. Used to select default thresholds and determine base qual bins in BaseQualRecalibrationPrep
- `-skip_categories`: A comma separated list of categories to skip prep for. Valid options: BASE_QUAL_RECALIBRATION, COVERAGE_DISTRIBUTION, DISCORDANT_FRAG_FREQ, DUPLICATE_FREQ, FRAG_LENGTH_DISTRIBUTION, GC_BIAS, MISSED_GENE_VARIANT, MS_INDEL_ERROR
- `-skip_plot`: Write the output files (vis data, QC status) only, without plotting
- `-lod_min_alt_reads`: Assumed min alt read support needed to detect a variant, used to model MVLH and LoD VAF (default: 3)
- `-write_cohort_features`: If provided, write the raw feature values when calculating cohort percentiles. 
- `-threads`: Number of threads to use for parallel processing (one sample per thread)
- `-log_level`: Log level (default: `INFO`). See [log4j docs](https://logging.apache.org/log4j/2.x/manual/customloglevels.html) for valid values