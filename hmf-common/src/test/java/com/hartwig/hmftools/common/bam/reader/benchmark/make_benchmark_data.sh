#!/usr/bin/env bash
# Builds the BAM and CRAM inputs for ParallelBamReaderBenchmark from a public, coordinate-sorted, pre-Redux CRAM such as COLO829T.
# Keeps the records on the given contigs whose mates are on them too, plus the given share of the fully unmapped fragments. The
# benchmark reads mapped and unmapped records separately, so the unmapped share sizes the UNMAPPED scope and needn't match the
# contigs' share of the genome. Records with mates elsewhere are left out because Redux would unmap some of them and place
# them at the absent mate, leaving isolated records across other contigs. In CRAM those make slices that span whole contigs
# and embed their reference. Spreads the 4-level binned base quals over finer levels, so they sit in the middle of the range
# across sequencers, from coarse binning to full resolution. Then runs Redux the way oncoanalyser does, and converts its BAM
# to a standard CRAM.
#
# The benchmark classpath holds hmf-common's test classes and their dependencies, for BaseQualRemapper.
#
# Outputs in the output directory, one per encoding style:
#   <sample>.redux.bam, .bai: OA Redux BAM, as oncoanalyser writes it when starting from FASTQ
#   <sample>.redux.cram, .crai: standard CRAM, CRAM 3.0 with the reference embedded, converted from the Redux BAM
#   work/: intermediate files, safe to delete

set -euo pipefail

if [[ $# -ne 11 ]]; then
    echo "usage: $0 <source_cram> <sample> <ref_genome> <msi_jitter_sites> <unmap_regions> <redux_jar> <benchmark_classpath>" \
        "<contigs, comma-separated> <unmapped_fraction> <threads> <output_dir>" >&2
    exit 1
fi

source_cram=$1
sample=$2
ref_genome=$3
msi_jitter_sites=$4
unmap_regions=$5
redux_jar=$6
benchmark_classpath=$7
IFS=',' read -r -a contigs <<< "$8"
unmapped_fraction=$9
threads=${10}
output_dir=${11}

# Tuned so that base quals take about twice the CRAM space of the 4-level binned base quals
base_qual_switch_probability=0.035

work_dir=${output_dir}/work
mkdir -p "${work_dir}"

echo "extracting reads"
mate_filter=$(printf 'mrname == "%s" || ' "${contigs[@]}")'mrname == "*"'
samtools view -@ "${threads}" -T "${ref_genome}" -b -e "${mate_filter}" -o "${work_dir}/mapped.bam" "${source_cram}" "${contigs[@]}"
samtools view -@ "${threads}" -T "${ref_genome}" -b --subsample "${unmapped_fraction}" --subsample-seed 1 \
    -o "${work_dir}/unmapped.bam" "${source_cram}" '*'
samtools cat -o "${work_dir}/extracted.bam" "${work_dir}/mapped.bam" "${work_dir}/unmapped.bam"

echo "remapping base quals"
java -cp "${benchmark_classpath}" com.hartwig.hmftools.common.bam.reader.benchmark.BaseQualRemapper \
    -input_bam "${work_dir}/extracted.bam" \
    -output_bam "${work_dir}/${sample}.bam" \
    -switch_probability "${base_qual_switch_probability}"
samtools index -@ "${threads}" "${work_dir}/${sample}.bam"

echo "running Redux"
# Arguments as in oncoanalyser's REDUX process for Illumina WGS without UMIs. Its BQR plot needs R and doesn't change the BAM.
java -Xmx24G -jar "${redux_jar}" \
    -sample "${sample}" \
    -input_bam "${work_dir}/${sample}.bam" \
    -ref_genome "${ref_genome}" \
    -ref_genome_version 38 \
    -ref_genome_msi_file "${msi_jitter_sites}" \
    -unmap_regions "${unmap_regions}" \
    -bamtool "$(which samtools)" \
    -sequencing_type ILLUMINA \
    -form_consensus \
    -threads "${threads}" \
    -output_bam "${output_dir}/${sample}.redux.bam" \
    -output_dir "${work_dir}/"

echo "converting to CRAM"
samtools view \
    --cram \
    --output-fmt-option version=3.0 \
    --output-fmt-option reference="${ref_genome}" \
    --output-fmt-option embed_ref=1 \
    --output "${output_dir}/${sample}.redux.cram" \
    --threads "${threads}" \
    --write-index \
    "${output_dir}/${sample}.redux.bam"

echo "done"
