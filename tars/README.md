# TARS

**TARS** (Transcript Alignment for RNA Splicing) makes `bwa-mem2` splice-aware for RNA reads. TARS aligns the reads against the genome with the
transcriptome added using `bwa-mem2`, then rewrites the result back to genome coordinates. The output is an ordinary genomic RNA
BAM (no transcript contigs, spliced reads carried as `N` gaps) ready for REDUX and ISOFOX.

TARS runs between the aligner and REDUX. It is designed to replace STAR in the RNA pipeline.

## Contents

* [What TARS does](#what-tars-does)
* [What a read goes through](#what-a-read-goes-through)
    * [Step 0: Translate transcriptome alignments to reference genome](#step-0-translate-transcriptome-alignments-to-reference-genome)
    * [Step 1: Score short overhangs against the reference genome, collapse weak scoring ones](#step-1-score-short-overhangs-against-the-reference-genome-collapse-weak-scoring-ones)
    * [Step 2: Resolve supplementary records into splice junction candidates](#step-2-resolve-supplementary-records-into-splice-junction-candidates)
        * [Step 2.1: Pick the main alignment for a supplementary record](#step-21-pick-the-main-alignment-for-a-supplementary-record)
        * [Step 2.2a: Resolve supplementary records into splice junctions](#step-22a-resolve-supplementary-records-into-splice-junctions)
        * [Step 2.2b: On a successful resolve](#step-22b-on-a-successful-resolve)
    * [Step 3: Decide which alignments to keep for a read](#step-3-decide-which-alignments-to-keep-for-a-read)
    * [Step 4: Emit records](#step-4-emit-records)
* [Pipeline by sequencing platform](#pipeline-by-sequencing-platform)
* [Configuration](#configuration)
* [Example Usage](#example-usage)
* [Output](#output)

## What TARS does

A normal genome aligner like `bwa-mem2` matches a read against one continuous stretch of genome. It has no idea where
introns are, so a read that jumps over one gets cut short or placed in the wrong spot.

TARS fixes this without changing the aligner:

1. **`SpliceFastaBuilder`** (run once per Ensembl release) joins each multi-exon transcript's exon sequences (introns
   removed) and packs a chromosome's transcripts into one contig (`chr1_tx`, `chr2_tx`, ...), with 500 `N` bases between
   transcripts; these contigs are the transcriptome. It also writes a sidecar TSV mapping each transcript's interval in
   its contig back to its genomic exon spans.
2. Append the transcriptome to the genome FASTA and index with `bwa-mem2`.
3. Align the RNA reads with `bwa-mem2` as usual (UA for Ultima). A read that jumps an intron now has a continuous place
   to land.
4. **`TarsApplication`** lifts each read back to its real genome position, marks the skipped intron as a gap (`N`), fixes
   things up (tags, mate info, confidence), and writes a sorted, indexed BAM.
5. Feed the new splice-aware records BAM file into REDUX (dedup), then ISOFOX.

![TARS pipeline](doc/tars.svg)

## What a read goes through

After bwa-mem2 alignment, a read that spans an exon boundary or has supplementaries around novel junctions is processed by
TARS through these steps in order:

```
Step 0  Translate   lift every primary and supplementary placement, including XA alts
Step 1  Overhang    re-evaluate each overhang and collapse the weak scoring ones
Step 2  Merge       pick one alignment per supplementary record, then try splice merges
Step 3  Decide      choose the mate placements together, then keep the remaining XA alternates
Step 4  Emit        update the records and write the BAM
```

Each step's main code is in its own package under `liftback`: `translate`, `overhang`, `merge`, `select` (Step 3) and `emit`.

### Step 0: Translate transcriptome alignments to reference genome

Every read's transcriptome alignment is translated to genomic coordinates, with introns re-inserted as `N` gaps / splice junctions.

![translate the read to the genome](doc/translate.svg)

### Step 1: Score short overhangs against the reference genome, collapse weak scoring ones

A short overhang (`<= 12M`) next to a splice junction at a read end is re-scored using bwa-mem2-style scoring against the
reference genome. There are 3 cases:

**1a.** With a single junction and a soft clip: keep the junction if the overhang scores > 5; otherwise drop the `N` junction
and walk the soft clip onto the reference genome, leaving a contiguous alignment.

![1 splice junction](doc/overhang_one_junction.svg)

**1b.** With multiple splice junctions: keep the junction if the short overhang aligns positively (AS > 0), otherwise collapse
it only when the intronic reference AS > short overhang AS.

![more than 1 splice junction](doc/overhang_two_junctions.svg)

**1c.** With no soft clip and a single junction: not checked, no intervention.

Note: a deletion or insertion next to a known exon boundary is only absorbed into the junction if the read fits a splice site
there (annotated, then `GT-AG`, then `GC-AG` or `AT-AC`, on the transcript's strand), e.g. `43M2D134N1D108M` to `45M137N106M`.

### Step 2: Resolve supplementary records into splice junction candidates

`bwa-mem2` is run with `-T 19`, allowing short-anchor supplementary alignments at junction sites (annotated or novel) to
be kept.

#### Step 2.1: Pick the main alignment for a supplementary record

For `MAPQ > 0`, TARS picks its sole alignment. For `MAPQ 0`, TARS picks one alignment (main + `XA` entries) from each
supplementary record (within 1 Mb):

1. shortest `DEL`
2. shortest `DUP`
3. shortest `INV`
4. deterministic random

A selected `XA` alignment becomes the supplementary's main alignment, whether or not a merge succeeds. Its `MAPQ` follows
the same rules as a primary's, see Step 3.

#### Step 2.2a: Resolve supplementary records into splice junctions

TARS tries the selected alignments against the primary splice chain. A merge requires:

- the same chromosome and strand
- simple CIGARs with complementary terminal soft clips
- full read coverage, at most 5 bp overlap, and no reference overlap
- the implied intron length is within [`supp_implied_min_intron_length`, `supp_implied_max_intron_length`]
- at most one supplementary merge per terminal soft clip

A successful merge becomes a candidate for Step 3. If it wins, the absorbed supplementary records are dropped.

![merge supplementary record to primary](doc/rescue_via_supplementary.svg)

#### Step 2.2b: On a successful resolve

The junction position may still be ambiguous. TARS uses this order:

1. an annotated junction (Ensembl)
2. a canonical `GT-AG` splice motif, then a semi-canonical `GC-AG` or `AT-AC` motif
3. the midpoint of the ambiguous read range, rounded down

The gene's strand is not known here, so each motif also matches its reverse complement as read on the reference (`CT-AC`,
`CT-GC`, `GT-AT`). Ties at the chosen annotated or motif tier use a deterministic read-seeded choice.

A spliced read that did not align to a transcript contig takes its `XS` strand from its junctions the same way: annotation
first, then motif. If its junctions disagree, `XS` is left unset.

### Step 3: Decide which alignments to keep for a read

A read now has its own alignment plus any `XA` alternate alignments: each a genomic (ref) or translated transcriptome
(tx) alignment, plus any supplementary-supported merge candidates. TARS picks one as the primary, keeps only the relevant
`XA`, and sets its `MAPQ`. Every read lands in one of three buckets:

- **B1. Ref only:** keep BWA's primary. A genomic `MAPQ 0` read with no `XA` is treated as over-cap and unmapped.

- **B2. Ref/tx agreement:** ref and tx alignments lift to the same contiguous locus and CIGAR; keep BWA's primary.

- **B3. Multi-mapper:** for a `MAPQ 0` pair, TARS selects both mates together (within 1 Mb; distances exclude introns):
    1. closest mates under 1 kb apart (`9M2209N142M` measures from its `142M` exon, not across the intron)
    2. shortest `DEL`
    3. shortest `DUP`
    4. shortest `INV`
    5. highest combined alignment score
    6. deterministic random

  A mate with positive MAPQ is not moved; it anchors the pair. Supplementary merges from Step 2 still apply at any MAPQ.

TARS sets the MAPQ of each primary and supplementary record in this order:

1. keep a positive input MAPQ
2. raise `MAPQ 0` to 60 at a single locus, unless the pick was a random tie
3. leave an `XS == AS` tie at 0 unless the winner came from a transcript contig or an annotated exon
4. take `max(primary, supplementary)` for a supplementary merge, or 60 at a single locus

### Step 4: Emit records

TARS finalises each record:

- write the remaining alignments to `XA`, rebuild `SA`, update `AS`, `XS`, `NM` and mate fields, remove `MD`
- a record that is unliftable, excluded, over-cap or `AS < 30` fails: a failed primary is unmapped using REDUX
  conventions, a failed supplementary is dropped
- drop absorbed and duplicate supplementaries, and every supplementary of an unmapped primary
- skip expected `inter-transcript spacer` misses, log other lift failures

## Pipeline by sequencing platform

TARS runs the same way on every platform; the input, the aligner and the REDUX settings change. The aligner always runs
against the genome + transcriptome FASTA, and TARS takes its output as written, without sorting.

<details open>
<summary><b>Illumina</b></summary>

![Illumina pipeline](doc/pipeline_illumina.svg)

Input: paired-end FASTQ.

1. `bwa-mem2 mem -Y -T 19 -h 75` (see [Upstream bwa-mem2 flags](#upstream-bwa-mem2-flags)).
2. TARS.
3. REDUX with `-form_consensus`, which merges each group of duplicates into one consensus read.
4. ISOFOX.

</details>

<details>
<summary><b>Ultima</b></summary>

![Ultima pipeline](doc/pipeline_ultima.svg)

Input: the CRAM Ultima delivers, single-end reads.

1. `samtools view` streams the CRAM into UA as SAM. Going through SAM rather than FASTQ keeps Ultima's `tp` and `t0`
   quality tags, which REDUX reads with `-sequencing_type ULTIMA`.
2. UA (Ultima's aligner, v4.2) with `--soft-clipping --min-score 19 --xa 75`, UA's equivalents of bwa-mem2's
   `-Y -T 19 -h 75`. `--tp-output-order reference` writes `tp` in the same order as the read bases in the BAM, which is
   how hmftools reads it.
3. TARS, same command as Illumina.
4. REDUX with `-sequencing_type ULTIMA` and no `-form_consensus`, so duplicates are marked but not merged.
5. ISOFOX.

</details>

<details>
<summary><b>SBX</b></summary>

To be confirmed.

</details>

## Configuration

### TarsApplication

Required arguments:

| Argument       | Type   | Description                                                                                                 |
|----------------|--------|-------------------------------------------------------------------------------------------------------------|
| sample         | String | Sample ID; prefix for each output file (`<sample>.tars.*`)                                                  |
| input_bam      | Path   | Aligner output against the combined FASTA, **name-grouped** (not coord-sorted). Separate with `,` for multiple lane BAMs |
| ref_genome     | Path   | The same combined genome + transcript FASTA used at alignment, with its `.fai` and `.dict` beside it        |
| contig_sidecar | Path   | Contig sidecar TSV from `SpliceFastaBuilder` (`*.rna_contigs_mappings.tsv`)                                 |
| bamtool        | Path   | Path to samtools; concatenates, sorts, and indexes the output                                               |
| output_dir     | Path   | Directory for the lifted BAM and summary file; created if it does not exist                                 |

Optional arguments:

| Argument                       | Type    | Default | Description                                                              |
|--------------------------------|---------|---------|--------------------------------------------------------------------------|
| output_id                      | String  | (none)  | ID inserted into every output filename                                   |
| rna_unmap_regions              | Path    | (none)  | Curated excluded regions (rRNA / 7SL / multi-map zones) whose reads are unmapped in the lifted output using REDUX SAM conventions; see [rna_excluded_regions.38.tsv](https://source.cloud.google.com/hmf-pipeline-development/common-resources-public/+/master:rna/38/rna_excluded_regions.38.tsv) |
| threads                        | Integer | 1       | Worker threads; all records of one read are processed by the same thread |
| supp_implied_min_intron_length | Integer | 21      | Min implied intron length for a primary+supp merge                       |
| supp_implied_max_intron_length | Integer | 1000000 | Max implied intron length for a primary+supp merge                       |
| ref_genome_version             | String  | V37     | Not used by liftback; accepted so existing command lines still run       |
| log_level                      | String  | INFO    | `ERROR`, `WARN`, `INFO`, `DEBUG` or `TRACE`                              |

There is no `ensembl_data_dir`: liftback reads exon and junction annotation from the sidecar, so only `SpliceFastaBuilder`
needs Ensembl.

### SpliceFastaBuilder

Required arguments:

| Argument         | Type | Description                                                              |
|------------------|------|--------------------------------------------------------------------------|
| ensembl_data_dir | Path | Ensembl data cache directory                                             |
| ref_genome       | Path | Genome FASTA the transcript sequences are taken from                     |
| output_dir       | Path | Directory for the contig FASTA and sidecar; created if it does not exist |

Optional arguments:

| Argument           | Type   | Default | Description                                                                              |
|--------------------|--------|---------|------------------------------------------------------------------------------------------|
| ref_genome_version | String | V37     | Sets the chromosome names (`chr1` for V38, `1` for V37) and the output file names; always pass it, `V38` for GRCh38 |
| output_id          | String | (none)  | Replaces the `ref_genome_v38_rna_contigs` prefix of the output files                     |
| log_level          | String | INFO    | `ERROR`, `WARN`, `INFO`, `DEBUG` or `TRACE`                                              |

### Upstream bwa-mem2 flags

Not tars config, but liftback depends on them.

| Setting | Value | What it is |
|---|---|---|
| `-Y` | on | bwa-mem2 soft-clips supplementary alignments; Steps 1 and 2 require it |
| `-T` | 19 | bwa-mem2 minimum alignment score to output; set below the default 30 to retain short-anchor supplementaries for Step 2 |
| `-h` | 75 | bwa-mem2 XA hit cap used by the TARS alignment |

## Example Usage

Build the transcript contigs, once per Ensembl release:

```shell
java -cp tars.jar com.hartwig.hmftools.tars.fasta.SpliceFastaBuilder \
    -ensembl_data_dir /ref_data/ensembl_data_cache/38/ \
    -ref_genome /ref_data/genome.fasta \
    -ref_genome_version V38 \
    -output_dir /ref_data/tars/
```

Add them to the genome FASTA and index the result:

```shell
cat /ref_data/genome.fasta /ref_data/tars/ref_genome_v38_rna_contigs.fasta > /ref_data/genome_plus_tx.fasta
samtools faidx /ref_data/genome_plus_tx.fasta
samtools dict /ref_data/genome_plus_tx.fasta -o /ref_data/genome_plus_tx.dict
bwa-mem2 index /ref_data/genome_plus_tx.fasta
```

Align Illumina reads (see [Pipeline by sequencing platform](#pipeline-by-sequencing-platform) for Ultima), then run TARS:

```shell
bwa-mem2 mem -t 24 -Y -T 19 -h 75 /ref_data/genome_plus_tx.fasta COLO829T_R1.fastq.gz COLO829T_R2.fastq.gz \
    | samtools view -b -o COLO829T.bwa_tx.namegrouped.bam -

java -jar tars.jar \
    -sample COLO829T \
    -input_bam COLO829T.bwa_tx.namegrouped.bam \
    -ref_genome /ref_data/genome_plus_tx.fasta \
    -contig_sidecar /ref_data/tars/ref_genome_v38_rna_contigs.rna_contigs_mappings.tsv \
    -rna_unmap_regions /ref_data/rna/38/rna_excluded_regions.38.tsv \
    -bamtool /path/to/samtools \
    -output_dir /sample_data/tars/ \
    -threads 24
```

## Output

### TarsApplication

Files are named `<sample>.tars[.<output_id>].<file>`.

| File          | Description                                                                               |
|---------------|-------------------------------------------------------------------------------------------|
| `bam` + `bai` | The lifted, coordinate-sorted genomic BAM, ready for REDUX                                |
| `summary.tsv` | Counts of what liftback did, one row per metric: `Metric`, `Value`, `Pct` and `Basis`     |

### SpliceFastaBuilder

Files are named `<prefix>.<file>`, where `<prefix>` is `ref_genome_v38_rna_contigs`, or `output_id` when it is set.

| File                       | Description                                                              |
|----------------------------|--------------------------------------------------------------------------|
| `fasta`                    | The transcript contigs, one per chromosome (`chr1_tx`, `chr2_tx`, ...)   |
| `rna_contigs_mappings.tsv` | The contig sidecar: one row per transcript, mapping it back to its exons |
