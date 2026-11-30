package com.hartwig.hmftools.tars.common;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

// Constants shared across TARS: app and file names, bwa-mem scoring, and liftback thresholds.
public final class TarsConstants
{
    public static final Logger TARS_LOGGER = LogManager.getLogger(TarsConstants.class);
    public static final String APP_NAME = "Tars";
    public static final String FILE_ID = "tars";

    // transcript contig suffix, e.g. chr1_tx
    public static final String TRANSCRIPT_CONTIG_SUFFIX = "_tx";

    public static final int MAX_MERGED_DELETION_BP = 5;

    // bwa-mem scoring, used when re-scoring a placement against the genome
    public static final int MATCH = 1;
    public static final int MISMATCH = -4;
    public static final int GAP_OPEN = -6;
    public static final int GAP_EXTEND = -1;

    // short overhang gate, see README Step 1
    public static final int MIN_OVERHANG_SCORE = 5;
    public static final int MAX_SHORT_OVERHANG_LENGTH = 12;

    public static final int DEFAULT_CONFIDENT_MAP_QUALITY = 60; // see README Step 4

    // bwa runs with -T 19; this restores its default -T 30 after lift-back, see README Step 4
    public static final int MIN_ALIGNMENT_SCORE = 30;

    // max DEL/DUP/INV size for MAPQ 0 supplementary and mate picks, see README Steps 2.1 and 3
    public static final int LOCAL_SV_MAX_LENGTH = 1_000_000;

    // supplementary merge defaults, see README Step 2
    public static final int MIN_IMPLIED_INTRON_LENGTH = 21;
    public static final int MAX_IMPLIED_INTRON_LENGTH = 1_000_000;
    public static final int MAX_SUPP_MERGES = 2;
    public static final int SUPP_MERGE_MAX_OVERLAP_BASES = 5;
}
