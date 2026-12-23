package com.hartwig.hmftools.common.bam.reader.benchmark;

enum BaseQualUse
{
    // Every record is used, with its base quals.
    ALWAYS,
    // Records are filtered before base quals are decoded, and only passed records are used, with their base quals.
    PASSED_ONLY,
    // Every record is used, without base quals.
    NEVER
}
