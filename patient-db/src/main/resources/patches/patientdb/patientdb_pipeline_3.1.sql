####
# SQL updates for Pipeline release 3.1

ALTER TABLE rnaStatistics
    DROP COLUMN enrichedGenePercent;

DROP TABLE IF EXISTS virusBreakend;

RENAME TABLE virusAnnotation TO virusReport;

ALTER TABLE virusReport
    DROP COLUMN taxid,
    DROP COLUMN expectedClonalCoverage,
    DROP COLUMN likelihood,
    ADD COLUMN virusGroup VARCHAR(255) NOT NULL AFTER virusName,
    ADD COLUMN copiesPerTumorCell DOUBLE AFTER meanCoverage,
    ADD COLUMN clonalityStatus VARCHAR(255) NOT NULL AFTER copiesPerTumorCell;

