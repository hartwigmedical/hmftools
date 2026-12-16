package com.hartwig.hmftools.purple.reseg;

import static java.lang.Math.abs;
import static java.lang.Math.min;
import static java.lang.Math.sqrt;

import static com.hartwig.hmftools.purple.PurpleConstants.RESEG_SUPERSEGMENT_BAF_MAX_DIFF_FACTOR;

import java.util.List;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.purple.GermlineStatus;
import com.hartwig.hmftools.common.purple.SegmentSupport;
import com.hartwig.hmftools.purple.region.ObservedRegion;

public final class SupersegmentIdentifier
{
    // identifies supersegments - contiguous runs of SV-unsupported diploid segments,
    // potentially bridging over isolated skippable germline deletions or short SVs
    private SupersegmentIdentifier() {}

    public static SupersegmentResult identify(final List<ObservedRegion> segmentsInOrder)
    {
        int n = segmentsInOrder.size();

        boolean[] bothContinuousDiploid = new boolean[n];
        boolean[] hasDiploidBafChange = new boolean[n];
        boolean[] canBeSkipped = new boolean[n];

        for(int i = 0; i < n; i++)
        {
            ObservedRegion segment = segmentsInOrder.get(i);

            ObservedRegion prevSegment = i > 0 ? segmentsInOrder.get(i - 1) : null;
            ObservedRegion nextSegment = (i + 1 < n) ? segmentsInOrder.get(i + 1) : null;
            SegmentSupport nextSupport = nextSegment != null ? nextSegment.support() : null;

            bothContinuousDiploid[i] = segment.support() == SegmentSupport.NONE && nextSupport == SegmentSupport.NONE
                    && segment.germlineStatus() == GermlineStatus.DIPLOID;

            if(bothContinuousDiploid[i] && prevSegment != null && prevSegment.germlineStatus() == GermlineStatus.DIPLOID
            && segmentsHaveBafDifference(prevSegment, segment))
            {
                hasDiploidBafChange[i] = true;
            }

            boolean isDeletion = segment.germlineStatus() == GermlineStatus.HOM_DELETION
                    || segment.germlineStatus() == GermlineStatus.HET_DELETION;

            boolean isUnknownBridge = segment.germlineStatus() == GermlineStatus.UNKNOWN && nextSupport != null
                    && segment.support() == nextSupport
                    && (segment.support() == SegmentSupport.DEL || segment.support() == SegmentSupport.DUP);

            canBeSkipped[i] = isDeletion || isUnknownBridge;
        }

        boolean[] rawNewSuperSegment = new boolean[n];

        for(int i = 0; i < n; i++)
        {
            boolean prevBothContinuousDiploid = i > 0 && bothContinuousDiploid[i - 1];
            rawNewSuperSegment[i] = (bothContinuousDiploid[i] && !prevBothContinuousDiploid) || hasDiploidBafChange[i];
        }

        boolean[] skipOver = new boolean[n];

        for(int i = 0; i < n; i++)
        {
            boolean prevBothNone = i > 0 && bothContinuousDiploid[i - 1];
            boolean nextIsRawStart = (i + 1 < n) && rawNewSuperSegment[i + 1];
            skipOver[i] = canBeSkipped[i] && prevBothNone && nextIsRawStart;
        }

        boolean[] newSuperSegment = rawNewSuperSegment.clone();

        for(int i = 0; i < n; i++)
        {
            if(skipOver[i] && i + 1 < n)
                newSuperSegment[i + 1] = false;
        }

        List<Supersegment> supersegments = Lists.newArrayList();
        List<ObservedRegion> excludedSegments = Lists.newArrayList();

        List<ObservedRegion> currentBothNone = null;
        List<ObservedRegion> currentSkippable = null;

        for(int i = 0; i < n; i++)
        {
            ObservedRegion segment = segmentsInOrder.get(i);

            if(newSuperSegment[i])
            {
                if(currentBothNone != null)
                    supersegments.add(new Supersegment(supersegments.size(), currentBothNone, currentSkippable));

                currentBothNone = Lists.newArrayList();
                currentSkippable = Lists.newArrayList();
            }

            if(bothContinuousDiploid[i])
            {
                currentBothNone.add(segment);
            }
            else
            {
                excludedSegments.add(segment);

                if(skipOver[i])
                    currentSkippable.add(segment);
            }
        }

        if(currentBothNone != null)
            supersegments.add(new Supersegment(supersegments.size(), currentBothNone, currentSkippable));

        return new SupersegmentResult(supersegments, excludedSegments);
    }

    private static boolean segmentsHaveBafDifference(final ObservedRegion first, final ObservedRegion second)
    {
        // check for evidence of a BAF-based copy number change
        if(first.bafCount() == 0 || second.bafCount() == 0)
            return false;

        double bafDiffThreshold = RESEG_SUPERSEGMENT_BAF_MAX_DIFF_FACTOR + 0.5 / sqrt(min(first.bafCount(), second.bafCount()));

        return abs(first.observedBAF() - second.observedBAF()) > bafDiffThreshold;
    }
}
