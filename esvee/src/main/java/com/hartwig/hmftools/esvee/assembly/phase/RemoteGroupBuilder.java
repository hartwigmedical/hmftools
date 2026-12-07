package com.hartwig.hmftools.esvee.assembly.phase;

import static java.lang.String.format;

import static com.hartwig.hmftools.esvee.assembly.AssemblyConfig.SV_LOGGER;
import static com.hartwig.hmftools.esvee.assembly.AssemblyConstants.REMOTE_PHASING_MIN_READS;
import static com.hartwig.hmftools.esvee.assembly.phase.PhaseGroupBuilder.linkToPhaseGroups;
import static com.hartwig.hmftools.esvee.common.SvConstants.hasPairedReads;

import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;
import java.util.Set;

import com.google.common.collect.Lists;
import com.google.common.collect.Sets;
import com.hartwig.hmftools.esvee.assembly.AssemblyConfig;
import com.hartwig.hmftools.esvee.assembly.read.Read;
import com.hartwig.hmftools.esvee.assembly.types.SupportRead;
import com.hartwig.hmftools.esvee.assembly.types.JunctionAssembly;
import com.hartwig.hmftools.esvee.assembly.types.JunctionGroup;
import com.hartwig.hmftools.esvee.assembly.types.PhaseGroup;
import com.hartwig.hmftools.esvee.assembly.types.RemoteRegion;
import com.hartwig.hmftools.esvee.assembly.types.ThreadTask;
import com.hartwig.hmftools.esvee.assembly.output.PhaseGroupBuildWriter;
import com.hartwig.hmftools.common.perf.TaskQueue;

public class RemoteGroupBuilder extends ThreadTask
{
    private final AssemblyConfig mConfig;
    private final PhaseGroupBuildWriter mWriter;
    private final TaskQueue mJunctionGroups;
    private final Map<String,List<JunctionGroup>> mJunctionGroupMap;

    private final Set<PhaseGroup> mPhaseGroupsSets;
    private final List<PhaseGroup> mRemovedPhaseGroups;

    public RemoteGroupBuilder(
            final AssemblyConfig config, final TaskQueue junctionGroups,
            final Map<String,List<JunctionGroup>> junctionGroupMap, final PhaseGroupBuildWriter writer)
    {
        super("RemotePhaseGroups");

        mConfig = config;
        mWriter = writer;
        mJunctionGroups = junctionGroups;
        mJunctionGroupMap = junctionGroupMap;

        mPhaseGroupsSets = Sets.newHashSet();
        mRemovedPhaseGroups = Lists.newArrayList();
    }

    public Set<PhaseGroup> phaseGroups()
    {
        return mPhaseGroupsSets;
    }
    public List<PhaseGroup> removedPhaseGroups() { return mRemovedPhaseGroups; }

    @Override
    public void run()
    {
        while(true)
        {
            try
            {
                mPerfCounter.start();

                JunctionGroup junctionGroup = (JunctionGroup)mJunctionGroups.removeItem();

                for(JunctionAssembly assembly : junctionGroup.junctionAssemblies())
                {
                    findRemotePhasedAssemblies(junctionGroup, assembly);
                }

                stopCheckLog(format("juncGroup(%s)", junctionGroup), AssemblyConfig.PerfLogTime);
            }
            catch(NoSuchElementException e)
            {
                SV_LOGGER.trace("all phase tasks complete");
                break;
            }
            catch(Exception e)
            {
                e.printStackTrace();
                System.exit(1);
            }
        }
    }

    private void findRemotePhasedAssemblies(final JunctionGroup junctionGroup, final JunctionAssembly assembly)
    {
        // for the given assembly, looks in all overlapping other junction groups (based on remote regions and ref-side soft-clips
        if(assembly.remoteRegions().isEmpty())
            return;

        Set<JunctionGroup> linkedJunctionGroups = Sets.newHashSet();

        for(RemoteRegion region : assembly.remoteRegions())
        {
            if(isFiltered(region))
                continue;

            List<JunctionGroup> overlappingJunctions = findOverlappingJunctionGroups(junctionGroup, region);

            if(overlappingJunctions == null)
                continue;

            linkedJunctionGroups.addAll(overlappingJunctions);
        }

        for(JunctionGroup otherJunctionGroup : linkedJunctionGroups)
        {
            for(JunctionAssembly otherAssembly : otherJunctionGroup.junctionAssemblies())
            {
                if(assembly == otherAssembly)
                    continue;

                if(doCheckAssemblyPhasing(assembly, otherAssembly, false, null, null, null))
                {
                    return;
                }

                if(!canPhaseAssemblies(assembly, otherAssembly))
                    continue;

                doCheckAssemblyPhasing(assembly, otherAssembly, true, mPhaseGroupsSets, mRemovedPhaseGroups, mWriter);
            }
        }
    }

    private boolean canPhaseAssemblies(final JunctionAssembly assembly, final JunctionAssembly otherAssembly)
    {
        RemoteRegion overlappingRegion = assembly.remoteRegions().stream()
                .filter(x -> x.overlapsAssembly(otherAssembly)).findFirst().orElse(null);

        if(overlappingRegion == null)
            return false;

        if(hasPairedReads())
        {
            if(!assembliesShareReads(overlappingRegion, otherAssembly, REMOTE_PHASING_MIN_READS))
            {
                return false;
            }
        }

        return true;
    }

    private synchronized static boolean doCheckAssemblyPhasing(
            final JunctionAssembly assembly, final JunctionAssembly otherAssembly, boolean formLink,
            final Set<PhaseGroup> phaseGroups, final List<PhaseGroup> removedPhaseGroups, final PhaseGroupBuildWriter writer)
    {
        if(formLink)
        {
            // check again if assemblies have been linked while this thread was checking if they needed to be
            if(!assembliesAlreadyPhased(assembly, otherAssembly))
            {
                linkToPhaseGroups(assembly.phaseGroup(), assembly, otherAssembly, phaseGroups, removedPhaseGroups, writer, "Remote");
            }

            return true;
        }
        else
        {
            return assembliesAlreadyPhased(assembly, otherAssembly);
        }
    }

    private static boolean assembliesAlreadyPhased(final JunctionAssembly first, final JunctionAssembly second)
    {
        // this and the linking method may need to be managed with a lock
        return first.phaseGroup() != null && first.phaseGroup() == second.phaseGroup();
    }

    private boolean assembliesShareReads(final RemoteRegion firstRegion, final JunctionAssembly second, int minSharedReads)
    {
        // tests matching reads in both the junction reads and any extension reads (ie discordant)

        int firstReadCount = firstRegion.readIds().size();
        int secondReadCount = second.supportCount() + second.candidateSupport().size();

        if(firstReadCount < minSharedReads || secondReadCount < minSharedReads)
            return false;

        int matchedCount = 0;

        for(String readId : firstRegion.readIds())
        {
            if(hasMatchingSupportRead(second.support(), readId))
            {
                ++matchedCount;

                if(matchedCount >= minSharedReads)
                    return true;

                continue;
            }

            if(hasMatchingRead(second.candidateSupport(), readId))
            {
                ++matchedCount;

                if(matchedCount >= minSharedReads)
                    return true;

                continue;
            }
        }

        return false;
    }

    private static boolean hasMatchingSupportRead(final List<SupportRead> support, final String readId)
    {
        for(SupportRead supportRead : support)
        {
            if(supportRead.id().equals(readId))
            {
                return true;
            }
        }

        return false;
    }

    private static boolean hasMatchingRead(final List<Read> support, final String readId)
    {
        for(Read supportRead : support)
        {
            if(supportRead.id().equals(readId))
            {
                return true;
            }
        }

        return false;
    }

    private List<JunctionGroup> findOverlappingJunctionGroups(final JunctionGroup assemblyJunctionGroup, final RemoteRegion region)
    {
        List<JunctionGroup> junctionGroups = mJunctionGroupMap.get(region.Chromosome);

        if(junctionGroups == null)
            return Collections.emptyList();

        int startIndex;

        if(assemblyJunctionGroup.chromosome().equals(region.Chromosome) && assemblyJunctionGroup.overlapsRemoteRegion(region))
        {
            startIndex = assemblyJunctionGroup.index();
        }
        else
        {
            // make use of the binary search for junction groups to find the closest index
            startIndex = JunctionGroup.binarySearch(region.start(), junctionGroups);
        }

        List<JunctionGroup> overlapGroups = Lists.newArrayList();

        for(int d = 0; d <= 1; ++d)
        {
            boolean searchUp = (d == 0);

            int index = searchUp ? startIndex + 1 : startIndex;

            while(index >= 0 && index < junctionGroups.size())
            {
                if(!junctionGroups.get(index).overlapsRemoteRegion(region))
                    break;

                overlapGroups.add(junctionGroups.get(index));

                if(searchUp)
                    ++index;
                else
                    --index;
            }
        }

        return overlapGroups;
    }

    private boolean isFiltered(final RemoteRegion region)
    {
        // ignore any remote region filtered out by config
        if(!mConfig.SpecificChrRegions.hasFilters())
            return false;

        if(mConfig.SpecificChrRegions.excludeChromosome(region.Chromosome))
            return true;

        if(mConfig.SpecificChrRegions.Regions.isEmpty())
            return false;

        return mConfig.SpecificChrRegions.Regions.stream().noneMatch(x -> x.overlaps(region));
    }
}
