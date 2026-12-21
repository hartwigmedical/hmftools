package com.hartwig.hmftools.compar.resource;

import static com.hartwig.hmftools.common.fusion.KnownFusionData.FLD_HIGH_IMPACT_PROM;
import static com.hartwig.hmftools.common.fusion.KnownFusionData.FLD_KNOWN_EXON_DOWN_RANGE;
import static com.hartwig.hmftools.common.fusion.KnownFusionData.FLD_KNOWN_EXON_TRANS;
import static com.hartwig.hmftools.common.fusion.KnownFusionData.FLD_KNOWN_EXON_UP_RANGE;
import static com.hartwig.hmftools.common.fusion.KnownFusionData.FLD_OVERRIDES;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.PROMISCUOUS_3;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.PROMISCUOUS_5;
import static com.hartwig.hmftools.common.fusion.KnownFusionType.PROMISCUOUS_BOTH;
import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ITEM_DELIM;
import static com.hartwig.hmftools.compar.common.CategoryType.DISRUPTION;
import static com.hartwig.hmftools.compar.common.CategoryType.FUSION;
import static com.hartwig.hmftools.compar.common.CategoryType.GERMLINE_AMP_DEL;
import static com.hartwig.hmftools.compar.common.CategoryType.GERMLINE_SV;
import static com.hartwig.hmftools.compar.common.CategoryType.SOMATIC_VARIANT;
import static com.hartwig.hmftools.compar.common.CurationType.PANEL_DEFN;
import static com.hartwig.hmftools.compar.common.MismatchType.NEW_ONLY;
import static com.hartwig.hmftools.compar.common.MismatchType.OLD_ONLY;
import static com.hartwig.hmftools.compar.common.MismatchType.VALUE;
import static com.hartwig.hmftools.compar.resource.ResourceDefinition.FLD_REPORT_DISRUPTION;
import static com.hartwig.hmftools.compar.resource.ResourceDefinition.FLD_REPORT_GERMLINE_AMPLIFICATION;
import static com.hartwig.hmftools.compar.resource.ResourceDefinition.FLD_REPORT_GERMLINE_DELETION;
import static com.hartwig.hmftools.compar.resource.ResourceDefinition.FLD_REPORT_GERMLINE_DISRUPTION;
import static com.hartwig.hmftools.compar.resource.ResourceDefinition.FLD_REPORT_MISSENSE;
import static com.hartwig.hmftools.compar.resource.ResourceDefinition.FLD_REPORT_NONSENSE;
import static com.hartwig.hmftools.compar.resource.ResourceDefinition.FLD_REPORT_SOMATIC_HOTSPOT;
import static com.hartwig.hmftools.compar.resource.ResourceDefinition.FLD_REPORT_SPLICE;

import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.Set;

import com.google.common.collect.Maps;
import com.google.common.collect.Sets;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.Mismatch;
import com.hartwig.hmftools.compar.common.MismatchType;
import com.hartwig.hmftools.compar.common.field.FieldValue;
import com.hartwig.hmftools.compar.linx.FusionData;

import org.jetbrains.annotations.Nullable;

public class PanelChangeCache
{
    private final Map<String, ResourceChange> mChanges = Maps.newHashMap();

    private static final List<String> FILE_NAMES = List.of("DriverGenePanel.38.tsv", "known_fusion_data.38.csv");

    private static final Map<CategoryType, List<String>> REPORTING_FIELDS = Map.of(
            GERMLINE_AMP_DEL, List.of(FLD_REPORT_GERMLINE_DELETION, FLD_REPORT_GERMLINE_AMPLIFICATION),
            DISRUPTION, List.of(FLD_REPORT_DISRUPTION),
            GERMLINE_SV, List.of(FLD_REPORT_GERMLINE_DISRUPTION),
            SOMATIC_VARIANT, List.of(FLD_REPORT_MISSENSE, FLD_REPORT_NONSENSE, FLD_REPORT_SPLICE, FLD_REPORT_SOMATIC_HOTSPOT),
            FUSION, List.of(FLD_KNOWN_EXON_TRANS, FLD_KNOWN_EXON_UP_RANGE, FLD_KNOWN_EXON_DOWN_RANGE, FLD_HIGH_IMPACT_PROM, FLD_OVERRIDES));

    private record ResourceChange(MismatchType type, Map<String, String> changedValues)
    {
    }

    void loadChanges(final ResourceFileComparison fileComparison)
    {
        ResourceFilePair filePair = fileComparison.filePair();

        if(filePair.oldPath() == null || filePair.newPath() == null || !FILE_NAMES.contains(filePair.fileName()))
            return;

        for(ResourceMismatch mismatch : fileComparison.mismatches())
        {
            if(mismatch.type() == OLD_ONLY || mismatch.type() == NEW_ONLY)
            {
                mChanges.put(mismatch.key(), new ResourceChange(mismatch.type(), Collections.emptyMap()));
            }
            else if(mismatch.type() == VALUE && !mismatch.key().isEmpty())
            {
                Map<String, FieldValue> oldValues = fileComparison.oldFile().fieldValues(mismatch.oldLines().get(0));
                Map<String, FieldValue> newValues = fileComparison.newFile().fieldValues(mismatch.newLines().get(0));
                Map<String, String> changedValues = Maps.newHashMap();

                for(FieldValue newValue : newValues.values())
                {
                    FieldValue oldValue = oldValues.get(newValue.name());

                    if(oldValue == null || !oldValue.displayValue().equals(newValue.displayValue()))
                        changedValues.put(newValue.name(), newValue.displayValue());
                }

                mChanges.put(mismatch.key(), new ResourceChange(VALUE, changedValues));
            }
        }
    }

    @Nullable
    public String suggestedComment(final Mismatch mismatch)
    {
        CategoryType category = mismatch.nonNullItem().category();
        List<String> fields = REPORTING_FIELDS.get(category);

        if(fields == null || !reportabilityChanged(mismatch))
            return null;

        Set<String> keys = category == FUSION ? knownFusionKeys(mismatch) : Set.of(mismatch.nonNullItem().geneName());
        Set<String> changes = Sets.newLinkedHashSet();

        for(String key : keys)
        {
            addChanges(mChanges.get(key), fields, changes);
        }

        return changes.isEmpty() ? null : PANEL_DEFN + ": " + String.join(", ", changes);
    }

    private static boolean reportabilityChanged(final Mismatch mismatch)
    {
        return switch(mismatch.Type)
        {
            case OLD_ONLY -> mismatch.OldItem.reportable();
            case NEW_ONLY -> mismatch.NewItem.reportable();
            case VALUE -> mismatch.OldItem.reportable() != mismatch.NewItem.reportable();
            default -> false;
        };
    }

    private static Set<String> knownFusionKeys(final Mismatch mismatch)
    {
        Set<String> keys = Sets.newLinkedHashSet();

        for(ComparableItem item : Arrays.asList(mismatch.OldItem, mismatch.NewItem))
        {
            if(item != null)
            {
                FusionData fusion = (FusionData) item;
                String fiveGene = fusion.BreakendFive.Breakend.gene();
                String threeGene = fusion.BreakendThree.Breakend.gene();
                String reportedType = fusion.Fusion.reportedType();

                List<String> knownTypes = reportedType.equals(PROMISCUOUS_BOTH)
                        ? List.of(PROMISCUOUS_5.toString(), PROMISCUOUS_3.toString())
                        : List.of(reportedType);

                for(String knownType : knownTypes)
                {
                    keys.add(String.join(ITEM_DELIM, knownType, fiveGene, threeGene));
                    keys.add(String.join(ITEM_DELIM, knownType, fiveGene, ""));
                    keys.add(String.join(ITEM_DELIM, knownType, "", threeGene));
                }
            }
        }

        return keys;
    }

    private static void addChanges(@Nullable final ResourceChange change, final List<String> fields, final Set<String> changes)
    {
        if(change == null)
            return;

        if(change.type() == NEW_ONLY)
        {
            changes.add("Added");
        }
        else if(change.type() == OLD_ONLY)
        {
            changes.add("Removed");
        }
        else
        {
            for(String field : fields)
            {
                if(change.changedValues().containsKey(field))
                    changes.add(field + "=" + change.changedValues().get(field));
            }
        }
    }
}
