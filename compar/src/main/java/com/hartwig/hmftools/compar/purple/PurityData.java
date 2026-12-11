package com.hartwig.hmftools.compar.purple;

import static com.hartwig.hmftools.common.utils.file.FileDelimiters.ITEM_DELIM;
import static com.hartwig.hmftools.compar.ComparConfig.CMP_LOGGER;
import static com.hartwig.hmftools.compar.common.CategoryType.PURITY;

import java.util.List;
import java.util.stream.Collectors;

import com.hartwig.hmftools.common.purple.PurityContext;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.ComparableItem;
import com.hartwig.hmftools.compar.common.ExpectedValue;
import com.hartwig.hmftools.compar.common.field.FieldInfo;

import org.jetbrains.annotations.Nullable;

public class PurityData extends ComparableItem
{
    @Nullable
    public final PurityContext Purity;

    public PurityData(final PurityContext purityContext, final List<FieldInfo> fields)
    {
        addDoubleValue(PurityComparer.Fields.Purity.toString(), purityContext.bestFit().purity(), fields);
        addDoubleValue(PurityComparer.Fields.Ploidy.toString(), purityContext.bestFit().ploidy(), fields);
        addDoubleValue(PurityComparer.Fields.Contamination.toString(), purityContext.qc().contamination(), fields);

        addIntValue(PurityComparer.Fields.CopyNumberSegments.toString(), purityContext.qc().copyNumberSegments(), fields);

        addIntValue(
                PurityComparer.Fields.UnsupportedCopyNumberSegments.toString(), purityContext.qc().unsupportedCopyNumberSegments(),
                fields);

        addIntValue(PurityComparer.Fields.SvTmb.toString(), purityContext.svTumorMutationalBurden(), fields);

        addStringValue(
                PurityComparer.Fields.QcStatus.toString(),
                purityContext.qc().status().stream().map(x -> x.toString()).collect(Collectors.joining(ITEM_DELIM)),
                fields);

        addStringValue(PurityComparer.Fields.Gender.toString(), purityContext.gender().toString(), fields);

        addStringValue(
                PurityComparer.Fields.GermlineAberrations.toString(),
                purityContext.qc().germlineAberrations().stream().map(x -> x.toString()).collect(Collectors.joining(ITEM_DELIM)),
                fields);

        addStringValue(PurityComparer.Fields.FitMethod.toString(), purityContext.method().toString(), fields);

        addDoubleValue(PurityComparer.Fields.TincLevel.toString(), purityContext.qc().tincLevel(), fields);

        Purity = purityContext;
    }

    public PurityData(final List<ExpectedValue> expectedValues, final List<FieldInfo> fields)
    {
        for(ExpectedValue expectedValue : expectedValues)
        {
            String fieldName = expectedValue.FieldName;
            PurityComparer.Fields field = PurityComparer.Fields.valueOf(fieldName);

            switch(field)
            {
                case Purity:
                case Ploidy:
                case Contamination:
                case TincLevel:
                    addDoubleValue(field.toString(), Double.valueOf(expectedValue.Value), fields);
                    break;

                case CopyNumberSegments:
                case UnsupportedCopyNumberSegments:
                case SvTmb:
                    addIntValue(field.toString(), Integer.valueOf(expectedValue.Value), fields);
                    break;

                case QcStatus:
                case Gender:
                case GermlineAberrations:
                case FitMethod:
                    addStringValue(field.toString(), expectedValue.Value, fields);
                    break;

                default:
                    CMP_LOGGER.error("unknown purity field: {}", expectedValue);
            }
        }

        Purity = null;
    }

    public CategoryType category() { return PURITY; }

    @Override
    public String key() { return ""; }

    @Override
    public boolean matches(final ComparableItem other)
    {
        // a single record for each sample
        return true;
    }
}
