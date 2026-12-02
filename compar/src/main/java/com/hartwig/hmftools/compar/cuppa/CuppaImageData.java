package com.hartwig.hmftools.compar.cuppa;

import static com.hartwig.hmftools.compar.common.CategoryType.CUPPA_IMAGE;

import java.util.List;

import com.hartwig.hmftools.compar.common.ComparableImage;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.field.FieldInfo;

public class CuppaImageData extends ComparableImage
{
    public CuppaImageData(final String name, final String path, final List<FieldInfo> fields)
    {
        super(name, path, fields);
    }

    @Override
    public CategoryType category() { return CUPPA_IMAGE; }
}
