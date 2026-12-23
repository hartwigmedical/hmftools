package com.hartwig.hmftools.compar.resource;

import java.util.List;

import org.jetbrains.annotations.Nullable;

public record ResourceFileComparison(
        ResourceFilePair filePair, List<ResourceMismatch> mismatches, @Nullable ResourceFile oldFile, @Nullable ResourceFile newFile)
{
}
