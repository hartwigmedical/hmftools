package com.hartwig.hmftools.common.fonts;

import java.io.InputStream;

public final class NimbusSans
{
    public static final String FAMILY = "NimbusSanL";

    private static final String REGULAR_RESOURCE = "fonts/NimbusSansL-Regular.ttf";
    private static final String BOLD_RESOURCE = "fonts/NimbusSansL-Bold.ttf";

    private NimbusSans() {}

    public static InputStream openRegular()
    {
        return openResource(REGULAR_RESOURCE);
    }

    public static InputStream openBold()
    {
        return openResource(BOLD_RESOURCE);
    }

    private static InputStream openResource(final String resourcePath)
    {
        InputStream stream = NimbusSans.class.getClassLoader().getResourceAsStream(resourcePath);

        if(stream == null)
            throw new IllegalStateException("Missing font resource: " + resourcePath);

        return stream;
    }
}
