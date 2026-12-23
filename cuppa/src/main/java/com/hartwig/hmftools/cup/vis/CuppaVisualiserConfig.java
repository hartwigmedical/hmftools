package com.hartwig.hmftools.cup.vis;

import static com.hartwig.hmftools.common.cuppa.CuppaPredictions.VIS_DATA_FILE_ID;

import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.common.utils.config.ConfigUtils;

public class CuppaVisualiserConfig
{
    public final String VisDataFile;
    public final String PlotFile;

    public static final String VIS_DATA_FILE = "vis_data_file";
    public static final String VIS_DATA_FILE_DESC = "Path to the vis data file, i.e. *." + VIS_DATA_FILE_ID;

    public static final String PLOT_FILE = "plot_file";
    public static final String PLOT_FILE_DESC = "Path to the output plot file (.pdf)";

    public CuppaVisualiserConfig(final String visDataFile, final String plotFile)
    {
        VisDataFile = visDataFile;
        PlotFile = plotFile;
    }

    public CuppaVisualiserConfig(final ConfigBuilder configBuilder)
    {
        this(configBuilder.getValue(VIS_DATA_FILE), configBuilder.getValue(PLOT_FILE));
    }

    public static void registerConfig(final ConfigBuilder configBuilder)
    {
        configBuilder.addPath(VIS_DATA_FILE, true, VIS_DATA_FILE_DESC);
        configBuilder.addConfigItem(PLOT_FILE, true, PLOT_FILE_DESC);

        ConfigUtils.addLoggingOptions(configBuilder);
    }
}
