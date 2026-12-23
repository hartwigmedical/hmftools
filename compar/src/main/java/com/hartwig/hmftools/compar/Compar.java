package com.hartwig.hmftools.compar;

import static java.lang.Math.min;

import static com.hartwig.hmftools.common.perf.PerformanceCounter.runTimeMinsStr;
import static com.hartwig.hmftools.compar.ComparConfig.CMP_LOGGER;
import static com.hartwig.hmftools.compar.common.WriteType.FIELD_CONFIG;

import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.Callable;

import com.google.common.collect.Lists;
import com.hartwig.hmftools.common.perf.TaskExecutor;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.compar.resource.PanelChangeCache;
import com.hartwig.hmftools.compar.resource.ResourceCompar;

import org.jetbrains.annotations.NotNull;

public class Compar
{
    private final ConfigBuilder mConfigBuilder;
    private final ComparConfig mConfig;

    public Compar(final ConfigBuilder configBuilder)
    {
        mConfigBuilder = configBuilder;
        mConfig = new ComparConfig(configBuilder);
    }

    public void run()
    {
        if(!mConfig.isValid())
        {
            CMP_LOGGER.error("invalid config");
            System.exit(1);
        }

        if(mConfig.SampleIds.isEmpty())
        {
            CMP_LOGGER.error("no samples specified");
            System.exit(1);
        }

        if(mConfig.multiSample())
        {
            CMP_LOGGER.info("running comparison for {} sample(s)", mConfig.SampleIds.size());
        }

        FieldCheckCache fieldCheckCache = new FieldCheckCache(mConfig.StrictFieldConfig);

        if(!fieldCheckCache.processOverridesFile(mConfig))
        {
            System.exit(1);
        }

        PanelChangeCache panelChanges = null;

        if(mConfig.OldResourcesDir != null)
        {
            panelChanges = new PanelChangeCache();

            if(!new ResourceCompar(mConfigBuilder).run(panelChanges))
            {
                System.exit(1);
            }
        }

        MismatchWriter writer = new MismatchWriter(mConfig, panelChanges);

        if(!writer.initialiseOutputFiles(fieldCheckCache))
        {
            System.exit(1);
        }

        long startTimeMs = System.currentTimeMillis();

        if(mConfig.Threads > 1)
        {
            List<ComparTask> sampleTasks = Lists.newArrayList();

            for(int i = 0; i < min(mConfig.SampleIds.size(), mConfig.Threads); ++i)
            {
                sampleTasks.add(new ComparTask(i, mConfig, fieldCheckCache, writer));
            }

            int taskIndex = 0;
            for(String sampleId : mConfig.SampleIds)
            {
                if(taskIndex >= sampleTasks.size())
                    taskIndex = 0;

                sampleTasks.get(taskIndex).getSampleIds().add(sampleId);

                ++taskIndex;
            }

            final List<Callable<Void>> callableList = new ArrayList<>(sampleTasks);
            TaskExecutor.executeTasks(callableList, mConfig.Threads);
        }
        else
        {
            ComparTask sampleTask = new ComparTask(0, mConfig, fieldCheckCache, writer);
            sampleTask.getSampleIds().addAll(mConfig.SampleIds);
            sampleTask.call();
        }

        writer.close();

        if(mConfig.WriteTypes.contains(FIELD_CONFIG))
        {
            fieldCheckCache.writeFieldOverridesFile(mConfig);
        }

        if(mConfig.multiSample())
        {
            CMP_LOGGER.info("comparison of {} samples complete, mins({})", mConfig.SampleIds.size(), runTimeMinsStr(startTimeMs));
        }
        else
        {
            CMP_LOGGER.info("comparison complete");
        }
    }

    public static void main(@NotNull final String[] args)
    {
        ConfigBuilder configBuilder = new ConfigBuilder("Compar");
        ComparConfig.addConfig(configBuilder);

        configBuilder.checkAndParseCommandLine(args);

        Compar compar = new Compar(configBuilder);
        compar.run();
    }
}
