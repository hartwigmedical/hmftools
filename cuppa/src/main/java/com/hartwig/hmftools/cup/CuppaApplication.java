package com.hartwig.hmftools.cup;

import static com.hartwig.hmftools.cup.common.CupConstants.CUP_LOGGER;
import static com.hartwig.hmftools.cup.common.CupConstants.APP_NAME;
import static com.hartwig.hmftools.common.cuppa.CuppaPredictions.VIS_DATA_FILE_ID;
import static com.hartwig.hmftools.common.cuppa.CuppaPredictions.VIS_PDF_FILE_ID;
import static com.hartwig.hmftools.common.cuppa.CuppaPredictions.generateVisDataTsvFilename;
import static com.hartwig.hmftools.common.cuppa.CuppaPredictions.generateVisPdfFilename;

import java.io.File;
import java.util.StringJoiner;

import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.cup.prep.CuppaDataPrep;
import com.hartwig.hmftools.cup.prep.PrepConfig;
import com.hartwig.hmftools.cup.vis.CuppaVisualiser;
import com.hartwig.hmftools.cup.vis.CuppaVisualiserConfig;
import com.hartwig.hmftools.cup.vis.data.ClassifierGroup;

public class CuppaApplication
{
    public final PrepConfig mPrepConfig;
    public final CuppaConfig mCuppaConfig;

    private String mFeaturesPath;

    private static final String PYTHON_LOG_FORMAT = "'%(asctime)s.%(msecs)03d [python] %(levelname)s %(name)s.%(funcName)s | %(message)s'";

    public CuppaApplication(final ConfigBuilder configBuilder)
    {
        mPrepConfig = new PrepConfig(configBuilder);
        mCuppaConfig = new CuppaConfig(configBuilder);
    }

    public void createOutputDirIfNotExist()
    {
        File outputDir = new File(mPrepConfig.OutputDir);
        if(!outputDir.exists())
        {
            CUP_LOGGER.info("Creating output dir: " + outputDir);
            outputDir.mkdir();
        }
    }

    public void extractFeatures()
    {
        if(mCuppaConfig.FeaturesPath != null)
        {
            CUP_LOGGER.info("Using pre-extracted features at: " + mCuppaConfig.FeaturesPath);
            mFeaturesPath = mCuppaConfig.FeaturesPath;
            return;
        }

        CuppaDataPrep prep = new CuppaDataPrep(mPrepConfig);
        prep.run();

        mFeaturesPath = prep.getOutputPath(null);
    }

    public void predict()
    {
        PythonInterpreter pythonInterpreter = new PythonInterpreter(mCuppaConfig.PythonPath);

        StringJoiner args = new StringJoiner(" ");

        args.add("-m cuppa.predict");
        args.add("--classifier_path").add(mCuppaConfig.ClassifierPath);
        args.add("--features_path").add(mFeaturesPath);
        args.add("--output_dir").add(mPrepConfig.OutputDir);

        if(mCuppaConfig.SampleId != null)
            args.add("--sample_id").add(mCuppaConfig.SampleId);

        if(mCuppaConfig.ClfGroup != null)
            args.add("--clf_group").add(mCuppaConfig.ClfGroup);

        if(mCuppaConfig.CvPredictionsPath != null)
            args.add("--cv_predictions_path").add(mCuppaConfig.CvPredictionsPath);

        args.add("--log_format").add(PYTHON_LOG_FORMAT);

        ShellCommand command = pythonInterpreter.command(args.toString());
        command.run();
    }

    public void plot()
    {
        if(ClassifierGroup.RNA.name().equalsIgnoreCase(mCuppaConfig.ClfGroup))
        {
            CUP_LOGGER.warn("Skipping plotting predictions as it is unsupported in RNA-only mode");
            return;
        }

        String outputDir = mPrepConfig.OutputDir;
        String sampleId = mCuppaConfig.SampleId;

        String visDataFile;
        String plotFile;

        if(sampleId != null)
        {
            visDataFile = generateVisDataTsvFilename(outputDir, sampleId);
            plotFile = generateVisPdfFilename(outputDir, sampleId);
        }
        else
        {
            visDataFile = outputDir + VIS_DATA_FILE_ID;
            plotFile = outputDir + VIS_PDF_FILE_ID;
        }

        CuppaVisualiserConfig visualiserConfig = new CuppaVisualiserConfig(visDataFile, plotFile);
        CuppaVisualiser.run(visualiserConfig);
    }

    public static void main(String[] args)
    {
        ConfigBuilder config = new ConfigBuilder(APP_NAME);

        PrepConfig.registerConfig(config);
        CuppaConfig.registerConfig(config);

        config.checkAndParseCommandLine(args);

        CuppaApplication runner = new CuppaApplication(config);
        runner.createOutputDirIfNotExist();
        runner.extractFeatures();
        runner.predict();
        runner.plot();
    }
}
