package com.hartwig.hmftools.orange.report.chapters;

import static com.hartwig.hmftools.orange.report.ReportResources.FULL_PAGE_IMAGE_HEIGHT;
import static com.hartwig.hmftools.orange.report.ReportResources.FULL_PAGE_IMAGE_WIDTH;

import java.io.File;
import java.io.IOException;

import com.hartwig.hmftools.datamodel.orange.OrangeRecord;
import com.hartwig.hmftools.orange.report.DocumentContext;
import com.hartwig.hmftools.orange.report.PlotPathResolver;
import com.hartwig.hmftools.orange.report.ReportResources;
import com.hartwig.hmftools.orange.algo.QcStatusInterpretation;

import org.apache.pdfbox.Loader;
import org.apache.pdfbox.multipdf.LayerUtility;
import org.apache.pdfbox.pdmodel.PDDocument;
import org.apache.pdfbox.pdmodel.common.PDRectangle;
import org.apache.pdfbox.pdmodel.graphics.form.PDFormXObject;
import org.jetbrains.annotations.NotNull;

public class CuppaChapter implements ReportChapter
{
    private static final PDRectangle A4_LANDSCAPE = new PDRectangle(PDRectangle.A4.getHeight(), PDRectangle.A4.getWidth());

    private final OrangeRecord mReport;
    private final PlotPathResolver mPlotPathResolver;
    private final ReportResources mReportResources;

    public CuppaChapter(final OrangeRecord report, final PlotPathResolver plotPathResolver, final ReportResources reportResources)
    {
        mReport = report;
        mPlotPathResolver = plotPathResolver;
        mReportResources = reportResources;
    }

    @NotNull
    @Override
    public String name()
    {
        return "Tissue of Origin";
    }

    @NotNull
    @Override
    public PDRectangle pageSize()
    {
        return A4_LANDSCAPE;
    }

    @Override
    public void render(@NotNull final DocumentContext document) throws IOException
    {
        document.addParagraph(name(), mReportResources.chapterTitleStyle());

        if(mReport.plots().cuppaSummaryPlot() == null)
        {
            document.addParagraph(ReportResources.NOT_AVAILABLE, mReportResources.tableContentStyle());
            return;
        }

        File cuppaPlotFile = new File(mPlotPathResolver.resolve(mReport.plots().cuppaSummaryPlot()));

        try(PDDocument cuppaDocument = Loader.loadPDF(cuppaPlotFile))
        {
            LayerUtility layerUtility = new LayerUtility(document.document());
            PDFormXObject cuppaPage = layerUtility.importPageAsForm(cuppaDocument, 0);
            document.addForm(cuppaPage, FULL_PAGE_IMAGE_WIDTH, FULL_PAGE_IMAGE_HEIGHT);
        }
    }
}
