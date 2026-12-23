package com.hartwig.hmftools.compar;

import static com.hartwig.hmftools.common.utils.config.CommonConfig.CUPPA_DIR_CFG;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;
import java.util.Collections;
import java.util.List;

import javax.imageio.ImageIO;

import com.hartwig.hmftools.common.cuppa.CuppaPredictions;
import com.hartwig.hmftools.common.utils.config.ConfigBuilder;
import com.hartwig.hmftools.compar.common.CategoryType;
import com.hartwig.hmftools.compar.common.ComparableImage;
import com.hartwig.hmftools.compar.common.MatchLevel;
import com.hartwig.hmftools.compar.common.Mismatch;
import com.hartwig.hmftools.compar.common.MismatchType;
import com.hartwig.hmftools.compar.common.PipelineSourcePaths;
import com.hartwig.hmftools.compar.common.SourceType;
import com.hartwig.hmftools.compar.common.field.FieldInfo;
import com.hartwig.hmftools.compar.cuppa.CuppaImageComparer;
import com.hartwig.hmftools.compar.cuppa.CuppaImageData;

import org.apache.pdfbox.pdmodel.PDDocument;
import org.apache.pdfbox.pdmodel.PDPage;
import org.apache.pdfbox.pdmodel.PDPageContentStream;
import org.apache.pdfbox.pdmodel.common.PDRectangle;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;

public class ComparableImageTest
{
    @Rule
    public TemporaryFolder temp = new TemporaryFolder();

    private static final int TEST_IMAGE_WIDTH = 10;
    private static final int TEST_IMAGE_HEIGHT = 10;
    private static final String TEST_IMAGE_NAME = "test";
    private static final String TEST_SAMPLE_ID = "TEST_SAMPLE";

    @Test
    public void imageKeysDoNotDependOnFilename() throws IOException
    {
        File oldFile = temp.newFile("OLD_SAMPLE.cuppa.png");
        File newFile = temp.newFile("NEW_SAMPLE.cuppa.png");
        BufferedImage image = new BufferedImage(10, 10, BufferedImage.TYPE_INT_RGB);
        ImageIO.write(image, "png", oldFile);
        ImageIO.write(image, "png", newFile);
        List<FieldInfo> fields = new CuppaImageComparer(new ComparConfig(), Collections.emptyMap()).fieldsList();
        CuppaImageData oldImage = new CuppaImageData(CuppaImageComparer.IMAGE_NAME, oldFile.getPath(), fields);
        CuppaImageData newImage = new CuppaImageData(CuppaImageComparer.IMAGE_NAME, newFile.getPath(), fields);

        assertTrue(oldImage.matches(newImage));
        assertEquals(CuppaImageComparer.IMAGE_NAME, oldImage.key());
        assertEquals(oldImage.key(), newImage.key());
    }

    // regression: image data built without the comparer's fields threw a NullPointerException on any pixel difference
    @Test
    public void testCuppaImageComparerLoadFromFile() throws IOException
    {
        CuppaImageComparer comparer = new CuppaImageComparer(new ComparConfig(), Collections.emptyMap());
        ComparableItem oldImage = loadCuppaImage(comparer, SourceType.OLD, Color.WHITE);
        ComparableItem newImage = loadCuppaImage(comparer, SourceType.NEW, Color.BLACK);

        Mismatch mismatch = oldImage.findMismatch(comparer, newImage, MatchLevel.DETAILED, false);

        assertEquals(MismatchType.VALUE, mismatch.Type);
    }

    private ComparableItem loadCuppaImage(final CuppaImageComparer comparer, final SourceType sourceType, final Color color)
            throws IOException
    {
        File cuppaDir = temp.newFolder(sourceType.configStr());
        writeTestPdf(CuppaPredictions.generateVisPdfFilename(cuppaDir.getPath(), TEST_SAMPLE_ID), color);

        ConfigBuilder configBuilder = new ConfigBuilder();
        PipelineSourcePaths.registerConfig(configBuilder);
        configBuilder.setValue(CUPPA_DIR_CFG + "_" + sourceType.configStr(), cuppaDir.getAbsolutePath());
        PipelineSourcePaths paths = PipelineSourcePaths.fromConfig(sourceType, configBuilder);

        return comparer.loadFromFile(TEST_SAMPLE_ID, null, paths).get(0);
    }

    private static void writeTestPdf(final String path, final Color color) throws IOException
    {
        try(PDDocument document = new PDDocument())
        {
            PDPage page = new PDPage(new PDRectangle(TEST_IMAGE_WIDTH, TEST_IMAGE_HEIGHT));
            document.addPage(page);

            try(PDPageContentStream contentStream = new PDPageContentStream(document, page))
            {
                contentStream.setNonStrokingColor(color);
                contentStream.addRect(0, 0, TEST_IMAGE_WIDTH, TEST_IMAGE_HEIGHT);
                contentStream.fill();
            }

            document.save(path);
        }
    }

    private static class TestImageData extends ComparableImage
    {
        public TestImageData(String name, BufferedImage image)
        {
            super(name, image);
        }

        @Override
        public CategoryType category()
        {
            return null;
        }
    }

    private TestImageData createTestBlackAndWhiteImage(int width, int height, double blackProportion)
    {
        BufferedImage image = new BufferedImage(width, height, BufferedImage.TYPE_INT_RGB);
        Graphics2D g2d = image.createGraphics();

        int blackWhiteHeightMidpoint = (int) (height * blackProportion);

        g2d.setColor(Color.WHITE);
        g2d.fillRect(0, 0, width, blackWhiteHeightMidpoint);

        g2d.setColor(Color.BLACK);
        g2d.fillRect(0, blackWhiteHeightMidpoint, width, height - blackWhiteHeightMidpoint);

        g2d.dispose();
        return new TestImageData(TEST_IMAGE_NAME, image);
    }

    private TestImageData createTestBlackAndWhiteImage(double blackProportion)
    {
        return createTestBlackAndWhiteImage(TEST_IMAGE_WIDTH, TEST_IMAGE_HEIGHT, blackProportion);
    }

    /* TODO: restore tests
    @Test
    public void differentDimensionsProduceDimensionMismatch()
    {
        TestImageData whiteImage1 = createTestBlackAndWhiteImage(1, 1, 0);
        TestImageData whiteImage2 = createTestBlackAndWhiteImage(2, 2, 0);

        Mismatch mismatch = whiteImage1.findMismatch(whiteImage2, MatchLevel.DETAILED, true);

        assertEquals(MismatchType.VALUE, mismatch.Type);

        String expectedDiffString = String.format("%s(%dx%d/%dx%d)", FLD_DIMENSIONS, 1, 1, 2, 2);
        assertEquals(expectedDiffString, mismatch.DiffValues.get(0));
    }

    @Test
    public void identicalWhiteImagesMatch()
    {
        TestImageData whiteImage1 = createTestBlackAndWhiteImage(0);
        TestImageData whiteImage2 = createTestBlackAndWhiteImage(0);

        Mismatch mismatch = whiteImage1.findMismatch(whiteImage2, MatchLevel.DETAILED, makeFieldConfig(), true);

        assertEquals(MismatchType.FULL_MATCH, mismatch.Type);
    }

    @Test
    public void whiteVsBlackImageHas100PercentMismatch()
    {
        TestImageData whiteImage = createTestBlackAndWhiteImage(0);
        TestImageData blackImage = createTestBlackAndWhiteImage(1);

        Mismatch mismatch = whiteImage.findMismatch(blackImage, MatchLevel.DETAILED, makeFieldConfig(), true);

        assertEquals(MismatchType.VALUE, mismatch.Type);

        String expectedDiffString = String.format("%s(%.3f=%d/%d)", FLD_PIXELS, 1.0,
                TEST_IMAGE_WIDTH * TEST_IMAGE_HEIGHT, TEST_IMAGE_WIDTH * TEST_IMAGE_HEIGHT);
        assertEquals(expectedDiffString, mismatch.DiffValues.get(0));
    }

    @Test
    public void whiteVsHalfBlackHalfWhiteImageHas50PercentMismatch()
    {
        TestImageData whiteImage = createTestBlackAndWhiteImage(0);
        TestImageData mixedImage = createTestBlackAndWhiteImage(0.5);

        Mismatch mismatch = whiteImage.findMismatch(mixedImage, MatchLevel.DETAILED, makeFieldConfig(), true);

        assertEquals(MismatchType.VALUE, mismatch.Type);

        String expectedDiffString =
                String.format("%s(%.3f=%d/%d)", FLD_PIXELS, 0.5, 50, TEST_IMAGE_WIDTH * TEST_IMAGE_HEIGHT);
        assertEquals(expectedDiffString, mismatch.DiffValues.get(0));
    }

    private static FieldCheckCache makeFieldConfig()
    {
        FieldCheckCache fieldConfig = new FieldCheckCache();
        for(Field field : ImageComparer.buildFields(null, 0.))
        {
            fieldConfig.registerField(null, field);
        }
        return fieldConfig;
    }
    */
}
