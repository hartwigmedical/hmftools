package com.hartwig.hmftools.qsee.vis

import java.awt.Font
import java.awt.GraphicsEnvironment
import java.awt.geom.Dimension2D
import java.io.File
import java.io.InputStream
import java.io.StringReader

import com.hartwig.hmftools.common.fonts.NimbusSans
import com.hartwig.hmftools.qsee.common.QseeConstants.QC_LOGGER
import de.rototor.pdfbox.graphics2d.PdfBoxGraphics2D
import org.apache.batik.anim.dom.SAXSVGDocumentFactory
import org.apache.batik.bridge.BridgeContext
import org.apache.batik.bridge.DefaultFontFamilyResolver
import org.apache.batik.bridge.DocumentLoader
import org.apache.batik.bridge.FontFamilyResolver
import org.apache.batik.bridge.GVTBuilder
import org.apache.batik.bridge.UserAgentAdapter
import org.apache.batik.gvt.GraphicsNode
import org.apache.batik.gvt.font.AWTFontFamily
import org.apache.batik.gvt.font.GVTFontFamily
import org.apache.batik.util.XMLResourceDescriptor
import org.apache.pdfbox.pdmodel.PDDocument
import org.apache.pdfbox.pdmodel.PDPage
import org.apache.pdfbox.pdmodel.PDPageContentStream
import org.apache.pdfbox.pdmodel.common.PDRectangle
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.core.util.PlotSvgExport
import org.jetbrains.letsPlot.intern.toSpec
import org.w3c.dom.svg.SVGDocument

class ReportPdfWriter(pageWidthInches: Double, pageHeightInches: Double)
{
    private val pageSize: PDRectangle = PDRectangle(
        (pageWidthInches * POINTS_PER_INCH).toFloat(),
        (pageHeightInches * POINTS_PER_INCH).toFloat()
    )

    init
    {
        registerFont(NimbusSans.openRegular())
        registerFont(NimbusSans.openBold())
    }

    private fun registerFont(fontStream: InputStream)
    {
        val font: Font = fontStream.use { stream -> Font.createFont(Font.TRUETYPE_FONT, stream) }

        val graphicsEnvironment: GraphicsEnvironment = GraphicsEnvironment.getLocalGraphicsEnvironment()

        if(!graphicsEnvironment.registerFont(font))
            QC_LOGGER.warn("Font({}) already installed on system, using the installed version", font.fontName)
    }

    fun write(pages: List<Figure>, pdfPath: String)
    {
        QC_LOGGER.info("Writing PDF: {}", pdfPath)

        val pdfFile = File(pdfPath)

        PDDocument().use { document ->
            for(page in pages)
                addPdfPage(document, page)

            document.save(pdfFile)
        }
    }

    private fun addPdfPage(document: PDDocument, page: Figure)
    {
        val pageSpec: MutableMap<String, Any> = page.toSpec().toMutableMap()
        val svg: String = PlotSvgExport.buildSvgImageFromRawSpecs(pageSpec)
        val svgReader = StringReader(svg)

        val documentFactory = SAXSVGDocumentFactory(XML_PARSER_CLASS_NAME)
        val svgDocument: SVGDocument = documentFactory.createSVGDocument(SVG_DOCUMENT_URI, svgReader)

        val userAgent = ReportUserAgent()
        val documentLoader = DocumentLoader(userAgent)
        val bridgeContext = BridgeContext(userAgent, documentLoader)

        val graphicsBuilder = GVTBuilder()
        val svgRootNode: GraphicsNode = graphicsBuilder.build(bridgeContext, svgDocument)

        val svgSize: Dimension2D = bridgeContext.documentSize
        val scaleX: Double = pageSize.width / svgSize.width
        val scaleY: Double = pageSize.height / svgSize.height

        val graphics = PdfBoxGraphics2D(document, pageSize.width, pageSize.height)
        graphics.scale(scaleX, scaleY)
        svgRootNode.paint(graphics)
        graphics.dispose()

        val pdfPage = PDPage(pageSize)
        document.addPage(pdfPage)

        PDPageContentStream(document, pdfPage).use { contentStream ->
            contentStream.drawForm(graphics.xFormObject)
        }
    }

    private class ReportUserAgent : UserAgentAdapter()
    {
        override fun getFontFamilyResolver(): FontFamilyResolver = SansSerifToNimbusSansResolver
    }

    // Render the lets-plot default font family "sans-serif" with NimbusSans instead of the system font
    private object SansSerifToNimbusSansResolver : FontFamilyResolver by DefaultFontFamilyResolver.SINGLETON
    {
        private const val SANS_SERIF: String = "sans-serif"

        override fun resolve(familyName: String): GVTFontFamily?
        {
            if(familyName.equals(SANS_SERIF, ignoreCase = true))
                return AWTFontFamily(NimbusSans.FAMILY)

            return DefaultFontFamilyResolver.SINGLETON.resolve(familyName)
        }
    }

    companion object
    {
        private const val POINTS_PER_INCH: Double = 72.0

        private val XML_PARSER_CLASS_NAME: String? = XMLResourceDescriptor.getXMLParserClassName()

        private const val SVG_DOCUMENT_URI: String = "file:///page.svg"
    }
}
