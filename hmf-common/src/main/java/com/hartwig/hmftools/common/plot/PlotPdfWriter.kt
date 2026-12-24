package com.hartwig.hmftools.common.plot

import java.awt.Font
import java.awt.GraphicsEnvironment
import java.awt.geom.Dimension2D
import java.io.File
import java.io.InputStream
import java.io.StringReader
import kotlin.math.min

import com.hartwig.hmftools.common.fonts.NimbusSans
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
import org.apache.logging.log4j.LogManager
import org.apache.logging.log4j.Logger
import org.apache.pdfbox.pdmodel.PDDocument
import org.apache.pdfbox.pdmodel.PDPage
import org.apache.pdfbox.pdmodel.PDPageContentStream
import org.apache.pdfbox.pdmodel.common.PDRectangle
import org.jetbrains.letsPlot.Figure
import org.jetbrains.letsPlot.core.util.PlotSvgExport
import org.jetbrains.letsPlot.intern.toSpec
import org.w3c.dom.svg.SVGDocument

sealed interface PageSizing
{
    data class FitToPlot(val pxPerInch: Double) : PageSizing
    data class Fixed(val pageSize: PDRectangle) : PageSizing
}

class PlotPdfWriter(private val pageSizing: PageSizing)
{
    fun write(plots: List<Figure>, pdfPath: String)
    {
        LOGGER.info("Writing PDF: {}", pdfPath)

        PDDocument().use { document ->
            for(plot in plots)
            {
                val renderedSvg: RenderedSvg = renderSvg(plot)
                val pageSize: PDRectangle = pageSizeFor(renderedSvg)
                addPage(document, renderedSvg, pageSize)
            }

            document.save(File(pdfPath))
        }
    }

    private fun pageSizeFor(renderedSvg: RenderedSvg): PDRectangle
    {
        return when(pageSizing)
        {
            is PageSizing.Fixed -> pageSizing.pageSize

            is PageSizing.FitToPlot ->
            {
                val pointsPerPx: Double = POINTS_PER_INCH / pageSizing.pxPerInch
                PDRectangle(
                    (renderedSvg.size.width * pointsPerPx).toFloat(),
                    (renderedSvg.size.height * pointsPerPx).toFloat()
                )
            }
        }
    }

    private class RenderedSvg(val rootNode: GraphicsNode, val size: Dimension2D)

    private fun renderSvg(plot: Figure): RenderedSvg
    {
        val plotSpec: MutableMap<String, Any> = plot.toSpec().toMutableMap()
        val svg: String = PlotSvgExport.buildSvgImageFromRawSpecs(plotSpec)
        val svgReader = StringReader(svg)

        val xmlParserClassName: String? = XMLResourceDescriptor.getXMLParserClassName()
        val documentFactory = SAXSVGDocumentFactory(xmlParserClassName)

        val svgDocumentUri: String = "file:///page.svg"
        val svgDocument: SVGDocument = documentFactory.createSVGDocument(svgDocumentUri, svgReader)

        val userAgent = PlotUserAgent()
        val documentLoader = DocumentLoader(userAgent)
        val bridgeContext = BridgeContext(userAgent, documentLoader)

        val graphicsBuilder = GVTBuilder()
        val svgRootNode: GraphicsNode = graphicsBuilder.build(bridgeContext, svgDocument)

        val renderedSvg = RenderedSvg(rootNode = svgRootNode, size = bridgeContext.documentSize)
        return renderedSvg
    }

    private fun addPage(document: PDDocument, renderedSvg: RenderedSvg, pageSize: PDRectangle)
    {
        val svgSize: Dimension2D = renderedSvg.size

        val pointsPerPx: Double = min(pageSize.width / svgSize.width, pageSize.height / svgSize.height)
        val offsetX: Double = (pageSize.width - svgSize.width * pointsPerPx) / 2
        val offsetY: Double = (pageSize.height - svgSize.height * pointsPerPx) / 2

        val graphics = PdfBoxGraphics2D(document, pageSize.width, pageSize.height)
        graphics.translate(offsetX, offsetY)
        graphics.scale(pointsPerPx, pointsPerPx)
        renderedSvg.rootNode.paint(graphics)
        graphics.dispose()

        val pdfPage = PDPage(pageSize)
        document.addPage(pdfPage)

        PDPageContentStream(document, pdfPage).use { contentStream ->
            contentStream.drawForm(graphics.xFormObject)
        }
    }

    private class PlotUserAgent : UserAgentAdapter()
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
        private val LOGGER: Logger = LogManager.getLogger(PlotPdfWriter::class.java)
        private const val POINTS_PER_INCH: Double = 72.0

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
                LOGGER.warn("Font({}) already installed on system, using the installed version", font.fontName)
        }
    }
}
