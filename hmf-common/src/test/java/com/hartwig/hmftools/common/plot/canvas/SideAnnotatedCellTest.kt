package com.hartwig.hmftools.common.plot.canvas

import java.io.StringReader
import javax.xml.parsers.DocumentBuilder
import javax.xml.parsers.DocumentBuilderFactory
import org.jetbrains.letsPlot.core.util.PlotSvgExport
import org.jetbrains.letsPlot.geom.geomPoint
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.intern.figure.SubPlotsFigure
import org.jetbrains.letsPlot.label.ggtitle
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.themes.elementRect
import org.jetbrains.letsPlot.themes.theme
import org.jetbrains.letsPlot.themes.themeBW
import org.junit.Assert.assertEquals
import org.junit.Test
import org.w3c.dom.Document
import org.w3c.dom.Element
import org.w3c.dom.NodeList
import org.xml.sax.InputSource

class SideAnnotatedCellTest
{
    @Test
    fun annotationDoesNotShrinkPanelWithLargerDecoration()
    {
        val plots = CanvasGrid(
            rows = listOf(
                listOf(createTestPlot(title = "Plot title"), createTestPlot(title = null))
            )
        )

        val titledPlots: CanvasCell = plots.annotate(Side.TOP, "Page title")

        val canvasPage = CanvasPage(
            rootCell = titledPlots,
            pageWidth = 1000.0,
            pageHeight = 800.0
        )

        val page: SubPlotsFigure = canvasPage.arrange()

        val panelHeights: List<Double> = extractPanelHeights(page)

        assertEquals(2, panelHeights.size)
        assertEquals(panelHeights[0], panelHeights[1], 1e-6)
    }

    private fun createTestPlot(title: String?): Plot
    {
        val data: Map<String, List<Int>> = mapOf("x" to listOf(1, 2), "y" to listOf(1, 2))

        val untitledPlot: Plot = letsPlot(data) { x = "x"; y = "y" } +
                geomPoint() +
                themeBW() +
                theme(panelBorder = elementRect(color = PANEL_BORDER_COLOR))
        val plot: Plot = if(title != null) untitledPlot + ggtitle(title) else untitledPlot
        return plot
    }

    private fun extractPanelHeights(page: SubPlotsFigure): List<Double>
    {
        val svg: String = PlotSvgExport.buildSvgImageFromRawSpecs(page.toSpec())
        val documentBuilder: DocumentBuilder = DocumentBuilderFactory.newInstance().newDocumentBuilder()
        val svgDocument: Document = documentBuilder.parse(InputSource(StringReader(svg)))
        val rects: NodeList = svgDocument.getElementsByTagName("rect")

        val panelBorders: List<Element> = (0 until rects.length)
            .map { index -> rects.item(index) as Element }
            .filter { rect -> rect.getAttribute("stroke") == PANEL_BORDER_RGB }

        val panelHeights: List<Double> = panelBorders.map { rect -> rect.getAttribute("height").toDouble() }
        return panelHeights
    }

    companion object
    {
        private const val PANEL_BORDER_COLOR: String = "red"
        private const val PANEL_BORDER_RGB: String = "rgb(255,0,0)"
    }
}
