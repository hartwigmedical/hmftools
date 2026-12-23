package com.hartwig.hmftools.common.plot.canvas

import kotlin.math.max
import kotlin.math.min

import org.jetbrains.letsPlot.commons.geometry.DoubleRectangle
import org.jetbrains.letsPlot.commons.interval.DoubleSpan
import org.jetbrains.letsPlot.facet.facetGrid
import org.jetbrains.letsPlot.geom.geomPoint
import org.jetbrains.letsPlot.intern.Feature
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.letsPlot
import org.jetbrains.letsPlot.themes.elementBlank
import org.jetbrains.letsPlot.themes.elementText
import org.jetbrains.letsPlot.themes.theme
import org.jetbrains.letsPlot.themes.themeVoid

class SideAnnotatedCell private constructor(
    val subjectCell: CanvasCell,
    val side: Side,
    private val annotationPlot: Plot,
    private val annotationDecorations: Decorations,
    val alignToPanel: Boolean
) : CanvasCell
{
    private val thickness: Double = annotationDecorations.size(side)

    override val decorations: Decorations get() = when(side)
    {
        Side.TOP -> subjectCell.decorations.copy(top = subjectCell.decorations.top + thickness)
        Side.BOTTOM -> subjectCell.decorations.copy(bottom = subjectCell.decorations.bottom + thickness)
        Side.LEFT -> subjectCell.decorations.copy(left = subjectCell.decorations.left + thickness)
        Side.RIGHT -> subjectCell.decorations.copy(right = subjectCell.decorations.right + thickness)
    }

    override val freeSides: Set<Side> = subjectCell.freeSides

    internal fun copy(): SideAnnotatedCell
    {
        val subjectCellCopy: CanvasCell = CanvasCell.fromFigure(subjectCell)
        val copiedCell = SideAnnotatedCell(subjectCellCopy, side, annotationPlot, annotationDecorations, alignToPanel)
        return copiedCell
    }

    /*
    Example: Right annotation, aligned to outer bounds

    |  LL[ panel A ]R  | T |  <- annotation aligned to outer bounds
    |      x axis      | T |

    ^..................^      <- subject cell outer bounds
                       ^...^  <- annotation thickness
    ^......................^  <- overlay bounds

    |    : outer bounds
    [ ]  : panel bounds
    L, R : decorations of the subject cell
    T    : annotation text
    */

    override fun alignTo(outerBounds: DoubleRectangle, panelBounds: DoubleRectangle): List<AlignedPlot>
    {
        val annotatedBounds: DoubleRectangle = if(side in freeSides) outerBounds else when(side)
        {
            Side.TOP -> DoubleRectangle(
                xRange = outerBounds.xRange(),
                yRange = DoubleSpan(max(outerBounds.top, panelBounds.top - decorations.top), outerBounds.bottom)
            )
            Side.BOTTOM -> DoubleRectangle(
                xRange = outerBounds.xRange(),
                yRange = DoubleSpan(outerBounds.top, min(outerBounds.bottom, panelBounds.bottom + decorations.bottom))
            )
            Side.LEFT -> DoubleRectangle(
                xRange = DoubleSpan(max(outerBounds.left, panelBounds.left - decorations.left), outerBounds.right),
                yRange = outerBounds.yRange()
            )
            Side.RIGHT -> DoubleRectangle(
                xRange = DoubleSpan(outerBounds.left, min(outerBounds.right, panelBounds.right + decorations.right)),
                yRange = outerBounds.yRange()
            )
        }

        val subjectOuterBounds: DoubleRectangle = when(side)
        {
            Side.TOP -> DoubleRectangle(
                xRange = annotatedBounds.xRange(),
                yRange = DoubleSpan(annotatedBounds.top + thickness, annotatedBounds.bottom)
            )
            Side.BOTTOM -> DoubleRectangle(
                xRange = annotatedBounds.xRange(),
                yRange = DoubleSpan(annotatedBounds.top, annotatedBounds.bottom - thickness)
            )
            Side.LEFT -> DoubleRectangle(
                xRange = DoubleSpan(annotatedBounds.left + thickness, annotatedBounds.right),
                yRange = annotatedBounds.yRange()
            )
            Side.RIGHT -> DoubleRectangle(
                xRange = DoubleSpan(annotatedBounds.left, annotatedBounds.right - thickness),
                yRange = annotatedBounds.yRange()
            )
        }

        val subjectAlignedPlots: List<AlignedPlot> = subjectCell.alignTo(subjectOuterBounds, panelBounds)

        val alongBounds: DoubleRectangle = if(alignToPanel) panelBounds else annotatedBounds

        val overlayBounds: DoubleRectangle = when(side)
        {
            Side.TOP, Side.BOTTOM -> DoubleRectangle(
                xRange = alongBounds.xRange(),
                yRange = annotatedBounds.yRange()
            )
            Side.LEFT, Side.RIGHT -> DoubleRectangle(
                xRange = annotatedBounds.xRange(),
                yRange = alongBounds.yRange()
            )
        }

        val annotationAlignedPlot = AlignedPlot(annotationPlot, overlayBounds)

        val alignedPlots: List<AlignedPlot> = subjectAlignedPlots + annotationAlignedPlot
        return alignedPlots
    }

    companion object
    {
        private const val COL_X: String = "x"
        private const val COL_Y: String = "y"
        private const val FACET_COLUMN: String = "annotation"

        fun create(
            subjectCell: CanvasCell,
            side: Side,
            text: String,
            textTheme: Map<String, Any>? = null,  // provide `elementText(...)`
            alignToPanel: Boolean = false
        ): SideAnnotatedCell
        {
            val annotationPlot: Plot = createAnnotationPlot(side, text, textTheme)
            val annotationDecorations: Decorations = CanvasPlot.calcDecorationSizes(annotationPlot)

            val annotatedCell = SideAnnotatedCell(subjectCell, side, annotationPlot, annotationDecorations, alignToPanel)
            return annotatedCell
        }

        private fun createAnnotationPlot(side: Side, text: String, textTheme: Map<String, Any>?): Plot
        {
            val resolvedTextTheme: Map<String, Any> = textTheme ?: elementText()

            val sideText: Feature = when(side)
            {
                Side.TOP -> theme(plotTitle = resolvedTextTheme) + labs(title = text)
                Side.BOTTOM -> theme(axisTitleX = resolvedTextTheme) + labs(x = text)
                Side.LEFT -> theme(axisTitleY = resolvedTextTheme) + labs(y = text)

                // Lets-plot currently doesn't support rotation of axis title, so draw as a facet strip instead to ensure text direction is top to bottom
                Side.RIGHT -> theme(stripTextY = resolvedTextTheme, stripBackground = elementBlank(), stripSpacingX = 0) + facetGrid(y = FACET_COLUMN)
            }

            val plotData: Map<String, List<Any>> = mapOf(
                COL_X to listOf(0),
                COL_Y to listOf(0),
                FACET_COLUMN to listOf(text)
            )

            val plot: Plot = letsPlot(plotData) { x = COL_X; y = COL_Y } +
                    geomPoint(alpha = 0) +
                    themeVoid() +
                    theme(
                        plotMargin = 0,
                        plotInset = 0,
                        plotTitlePosition = "plot",
                        plotBackground = elementBlank(),
                        panelBackground = elementBlank(),
                    ).legendPositionNone() +
                    sideText

            return plot
        }
    }
}
