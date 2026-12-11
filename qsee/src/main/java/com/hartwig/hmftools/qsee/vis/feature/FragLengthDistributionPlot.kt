package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.category.FragLengthDistributionPrep.FIELD_FRAG_LENGTH
import com.hartwig.hmftools.qsee.vis.core.DistributionPlot
import com.hartwig.hmftools.qsee.vis.core.MissingDataPlot
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.scale.scaleXContinuous

object FragLengthDistributionPlot : FeaturePlot
{
    override fun create(visData: AnyFrame): Plot
    {
        val plotLabels: FeatureList = labs(title = "Fragment length", x = "Fragment length", y = "Fragments")

        val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.FRAG_LENGTH_DISTRIBUTION)
        if(plotData.rowsCount() == 0)
            return MissingDataPlot.create(plotLabels)

        validateColumns(plotData, listOf(FIELD_FRAG_LENGTH))

        val plot: Plot = DistributionPlot.create(plotData, FIELD_FRAG_LENGTH, showPeaks = true, mirrored = true) +
                scaleXContinuous(format = "d")

        return plot + plotLabels
    }
}
