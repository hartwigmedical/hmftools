package com.hartwig.hmftools.qsee.vis.feature

import com.hartwig.hmftools.qsee.feature.FeatureType
import com.hartwig.hmftools.qsee.feature.category.GcBiasPrep.FIELD_GC_BUCKET
import com.hartwig.hmftools.qsee.vis.core.DistributionPlot
import com.hartwig.hmftools.qsee.vis.core.MissingDataPlot
import com.hartwig.hmftools.qsee.vis.data.getPlotDataFor
import org.jetbrains.kotlinx.dataframe.AnyFrame
import org.jetbrains.letsPlot.intern.FeatureList
import org.jetbrains.letsPlot.intern.Plot
import org.jetbrains.letsPlot.label.labs
import org.jetbrains.letsPlot.scale.scaleXContinuous

object GcBiasPlot : FeaturePlot
{
    override fun create(visData: AnyFrame): Plot
    {
        val plotLabels: FeatureList = labs(title = "GC bias", x = "GC proportion", y = "Normalised median read depth")

        val plotData: AnyFrame = visData.getPlotDataFor(FeatureType.GC_BIAS)
        if(plotData.rowsCount() == 0)
            return MissingDataPlot.create(plotLabels)

        validateColumns(plotData, listOf(FIELD_GC_BUCKET))

        val plot: Plot = DistributionPlot.create(plotData, FIELD_GC_BUCKET) +
                scaleXContinuous(format = "{d}%")

        return plot + plotLabels
    }
}
