package com.hartwig.hmftools.cup.vis.section

import java.math.BigDecimal
import java.math.MathContext
import java.math.RoundingMode

object LabelFormatter
{
    const val CANCER_TYPE_LABEL_WRAP_WIDTH: Int = 20

    fun roundToDecimalPlaces(value: Double, decimalPlaces: Int): String
    {
        val rounded: BigDecimal = BigDecimal(value).setScale(decimalPlaces, RoundingMode.HALF_EVEN)
        val label: String = rounded.stripTrailingZeros().toPlainString()
        return label
    }

    fun roundToSignificantDigits(value: Double, significantDigits: Int): String
    {
        val rounded: BigDecimal = BigDecimal(value).round(MathContext(significantDigits, RoundingMode.HALF_EVEN))
        val label: String = rounded.stripTrailingZeros().toPlainString()
        return label
    }

    fun wrap(text: String, width: Int): String
    {
        val words: List<String> = text.split(Regex("(?<=[ /])"))

        val lines: MutableList<String> = mutableListOf()
        var currentLine: String = ""

        for(word in words)
        {
            val wordFitsOnLine: Boolean = currentLine.length + word.trimEnd().length <= width

            if(currentLine.isEmpty() || wordFitsOnLine)
            {
                currentLine += word
            }
            else
            {
                lines.add(currentLine.trimEnd())
                currentLine = word
            }
        }

        lines.add(currentLine.trimEnd())

        return lines.joinToString("\n")
    }

}
