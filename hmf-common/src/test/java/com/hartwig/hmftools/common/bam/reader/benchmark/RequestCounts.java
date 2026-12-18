package com.hartwig.hmftools.common.bam.reader.benchmark;

import static java.lang.Math.max;

import java.io.File;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import com.hartwig.hmftools.common.bam.reader.benchmark.ParallelBamReaderBenchmark.Scenario;
import com.hartwig.hmftools.common.bam.reader.benchmark.ParallelBamReaderBenchmark.Scope;
import com.hartwig.hmftools.common.utils.file.DelimFileReader;

// The requests per thread of each scenario, from a user TSV kept in line with the input data, and a multiplier for other
// input sizes and machine speeds. A read's request count is the requests per thread × multiplier × threads, at least one.
record RequestCounts(
        Map<Scenario, Double> requestsPerThread,
        double multiplier
)
{
    enum Column
    {
        Style,
        Reader,
        Scope,
        BaseQualUse,
        PassFraction,
        RequestsPerThread
    }

    // Every scenario needs a row, so none silently runs a default request count. Rows for other scenarios are allowed.
    static RequestCounts load(File tsv, double multiplier, List<Scenario> scenarios)
    {
        if(!(multiplier > 0))
        {
            throw new IllegalArgumentException("request multiplier must be positive: " + multiplier);
        }
        Map<Scenario, Double> requestsPerThread = new HashMap<>();
        try(DelimFileReader reader = new DelimFileReader(tsv.getPath()))
        {
            List<String> missingColumns = Arrays.stream(Column.values())
                    .filter(column -> !reader.hasColumn(column))
                    .map(Column::name)
                    .toList();
            if(!missingColumns.isEmpty())
            {
                throw new IllegalArgumentException(tsv + " lacks columns: " + missingColumns);
            }
            for(DelimFileReader.Row row : reader)
            {
                Scenario scenario = new Scenario(
                        row.get(Column.Style), BenchmarkReader.valueOf(row.get(Column.Reader)), Scope.valueOf(row.get(Column.Scope)),
                        BaseQualUse.valueOf(row.get(Column.BaseQualUse)), row.getDouble(Column.PassFraction));
                double requests = row.getDouble(Column.RequestsPerThread);
                if(!(requests > 0))
                {
                    throw new IllegalArgumentException(tsv + " has non-positive requests per thread for " + scenario);
                }
                if(requestsPerThread.put(scenario, requests) != null)
                {
                    throw new IllegalArgumentException(tsv + " has more than one row for " + scenario);
                }
            }
        }

        List<Scenario> missing = scenarios.stream().filter(scenario -> !requestsPerThread.containsKey(scenario)).toList();
        if(!missing.isEmpty())
        {
            throw new IllegalArgumentException(tsv + " lacks requests per thread for: " + missing);
        }
        return new RequestCounts(requestsPerThread, multiplier);
    }

    int requestCount(Scenario scenario, int threads)
    {
        return max(1, (int) Math.round(requestsPerThread.get(scenario) * multiplier * threads));
    }
}
