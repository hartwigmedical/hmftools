import pandas as pd

from tests.mock_data import MockCvOutput
from cuppa.performance.performance_stats import PerformanceStatsBuilder, PerformanceStats


class TestPerformanceStatsBuilder:
    def test_can_build_from_pred_summ(self):
        pred_summ = MockCvOutput.pred_summ
        builder = PerformanceStatsBuilder(pred_summ)

        perf = builder.build()

        assert list(perf.columns) == ['class', 'clf_name', 'n_total', 'n_predicted', 'n_correct', 'recall', 'precision']
        assert isinstance(perf, PerformanceStats)


class TestPerformanceStats:

    def test_can_load_from_tsv(self):
        performance = PerformanceStats.from_tsv(MockCvOutput.path_performance)
        assert isinstance(performance, PerformanceStats)

