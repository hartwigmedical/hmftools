import pandas as pd

from tests.mock_data import MockCvOutput
from cuppa.visualization.visualization import CuppaVisDataBuilder, CuppaVisData


class TestCuppaVisData:

    EXPECTED_COLUMNS = pd.Series((
        "sample_id", "data_type",
        "clf_group", "clf_name",
        "feat_name", "feat_value",
        "cancer_type", "data_value",
        "rank", "rank_group"
    ))

    def test_can_build_from_mock_predictions(self):

        builder = CuppaVisDataBuilder(
            predictions=MockCvOutput.predictions,
            cv_performance=MockCvOutput.performance,
            sample_id=1,
            require_all_feat_types=False ## Mock data is missing 'trait' and 'virus' features
        )
        vis_data = builder.build()

        assert self.EXPECTED_COLUMNS.isin(vis_data.columns).all()
        assert isinstance(vis_data, CuppaVisData)

