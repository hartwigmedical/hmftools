from cuppa.sample_data.cuppa_features import CuppaFeaturesLoader
from cuppa.classifier.cuppa_classifier import CuppaClassifier
from cuppa.constants import DEFAULT_CUPPA_CLASSIFIER_PATH
from cuppa.visualization.visualization import CuppaVisDataBuilder

import importlib_resources as impresources
INPUT_PATH = impresources.files("cuppa") / "resources/mock_data/input_data/new_format/COLO829v003T.cuppa_data.tsv.gz"
VIS_DATA_PATH = impresources.files("doc") / "visualization/COLO829v003T.cuppa.vis_data.tsv"


loader = CuppaFeaturesLoader(str(INPUT_PATH), sample_id="COLO829v003T")
features = loader.load()

classifier = CuppaClassifier.from_file(DEFAULT_CUPPA_CLASSIFIER_PATH)
features = classifier.fill_missing_cols(features)

predictions = classifier.predict(features)

builder = CuppaVisDataBuilder(predictions, cv_performance=classifier.cv_performance)
vis_data = builder.build()
vis_data.to_tsv(str(VIS_DATA_PATH), verbose=True)
