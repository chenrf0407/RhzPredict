"""Prediction and per-sample target-locus completeness assessment."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import xgboost as xgb

from .errors import RhzPredictError
from .model import load_booster, load_contract, load_metadata
from .vcf import MISSING_GENOTYPE, VcfData


@dataclass
class PredictionResult:
    probabilities: np.ndarray
    classes: np.ndarray
    called_sites: np.ndarray
    missing_sites: np.ndarray
    missing_rate: np.ndarray
    qc_status: np.ndarray
    detected_sites: int
    threshold: float


class RhzModel:
    def __init__(self) -> None:
        metadata = load_metadata()
        if metadata["positive_class"] != 1:
            raise RhzPredictError("Unexpected class mapping in model metadata.")
        if int(metadata["missing_genotype_value"]) != MISSING_GENOTYPE:
            raise RhzPredictError("The missing-genotype encoding does not match the parser.")

        self.threshold = float(metadata["classification_threshold"])
        self.booster = load_booster()
        self.contract = load_contract(self.booster)
        self.feature_names = list(self.contract.feature_names)
        self.feature_keys = list(self.contract.feature_keys)
        self.n_features = self.contract.n_features

    def predict(self, data: VcfData) -> PredictionResult:
        if data.genotypes.shape != (len(data.sample_ids), self.n_features):
            raise RhzPredictError("Internal genotype matrix has an unexpected shape.")

        called_sites = np.sum(data.genotypes != MISSING_GENOTYPE, axis=1)
        missing_sites = self.n_features - called_sites
        missing_rate = missing_sites / self.n_features

        # These operational QC bands describe target-locus completeness only;
        # they are not externally validated phenotype-confidence categories.
        qc_status = np.full(len(data.sample_ids), "QC_PASS", dtype=object)
        qc_status[(missing_rate > 0.10) & (missing_rate <= 0.50)] = "QC_WARN"
        qc_status[missing_rate > 0.50] = "QC_FAIL"
        qc_status[called_sites == 0] = "QC_FAIL"

        matrix = xgb.DMatrix(
            data.genotypes.astype(np.float32),
            feature_names=self.feature_names,
        )
        try:
            probabilities = self.booster.predict(matrix)
        except xgb.core.XGBoostError as exc:
            raise RhzPredictError(f"XGBoost prediction failed: {exc}") from exc
        probabilities = np.asarray(probabilities, dtype=float).reshape(-1)
        if probabilities.shape != (len(data.sample_ids),):
            raise RhzPredictError("Unexpected model output shape.")
        classes = (probabilities >= self.threshold).astype(np.int8)

        return PredictionResult(
            probabilities=probabilities,
            classes=classes,
            called_sites=called_sites,
            missing_sites=missing_sites,
            missing_rate=missing_rate,
            qc_status=qc_status,
            detected_sites=data.detected_sites,
            threshold=self.threshold,
        )
