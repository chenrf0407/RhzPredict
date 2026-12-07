"""Model loading and the feature contract embedded in the XGBoost model."""

from __future__ import annotations

import json
from dataclasses import dataclass
from importlib.resources import as_file, files

import xgboost as xgb

from .errors import RhzPredictError
from .vcf import normalize_chromosome


@dataclass(frozen=True)
class ModelContract:
    feature_names: tuple[str, ...]
    feature_keys: tuple[tuple[str, int], ...]

    @property
    def n_features(self) -> int:
        return len(self.feature_names)

    @property
    def target_positions(self) -> dict[tuple[str, int], int]:
        return {key: index for index, key in enumerate(self.feature_keys)}


def load_contract(booster: xgb.Booster) -> ModelContract:
    feature_names = booster.feature_names
    if not feature_names:
        raise RhzPredictError(
            "The XGBoost model does not contain feature names. "
            "Re-export the model with its original feature_names preserved."
        )
    if len(feature_names) != booster.num_features():
        raise RhzPredictError("The model feature-name count does not match num_features.")
    if len(set(feature_names)) != len(feature_names):
        raise RhzPredictError("The model contains duplicate feature names.")

    keys = []
    for feature in feature_names:
        try:
            chrom, position_text = feature.rsplit("_", 1)
            position = int(position_text)
        except ValueError as exc:
            raise RhzPredictError(
                f"Invalid model feature name '{feature}'; expected chromosome_position."
            ) from exc
        keys.append((normalize_chromosome(chrom), position))

    contract = ModelContract(tuple(feature_names), tuple(keys))
    if len(contract.target_positions) != contract.n_features:
        raise RhzPredictError("The model contains duplicate chromosome-position keys.")
    return contract


def load_metadata() -> dict:
    resource_root = files("rhzpredict") / "resources"
    return json.loads(
        (resource_root / "model_metadata.json").read_text(encoding="utf-8")
    )


def load_booster() -> xgb.Booster:
    metadata = load_metadata()
    resource_root = files("rhzpredict") / "resources"
    booster = xgb.Booster()
    model_resource = resource_root / metadata["model_file"]
    with as_file(model_resource) as model_path:
        booster.load_model(str(model_path))
    return booster
