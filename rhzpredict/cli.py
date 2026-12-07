"""Command-line interface for RhzPredict."""

from __future__ import annotations

import argparse
import csv
import os
import sys
from pathlib import Path

from . import __version__
from .errors import RhzPredictError
from .predictor import RhzModel
from .vcf import parse_vcf


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="rhzpredict",
        description=(
            "Predict rhizome presence from a VCF aligned to the Oryza longistaminata "
            "T2T reference genome."
        ),
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="Input VCF or VCF.gz")
    parser.add_argument("-o", "--output", required=True, type=Path, help="Output TSV path")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser


def write_results(output_path: Path, sample_ids: list[str], result) -> None:
    output_path = output_path.expanduser().resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = output_path.with_name(output_path.name + ".tmp")

    try:
        with temporary_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow([
                "sample_id",
                "prob_rhizome_present",
                "predicted_label",
                "predicted_class",
                "threshold",
                "target_loci_detected",
                "matched_sites",
                "missing_sites",
                "missing_rate",
                "qc_status",
            ])
            for index, sample_id in enumerate(sample_ids):
                predicted_class = int(result.classes[index])
                writer.writerow([
                    sample_id,
                    f"{result.probabilities[index]:.10f}",
                    "rhizome-present" if predicted_class == 1 else "rhizome-absent",
                    predicted_class,
                    f"{result.threshold:.2f}",
                    result.detected_sites,
                    int(result.called_sites[index]),
                    int(result.missing_sites[index]),
                    f"{result.missing_rate[index]:.6f}",
                    result.qc_status[index],
                ])
        os.replace(temporary_path, output_path)
    except OSError as exc:
        try:
            temporary_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise RhzPredictError(f"Unable to write output TSV: {output_path}\n{exc}") from exc


def run(input_path: Path, output_path: Path) -> int:
    input_path = input_path.expanduser().resolve()
    output_path = output_path.expanduser().resolve()
    if input_path == output_path:
        raise RhzPredictError("Output path must differ from the input VCF path.")

    model = RhzModel()
    data = parse_vcf(input_path, model.contract)
    result = model.predict(data)
    write_results(output_path, data.sample_ids, result)

    print(
        f"RhzPredict: {len(data.sample_ids)} sample(s), "
        f"{result.detected_sites}/{model.n_features} target loci detected."
    )
    warning_count = int((result.qc_status != "QC_PASS").sum())
    if warning_count:
        print(
            f"RhzPredict: {warning_count} sample(s) received QC_WARN/QC_FAIL; "
            "inspect missing_rate and qc_status.",
            file=sys.stderr,
        )
    print(f"Results written to {output_path}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return run(args.input, args.output)
    except RhzPredictError as exc:
        print(f"RhzPredict: error: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("RhzPredict: interrupted.", file=sys.stderr)
        return 130
