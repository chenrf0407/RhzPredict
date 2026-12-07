"""End-to-end test using the bundled example VCF."""

from __future__ import annotations

import csv
import gzip
import unittest
from pathlib import Path

from rhzpredict.cli import run
from rhzpredict.predictor import RhzModel
from rhzpredict.vcf import parse_vcf

PROJECT_ROOT = Path(__file__).resolve().parents[1]
EXAMPLE_VCF = PROJECT_ROOT / "tests" / "data" / "test.vcf.gz"
EXPECTED_SAMPLE_IDS = [f"sample{index}" for index in range(1, 11)]


class ExampleVcfTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not EXAMPLE_VCF.is_file():
            raise unittest.SkipTest(f"Example VCF is unavailable: {EXAMPLE_VCF}")
        cls.model = RhzModel()

    def test_parse_all_model_loci(self):
        data = parse_vcf(EXAMPLE_VCF, self.model.contract)
        self.assertEqual(data.sample_ids, EXPECTED_SAMPLE_IDS)
        self.assertEqual(data.genotypes.shape, (10, self.model.n_features))
        self.assertEqual(data.detected_sites, self.model.n_features)

    def test_prediction_and_tsv_output(self):
        output_path = PROJECT_ROOT / "tests" / "data" / "test_predictions.tsv"
        try:
            self.assertEqual(run(EXAMPLE_VCF, output_path), 0)
            with output_path.open("r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))

            self.assertEqual([row["sample_id"] for row in rows], EXPECTED_SAMPLE_IDS)
            for row in rows:
                probability = float(row["prob_rhizome_present"])
                self.assertGreaterEqual(probability, 0.0)
                self.assertLessEqual(probability, 1.0)
                self.assertEqual(row["threshold"], "0.50")
                self.assertEqual(int(row["predicted_class"]), int(probability >= 0.5))
                self.assertEqual(row["target_loci_detected"], str(self.model.n_features))
                self.assertEqual(
                    int(row["matched_sites"]) + int(row["missing_sites"]),
                    self.model.n_features,
                )
                self.assertIn(row["qc_status"], {"QC_PASS", "QC_WARN", "QC_FAIL"})
        finally:
            output_path.unlink(missing_ok=True)

    def test_example_is_gzip_compressed(self):
        with EXAMPLE_VCF.open("rb") as handle:
            self.assertEqual(handle.read(2), b"\x1f\x8b")
        with gzip.open(EXAMPLE_VCF, "rt", encoding="utf-8-sig") as handle:
            header = next(line for line in handle if line.startswith("#CHROM"))
        self.assertEqual(header.rstrip("\r\n").split("\t")[9:], EXPECTED_SAMPLE_IDS)


if __name__ == "__main__":
    unittest.main()
