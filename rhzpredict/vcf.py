"""Streaming VCF parser for the target loci embedded in the model."""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .errors import RhzPredictError

if TYPE_CHECKING:
    from .model import ModelContract

MISSING_GENOTYPE = -1


def normalize_chromosome(value: str) -> str:
    """Normalize 1/01/chr1/Chr01 to the training chromosome key '1'."""
    chrom = value.strip()
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    if len(chrom) > 1 and chrom.startswith("0") and chrom.isdigit():
        chrom = str(int(chrom))
    return chrom


def open_text(path: Path):
    """Open plain VCF or gzip/bgzip-compressed VCF without external tools."""
    if str(path) == "-":
        raise RhzPredictError("Reading VCF from standard input is not supported; provide a file path.")
    if not path.is_file():
        raise RhzPredictError(f"Input VCF does not exist: {path}")

    with path.open("rb") as handle:
        magic = handle.read(2)
    try:
        if magic == b"\x1f\x8b":
            return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
        return path.open("r", encoding="utf-8-sig", newline="")
    except OSError as exc:
        raise RhzPredictError(f"Unable to open input VCF: {path}\n{exc}") from exc


@dataclass
class VcfData:
    sample_ids: list[str]
    genotypes: np.ndarray
    detected_sites: int
    target_positions: dict[tuple[str, int], int]


def _genotype_dosage(gt: str, sample_id: str, line_number: int) -> int:
    """Return ALT allele count for a diploid biallelic GT; -1 if incomplete."""
    if not gt or gt == ".":
        return MISSING_GENOTYPE

    separator = "|" if "|" in gt else "/"
    alleles = gt.split(separator)
    if len(alleles) not in (1, 2):
        raise RhzPredictError(
            f"Line {line_number}, sample {sample_id}: only haploid or diploid GT is supported, found '{gt}'."
        )
    if any(allele == "." for allele in alleles):
        return MISSING_GENOTYPE

    try:
        indices = [int(allele) for allele in alleles]
    except ValueError as exc:
        raise RhzPredictError(
            f"Line {line_number}, sample {sample_id}: invalid GT '{gt}'."
        ) from exc

    if any(index not in (0, 1) for index in indices):
        raise RhzPredictError(
            f"Line {line_number}, sample {sample_id}: GT '{gt}' contains a non-biallelic allele index. "
            "Multiallelic target records must be split before prediction."
        )
    return sum(indices)


def parse_vcf(path: Path, contract: ModelContract) -> VcfData:
    target_positions = contract.target_positions
    n_features = contract.n_features

    sample_ids: list[str] | None = None
    genotypes: np.ndarray | None = None
    seen: set[int] = set()
    detected_sites = 0

    with open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 10 or fields[:9] != [
                    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"
                ]:
                    raise RhzPredictError("Invalid VCF #CHROM header or missing FORMAT/sample columns.")
                if sample_ids is not None:
                    raise RhzPredictError("The VCF contains more than one #CHROM header.")
                sample_ids = fields[9:]
                if len(set(sample_ids)) != len(sample_ids):
                    raise RhzPredictError("VCF sample names must be unique.")
                genotypes = np.full(
                    (len(sample_ids), n_features), MISSING_GENOTYPE, dtype=np.int8
                )
                continue
            if line.startswith("#"):
                continue
            if sample_ids is None or genotypes is None:
                raise RhzPredictError("VCF variant record encountered before the #CHROM header.")

            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 10:
                raise RhzPredictError(f"Line {line_number}: incomplete VCF record.")
            chrom = normalize_chromosome(fields[0])
            try:
                position = int(fields[1])
            except ValueError as exc:
                raise RhzPredictError(f"Line {line_number}: invalid POS '{fields[1]}'.") from exc

            feature_index = target_positions.get((chrom, position))
            if feature_index is None:
                continue

            ref, alt = fields[3].upper(), fields[4].upper()
            if "," in alt:
                raise RhzPredictError(
                    f"Line {line_number} ({chrom}:{position}): multiallelic target record is not supported. "
                    "Split multiallelic records into biallelic records before running RhzPredict."
                )
            if alt in {"", ".", "*", "<NON_REF>"} or alt.startswith("<") or "[" in alt or "]" in alt:
                raise RhzPredictError(
                    f"Line {line_number} ({chrom}:{position}): ALT is not a concrete biallelic SNP allele."
                )
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                raise RhzPredictError(
                    f"Line {line_number} ({chrom}:{position}): target locus is not a simple biallelic SNP."
                )
            if feature_index in seen:
                raise RhzPredictError(
                    f"Line {line_number} ({chrom}:{position}): duplicate target records are not allowed. "
                    "Resolve duplicate or overlapping VCF records before prediction."
                )
            seen.add(feature_index)
            detected_sites += 1

            format_field = fields[8].split(":")
            try:
                gt_position = format_field.index("GT")
            except ValueError as exc:
                raise RhzPredictError(
                    f"Line {line_number} ({chrom}:{position}): FORMAT does not contain GT."
                ) from exc

            for sample_index, sample_id in enumerate(sample_ids):
                sample_fields = fields[9 + sample_index].split(":")
                if gt_position >= len(sample_fields):
                    gt = "."
                else:
                    gt = sample_fields[gt_position]
                genotypes[sample_index, feature_index] = _genotype_dosage(
                    gt, sample_id, line_number
                )

    if sample_ids is None or genotypes is None:
        raise RhzPredictError("The VCF does not contain a #CHROM header and sample columns.")
    if detected_sites == 0:
        raise RhzPredictError(
            f"None of the {n_features} target loci were found. Confirm that the VCF uses the "
            "Oryza longistaminata T2T reference coordinates."
        )

    return VcfData(
        sample_ids=sample_ids,
        genotypes=genotypes,
        detected_sites=detected_sites,
        target_positions=target_positions,
    )
