# RhzPredict

RhzPredict is an XGBoost-based tool for predicting rhizome occurrence from SNP genotypes aligned to the *Oryza longistaminata* T2T reference genome.

## Installation

Python 3.10 or later is required. Clone the GitHub repository and change to the project root:

```bash
git clone https://github.com/chenrf0407/RhzPredict.git
cd RhzPredict
```

Install RhzPredict with the following command. NumPy and XGBoost are installed automatically as dependencies:

```bash
python -m pip install .
```

After installation, verify the command-line entry point:

```bash
rhzpredict --help
```

Alternatively, install only the dependencies and run RhzPredict as a Python module from the project root:

```bash
python -m pip install -r requirements.txt
python -m rhzpredict --help
```

### Troubleshooting: SciPy source build fails on older Linux

When installing RhzPredict on an older Linux system, such as CentOS/RHEL 7 with an old glibc or compiler, pip may download a source archive such as `scipy-1.18.1.tar.gz` instead of a prebuilt wheel. The installation can then fail while building SciPy or NumPy with errors including:

```text
../meson.build:1:0: ERROR: Compiler cython cannot compile programs.
error: metadata-generation-failed
```

This indicates that no compatible prebuilt SciPy wheel was available for the current Python version and system libraries, and the fallback source build failed. It is not an error in the RhzPredict source code.

For Python 3.10–3.13 on x86_64 Linux, install a SciPy release that provides `manylinux2014_x86_64` wheels before installing RhzPredict:

```bash
python -m pip install --upgrade pip
python -m pip install "scipy==1.15.3" --only-binary=scipy
python -m pip install . --prefer-binary
```

If no compatible wheel is available for the current Python version, create a Python 3.11 environment with Conda and install RhzPredict there:

```bash
conda create -n rhzpredict python=3.11 -y
conda activate rhzpredict
python -m pip install "scipy==1.15.3" --only-binary=scipy
python -m pip install . --prefer-binary
```

Repeatedly installing Cython is not usually sufficient to resolve this failure, because the underlying issue is the absence of a compatible binary package or an outdated native build toolchain.

## Usage

Run a prediction with the `rhzpredict` command:

```bash
rhzpredict -i input.vcf.gz -o predictions.tsv
```

The Python module entry point is also available:

```bash
python -m rhzpredict -i input.vcf.gz -o predictions.tsv
```

Windows PowerShell example:

```powershell
python -m rhzpredict -i "D:\data\samples.vcf.gz" -o "D:\results\predictions.tsv"
```

Linux example:

```bash
rhzpredict -i samples.vcf.gz -o predictions.tsv
```

## Input requirements

- Uncompressed `.vcf` files and gzip/bgzip-compressed `.vcf.gz` files are supported.
- Both single-sample and multi-sample VCF files are supported. Sample names must be unique.
- Genomic coordinates must match the *Oryza longistaminata* T2T reference genome.
- Chromosome names may be written as `1`, `01`, `chr1`, or `Chr01`, corresponding to chromosomes `1`–`12`.
- Target records must be biallelic SNPs. The program reports an error for multiallelic records, duplicate target positions, non-SNP alleles, or genotypes that cannot be parsed.
- Genotypes are encoded according to the number of ALT alleles in the VCF: `0/0 = 0`, `0/1 = 1`, and `1/1 = 2`.
- Uncovered loci, missing GT values, and incomplete GT values are encoded as `-1`; no mean imputation or other genotype imputation is performed.

## Output

Predictions are written as a tab-separated values (TSV) file with one row per sample and the following fields:

| Field | Description |
|---|---|
| `sample_id` | Sample name from the VCF |
| `prob_rhizome_present` | Predicted probability of `rhizome-present` |
| `predicted_label` | Predicted label: `rhizome-present` or `rhizome-absent` |
| `predicted_class` | Predicted class: 1 for `rhizome-present` and 0 for `rhizome-absent` |
| `threshold` | Classification threshold, currently 0.5 |
| `target_loci_detected` | Total number of target loci detected in the VCF |
| `matched_sites` | Number of target loci with a valid GT in the sample |
| `missing_sites` | Number of missing or uncovered target loci in the sample |
| `missing_rate` | Number of missing sites divided by the total number of model features |
| `qc_status` | Target-locus completeness status: `QC_PASS`, `QC_WARN`, or `QC_FAIL` |

A sample is marked `QC_WARN` when its missing rate exceeds 10%, and `QC_FAIL` when its missing rate exceeds 50% or it has no valid GT. All other samples are marked `QC_PASS`.

## Testing

The repository includes `tests/data/test.vcf.gz`, an example dataset containing 10 samples and all 4,446 target loci. Run the tests from the project root:

```bash
python -m unittest discover -s tests -v
```

The tests cover VCF parsing, target-locus matching, model prediction, and TSV output. The example dataset can also be used directly for prediction:

```bash
rhzpredict -i tests/data/test.vcf.gz -o predictions.tsv
```

See [tests/README.md](tests/README.md) for more information about testing.

## Citation and changelog

See [CITATION.cff](CITATION.cff) for citation information and [CHANGELOG.md](CHANGELOG.md) for version history.
