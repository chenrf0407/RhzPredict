# Tests

## Bundled example VCF

The repository includes `data/test.vcf.gz`, a small example dataset aligned to the *Oryza longistaminata* T2T reference genome. It contains 10 samples (`sample1`–`sample10`) and records for all 4,446 model target loci.

Run the tests from the project root:

```bash
python -m unittest discover -s tests -v
```

The tests verify:

- gzip/VCF parsing and sample names;
- detection of all model target loci;
- genotype matrix dimensions;
- model prediction and TSV output fields;
- consistency between predicted class, probability, and threshold;
- consistency between matched and missing site counts.

The generated `tests/data/test_predictions.tsv` is temporary and removed after the test. To run the command manually and retain the output:

```bash
rhzpredict -i tests/data/test.vcf.gz -o predictions.tsv
```

On Windows PowerShell:

```powershell
rhzpredict -i "tests\data\test.vcf.gz" -o "predictions.tsv"
```

## Using another VCF

To test your own VCF, specify its path directly on the command line:

```bash
rhzpredict -i /path/to/input.vcf.gz -o predictions.tsv
```

The input must use the T2T coordinate system, contain biallelic SNP records at target positions, and use the ALT allele-count convention described in the main README.
