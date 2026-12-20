# Strain deconvolution from pooled sequencing

Small Python utilities for identifying diagnostic variants from a VCF with
clade-labelled samples, then estimating clade proportions in a pooled sample
from allele frequencies at those markers.

## Workflow

1. Prepare a VCF containing individual samples from the reference clades. Sample
   names must end in an underscore and the clade label, for example
   `isolate_01_A` and `isolate_02_B`. The marker extraction script uses the final
   underscore-delimited field as the clade name.
2. Extract diagnostic markers:

   ```bash
   python extract_clade_markers.py \
     --vcf reference_clades.vcf.gz \
     --out diagnostic_markers.tsv \
     --min-freq-diff 0.7 \
     --min-samples-per-clade 1
   ```

3. Deconvolve a pooled sample using the marker panel:

   ```bash
   python deconvolve_pooled_samples.py \
     --panel diagnostic_markers.tsv \
     --pool-vcf pooled_sample.vcf.gz \
     --out pool_composition.tsv \
     --method nnls \
     --bootstrap 100 \
     --min-markers 10
   ```

4. Summarize one or more deconvolution result blocks:

   ```bash
   python filter_deconvo_summary.py \
     --input all_pool_results.txt \
     --output deconvolution_summary.md \
     --format markdown \
     --simple
   ```

   The summary tool can also write `csv` or `excel` output. With `--simple`, it
   writes a second tab-delimited file containing proportions only. Add `--filter`
   to apply the quality thresholds: samples over the RMSE limit are omitted,
   clades below either confidence interval threshold are set to zero, and the
   remaining proportions are renormalized. Filtering reports are saved as CSV
   files beside the requested summary output.

The deconvolution step matches markers using `CHROM:POS:REF:ALT`. It estimates
pooled alternate allele frequencies from the first sample's `AD` field when
available, and otherwise falls back to that sample's genotype. The current
implementation therefore expects one pooled sample in the pool VCF, or at least
uses only its first sample.

## Requirements

Python 3 with these packages:

- NumPy
- SciPy
- pandas
- cyvcf2
- `tabulate` for Markdown output from pandas
- `openpyxl` for Excel output

Install the packages in an isolated environment using your preferred environment
manager. `tabulate` and `openpyxl` are only needed for the related output formats.
No dependency lock file is currently provided.

## Inputs and outputs

Inputs are VCF files and a tab-separated diagnostic marker panel. The panel
produced by `extract_clade_markers.py` has `CHROM`, `POS`, `REF`, `ALT`, and
`DIAGNOSTIC_CLADE` columns, followed by one `<clade>_FREQ` and `<clade>_N`
column per clade. The deconvolution script writes estimated proportions,
bootstrap confidence intervals, fit metrics, and observed versus predicted
marker frequencies to the requested output file.

The scripts do not include input datasets. Keep sequencing data and generated
results outside the repository unless they are small, public, and suitable for
version control.

`filter_deconvo_summary.py` expects a text file containing one or more result
blocks. Each block starts with a sample name ending in `_estimated_prop` and
contains the metadata lines and `Clade\tProportion\tCI_Lower\tCI_Upper` table
written by the deconvolution step. The summary utility can print results to
standard output when `--output` is omitted.

## Notes and limitations

- Diagnostic clade labels come from the final token of each reference VCF sample
  name. Use a consistent sample naming convention.
- Marker matching requires identical chromosome names, positions, reference
  alleles, and alternate alleles in the panel and pooled VCF.
- Missing clade marker frequencies are currently treated as zero during
  deconvolution. Review the panel and marker counts before interpreting results.
- The default `nnls` estimate is normalized to sum to one. `constrained` is also
  available and applies a sum-to-one constraint directly.
- Bootstrap confidence intervals resample markers and use NNLS, regardless of
  the selected main deconvolution method.
- The scripts report estimates and fit metrics; assess marker quality and model
  assumptions for the biological question before drawing conclusions.
