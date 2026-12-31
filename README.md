## DUST: Domains Under Selection in Tumors

DUST is a resource for studying somatic selection at the level of conserved protein domains. It aggregates somatic mutations across genes that share a domain and estimates selection coefficients separately for missense and protein-truncating mutations, accounting for sequence context and variation in neutral mutation rates.

- **DUST Analyzer** (`dust()`) analyzes somatic mutation data in Mutation Annotation Format (MAF).
- **DUST Explorer** (`run_explorer()`) launches a local Shiny app to query and visualize analysis results.

## Installation

Install DUST from GitHub:

```r
# install.packages("devtools")  # Run once if needed
devtools::install_github("liliulab/DUST")
library(DUST)
```

## Quick start

### Analyze the TCGA cholangiocarcinoma example

The repository includes `TCGA.CHOL.somatic.maf.gz` in the `example/` directory. Clone or download the repository and run the following code from the repository root.

```r
library(DUST)

dust(
  input.file.name = "example/TCGA.CHOL.somatic.maf.gz",
  output.folder = "example/",
  output.prefix = "TCGA.CHOL",
  N.sim = 1000,
  fp.cutoff.rate = 0.1,
  rare.mut.cutoff = 3,
  cnt.cutoff.rate = NULL,
  cnt.mis.cutoff = 6,
  cnt.non.cutoff = 6,
  cnt.both.cutoff = 6,
  steps = 1:8
)
```

To analyze your own data, replace `input_file` with the path to your MAF file and choose a new output directory and prefix.

### Browse the results in DUST Explorer

Pass `run_explorer()` the output.folder containing the dust() output For the example above

```r
run_explorer(result.dir = "example/")
```

## Documentation

See `?DUST::dust` for analysis parameters and `?DUST::run_explorer` for instructions on launching the app.

## Authors

Hai Chen and Li Liu

The manuscript describing the DUST resource is under review at *Molecular Biology and Evolution*.
