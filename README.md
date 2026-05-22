# Family Composite DNA Generator

Create a single composite genotype file from multiple sibling raw DNA files using allele frequency pooling.

## What It Does

When multiple siblings have been tested by consumer DNA services, this script combines their raw genotype data into a single **composite genotype** that represents the family's collective genetic information. This is useful for genealogical matching and analysis when you want to maximize SNP coverage across siblings who may have been tested on different chip versions or platforms.

At each SNP position, the script pools all valid alleles across N siblings (up to 2×N alleles), selects the two most frequent, and assembles an alphabetically sorted diploid genotype. Ties are broken alphabetically for reproducibility.

## Supported Input Formats

The script auto-detects the following raw data formats:

- **23andMe** — raw data download (tab or comma delimited)
- **AncestryDNA** — raw data download
- **FTDNA (Family Tree DNA)** — raw data CSV
- **PLINK** — `.ped`/`.map` text format pairs (supports multiple individuals per file)

Formats can be freely mixed in the same run. The output is always written in **23andMe format** (tab-delimited: rsid, chromosome, position, genotype).

## Requirements

- **R 4.0+** (no external packages required — base R only)

## Usage

```bash
Rscript family_composite_dna.R file1.txt file2.txt [file3.txt ...] [options]
```

### Options

| Flag | Description | Default |
|------|-------------|---------|
| `-o`, `--output` | Output filename | `family_composite_YYYYMMDD_HHMMSS.txt` |
| `-m`, `--mincalls` | Minimum siblings with a valid call to include a SNP | `2` |
| `-p`, `--ped` | Flag the next two arguments as a PLINK `.ped`/`.map` pair | — |
| `-h`, `--help` | Show help message | — |

### Examples

```bash
# Basic: combine three sibling files
Rscript family_composite_dna.R sibling1.txt sibling2.txt sibling3.txt

# Custom output name and minimum call threshold
Rscript family_composite_dna.R sib1.txt sib2.txt sib3.txt -o Logan_family.txt -m 2

# Mix formats: two 23andMe files and a PLINK pair
Rscript family_composite_dna.R sib1.txt sib2.txt -p sib3.ped sib3.map

# Multiple PLINK pairs
Rscript family_composite_dna.R -p pair1.ped pair1.map -p pair2.ped pair2.map sib3.txt
```

## Running in RStudio or VS Code (Without a Terminal)

When running interactively in RStudio or VS Code (rather than via `Rscript` on the command line), there is no shell to pass arguments through. To test the script, open `family_composite_dna.R` and locate the `parse_args()` function. Directly below the `args <- commandArgs(...)` line, uncomment or add a line that hard-codes your arguments as a character vector:

```r
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  # Uncomment and edit the next line for interactive/IDE testing:
  # args <- c("sibling1.txt", "sibling2.txt", "sibling3.txt", "-o", "my_output.txt")
```

Each argument must be its own element in the `c(...)` vector — do **not** pass them as a single string. Filenames with spaces need no special escaping; just quote normally:

```r
  args <- c("sibling1.txt", "sibling2.txt", "sibling3.txt", "-o", "my_output.txt")
```

Remember to re-comment the override before committing or running from the command line.

## Output

The composite file is written in 23andMe raw data format with a descriptive header:

```
# Family Composite DNA File
# Generated: 2026-05-22 10:38:45
# Method: Allele frequency pooling across 3 siblings
# Min sibling calls required: 2
# Total SNPs: 705922
#
# rsid	chromosome	position	genotype
rs548049170	1	13868	GG
rs9283150	1	565508	AG
...

[10:51:44] [INFO] ====================================================================== 
[10:51:44] [INFO] COMPOSITE SUMMARY 
[10:51:44] [INFO] ====================================================================== 
[10:51:44] [INFO]   Total unique SNPs found:         715981 
[10:51:44] [INFO]   SNPs in composite output:        707037 
[10:51:44] [INFO]   Skipped (no valid calls):        8634 
[10:51:44] [INFO]   Skipped (below min call thresh): 310 
[10:51:44] [INFO]   Tie-broken SNPs:                 96562 
[10:51:44] [INFO]   First 20 tie-broken rsIDs: 
[10:51:44] [INFO]      rs1110052 
...
[10:51:45] [INFO]      rs925905 
[10:51:45] [INFO]     ... and 96542 more (see log) 
[10:51:45] [INFO]  
[10:51:45] [INFO]   Per-chromosome SNP counts: 
[10:51:45] [INFO]     Chr 1   : 57907 
[10:51:45] [INFO]     Chr 2   : 56405 
...
[10:51:45] [INFO]     Chr 22  : 10142 
[10:51:45] [INFO]     Chr X   : 17420 
[10:51:45] [INFO]  
[10:51:45] [INFO] WRITING OUTPUT 
[10:51:45] [INFO] ---------------------------------------------------------------------- 
[10:51:45] [INFO] Writing output to: Sample_siblings_composite.txt 
[10:51:49] [INFO] Output written successfully: 707037 SNPs 
[10:51:49] [INFO] File size: 18265271 bytes 
```

Genotype alleles are always sorted alphabetically (e.g., `AG` not `GA`) following the 23andMe convention.

## Logging

Each run produces a timestamped log file (`family_composite_log_YYYYMMDD_HHMMSS.txt`) alongside the output. The log includes:

- Per-file format detection and SNP counts
- Composite summary statistics (total SNPs, skipped SNPs, tie-break counts)
- Per-chromosome SNP counts
- The first 20 tie-broken rsIDs for auditability

## Key Features

- **Zero dependencies** — runs on base R with no package installation required
- **Auto-detection** — identifies 23andMe, AncestryDNA, FTDNA, and PLINK formats from file content
- **Mixed-format support** — combine files from different testing services in one run
- **Reproducible tie-breaking** — alphabetical tie resolution ensures identical output from the same inputs
- **Configurable filtering** — the `--mincalls` threshold controls how many siblings must have a valid call for a SNP to be included
- **Detailed logging** — every run produces a full audit log with per-chromosome breakdowns and tie-break reporting
- **No-call handling** — recognizes `0`, `-`, `--`, `00`, `.`, `?`, `N`, and `NA` as missing data across all formats
- **PLINK multi-individual support** — `.ped` files containing multiple individuals are split and treated as separate siblings

## How It Works

1. **Parse & detect** — each input file is read and its format is auto-detected from header content and column structure.
2. **Build SNP registry** — a master list of all unique rsIDs and their chromosome/position is assembled across all siblings.
3. **Pool alleles** — for each SNP, valid alleles (A, C, G, T) from all siblings are collected into a single pool.
4. **Compute composite** — the two most frequent alleles are selected. If only one allele is observed, a homozygous call is made. Ties are resolved alphabetically.
5. **Filter** — SNPs with no valid calls or fewer than `--mincalls` contributing siblings are excluded.
6. **Write output** — the composite genotypes are sorted by chromosome and position and written in 23andMe format.

## License

This project is provided as-is for personal genealogical use.
