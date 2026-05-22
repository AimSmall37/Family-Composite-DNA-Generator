#!/usr/bin/env Rscript
# =============================================================================
# Family Composite DNA Generator - v1
# =============================================================================
#
# Author: AimSmall
#
# Creates a single composite genotype file from multiple sibling raw DNA files
# using allele frequency pooling across all input files.
#
# Method:  At each SNP, pool all valid alleles across N siblings (2*N alleles),
#          pick the two most frequent alleles, assemble an alphabetically-sorted
#          diploid genotype. Ties broken alphabetically for reproducibility.
#
# Supported input formats:
#   - 23andMe (raw data download)
#   - AncestryDNA (raw data download)
#   - FTDNA (Family Tree DNA raw data)
#   - PLINK .ped/.map exports (text format)
#
# Output:  23andMe-formatted file
#
# Usage:
#   Rscript family_composite_dna.R file1.txt file2.txt file3.txt [... fileN.txt]
#   Rscript family_composite_dna.R file1.txt file2.txt -o output_name.txt
#
# Options:
#   -o, --output    Output filename (default: family_composite_TIMESTAMP.txt)
#   -m, --mincalls  Minimum siblings with valid calls to include a SNP (default: 2)
#   -h, --help      Show this help message
#
# =============================================================================

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
MIN_SIBLING_CALLS <- 2       # Minimum siblings with valid genotype to include SNP
OUTPUT_FORMAT     <- "23andme" # Output format (currently only 23andMe supported)

# ---------------------------------------------------------------------------
# Logging setup
# ---------------------------------------------------------------------------
LOG_FILE <- NULL
LOG_CON  <- NULL

init_logging <- function(output_basename) {
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  log_filename <- paste0("family_composite_log_", timestamp, ".txt")
  LOG_FILE <<- log_filename
  LOG_CON  <<- file(log_filename, open = "wt")
  log_msg(paste("Log file initialized:", log_filename))
  log_msg(paste("Session started:", Sys.time()))
  log_msg(paste("R version:", R.version.string))
  log_msg(paste(rep("=", 70), collapse = ""))
}

close_logging <- function() {
  if (!is.null(LOG_CON)) {
    close(LOG_CON)
  }
}

log_msg <- function(msg, level = "INFO") {
  timestamp <- format(Sys.time(), "%H:%M:%S")
  formatted <- paste0("[", timestamp, "] [", level, "] ", msg)
  cat(formatted, "\n")
  if (!is.null(LOG_CON)) {
    writeLines(formatted, LOG_CON)
    flush(LOG_CON)
  }
}

log_warn <- function(msg) { log_msg(msg, level = "WARN") }
log_error <- function(msg) { log_msg(msg, level = "ERROR") }


# ---------------------------------------------------------------------------
# Command-line argument parsing
# ---------------------------------------------------------------------------
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  # Temporarily override command-line args for RStudio testing
  # args <- c("file1.txt", "file2.txt", "file3.txt", "-o", "file_siblings_composite.txt")

  if (length(args) == 0 || any(args %in% c("-h", "--help"))) {
    cat("
Family Composite DNA Generator
================================
Creates a composite genotype file from multiple sibling raw DNA files
using allele frequency pooling.

Usage:
  Rscript family_composite_dna.R file1.txt file2.txt [file3.txt ...] [options]

Options:
  -o, --output    Output filename (default: family_composite_TIMESTAMP.txt)
  -m, --mincalls  Minimum siblings with valid calls (default: 2)
  -p, --ped       Flag next two files as PLINK .ped and .map pair
  -h, --help      Show this help message

Input formats auto-detected: 23andMe, AncestryDNA, FTDNA, PLINK (.ped/.map)

For PLINK files, use:  -p file.ped file.map
Multiple PLINK pairs:  -p file1.ped file1.map -p file2.ped file2.map

Examples:
  Rscript family_composite_dna.R sibling1.txt sibling2.txt sibling3.txt
  Rscript family_composite_dna.R sib1.txt sib2.txt -o my_family.txt -m 2
  Rscript family_composite_dna.R sib1.txt -p sib2.ped sib2.map sib3.txt
")
    quit(status = 0)
  }

  result <- list(
    input_files = list(),
    output_file = NULL,
    min_calls   = MIN_SIBLING_CALLS
  )

  i <- 1
  while (i <= length(args)) {
    if (args[i] %in% c("-o", "--output")) {
      if (i + 1 > length(args)) stop("Missing value for --output")
      result$output_file <- args[i + 1]
      i <- i + 2
    } else if (args[i] %in% c("-m", "--mincalls")) {
      if (i + 1 > length(args)) stop("Missing value for --mincalls")
      result$min_calls <- as.integer(args[i + 1])
      i <- i + 2
    } else if (args[i] %in% c("-p", "--ped")) {
      if (i + 2 > length(args)) stop("PLINK requires two files: .ped and .map")
      result$input_files <- c(result$input_files, list(list(
        type = "plink",
        ped  = args[i + 1],
        map  = args[i + 2]
      )))
      i <- i + 3
    } else {
      result$input_files <- c(result$input_files, list(list(
        type = "auto",
        file = args[i]
      )))
      i <- i + 1
    }
  }

  if (length(result$input_files) < 2) {
    stop("At least 2 input files are required.")
  }

  if (is.null(result$output_file)) {
    timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
    result$output_file <- paste0("family_composite_", timestamp, ".txt")
  }

  MIN_SIBLING_CALLS <<- result$min_calls
  return(result)
}

# ---------------------------------------------------------------------------
# Format detection
# ---------------------------------------------------------------------------
detect_format <- function(filepath) {
  # Read first 50 lines for inspection
  lines <- readLines(filepath, n = 50, warn = FALSE)
  lines_lower <- tolower(lines)

  # 23andMe: starts with "# rsid" or comment lines mentioning 23andMe
  if (any(grepl("23andme", lines_lower))) {
    return("23andme")
  }
  # Check for 23andMe column pattern in comments
  if (any(grepl("^# rsid\\s", lines_lower))) {
    return("23andme")
  }

  # AncestryDNA: header line contains "rsid" and "allele1" and "allele2"
  if (any(grepl("rsid.*allele1.*allele2", lines_lower))) {
    return("ancestry")
  }
  # Also check for AncestryDNA in comments
  if (any(grepl("ancestrydna", lines_lower))) {
    return("ancestry")
  }

  # FTDNA: header with RSID, CHROMOSOME, POSITION, RESULT
  if (any(grepl("rsid.*chromosome.*position.*result", lines_lower)) ||
      any(grepl("^rsid,chr", lines_lower))) {
    return("ftdna")
  }
  # FTDNA often has "FTDNA" or "Family Tree" in header
  if (any(grepl("family tree dna", lines_lower)) ||
      any(grepl("ftdna", lines_lower))) {
    return("ftdna")
  }

  # PLINK .ped: 6+ whitespace-separated columns, first is FID
  # (detected externally via --ped flag, but try to catch it)
  first_data <- lines[!grepl("^#", lines) & nchar(lines) > 0][1]
  if (!is.na(first_data)) {
    fields <- strsplit(trimws(first_data), "\\s+")[[1]]
    # PED files have 6 + 2*N_snps columns, typically very wide
    if (length(fields) > 10) {
      return("plink_ped")
    }
  }

  # Fallback: try to detect tab-delimited rsid-style data
  if (any(grepl("^rs\\d+\\t", lines))) {
    return("23andme")  # Assume 23andMe-like if rs### tab-delimited
  }

  return("unknown")
}

# ---------------------------------------------------------------------------
# File parsers — each returns a data.frame with columns:
#   rsid, chromosome, position, allele1, allele2
# ---------------------------------------------------------------------------

# Normalize no-call values to NA
is_nocall <- function(x) {
  x %in% c("0", "-", "--", "00", ".", "?", "N", "NA", "") | is.na(x)
}

parse_23andme <- function(filepath) {
  log_msg(paste("  Parsing as 23andMe format:", basename(filepath)))

  lines <- readLines(filepath, warn = FALSE)
  data_lines <- lines[!grepl("^#", lines) & nchar(trimws(lines)) > 0]

  if (length(data_lines) == 0) {
    log_warn(paste("  No data lines found in", basename(filepath)))
    return(NULL)
  }

  # Detect separator (tab or comma)
  sep <- if (grepl("\t", data_lines[1])) "\t" else ","

  df <- read.table(textConnection(data_lines), sep = sep,
                   stringsAsFactors = FALSE, header = FALSE,
                   fill = TRUE, quote = "", comment.char = "")

  if (ncol(df) == 4) {
    colnames(df) <- c("rsid", "chromosome", "position", "genotype")
    # Split genotype into two alleles
    df$allele1 <- substr(df$genotype, 1, 1)
    df$allele2 <- ifelse(nchar(df$genotype) >= 2, substr(df$genotype, 2, 2), df$allele1)
    df$genotype <- NULL
  } else if (ncol(df) == 5) {
    colnames(df) <- c("rsid", "chromosome", "position", "allele1", "allele2")
  } else {
    log_warn(paste("  Unexpected column count:", ncol(df), "in", basename(filepath)))
    return(NULL)
  }

  # Clean up
  df$allele1[is_nocall(df$allele1)] <- NA
  df$allele2[is_nocall(df$allele2)] <- NA
  df$chromosome <- as.character(df$chromosome)
  df$position   <- as.integer(df$position)

  log_msg(paste("  Loaded", nrow(df), "SNPs from", basename(filepath)))
  return(df[, c("rsid", "chromosome", "position", "allele1", "allele2")])
}

parse_ancestry <- function(filepath) {
  log_msg(paste("  Parsing as AncestryDNA format:", basename(filepath)))

  lines <- readLines(filepath, warn = FALSE)
  # AncestryDNA has comment lines starting with #
  data_lines <- lines[!grepl("^#", lines) & nchar(trimws(lines)) > 0]

  if (length(data_lines) == 0) {
    log_warn(paste("  No data lines found in", basename(filepath)))
    return(NULL)
  }

  # First non-comment line is usually the header
  header_line <- tolower(data_lines[1])

  # Detect separator
  sep <- if (grepl("\t", data_lines[1])) "\t" else ","

  df <- read.table(textConnection(data_lines), sep = sep,
                   stringsAsFactors = FALSE, header = TRUE,
                   fill = TRUE, quote = "", comment.char = "")

  colnames(df) <- tolower(colnames(df))

  # Standardize column names
  name_map <- c(
    "rsid" = "rsid", "snp" = "rsid", "marker" = "rsid",
    "chromosome" = "chromosome", "chr" = "chromosome", "chrom" = "chromosome",
    "position" = "position", "pos" = "position", "physical_position" = "position",
    "allele1" = "allele1", "allele 1" = "allele1",
    "allele2" = "allele2", "allele 2" = "allele2",
    "result" = "genotype", "genotype" = "genotype"
  )

  for (old_name in names(name_map)) {
    idx <- which(colnames(df) == old_name)
    if (length(idx) > 0) colnames(df)[idx[1]] <- name_map[old_name]
  }

  if ("genotype" %in% colnames(df) && !("allele1" %in% colnames(df))) {
    df$allele1 <- substr(df$genotype, 1, 1)
    df$allele2 <- ifelse(nchar(df$genotype) >= 2, substr(df$genotype, 2, 2), df$allele1)
    df$genotype <- NULL
  }

  required <- c("rsid", "chromosome", "position", "allele1", "allele2")
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0) {
    log_warn(paste("  Missing columns in AncestryDNA file:", paste(missing, collapse = ", ")))
    return(NULL)
  }

  df <- df[, required]
  df$allele1[is_nocall(df$allele1)] <- NA
  df$allele2[is_nocall(df$allele2)] <- NA
  df$chromosome <- as.character(df$chromosome)
  df$position   <- as.integer(df$position)

  log_msg(paste("  Loaded", nrow(df), "SNPs from", basename(filepath)))
  return(df)
}

parse_ftdna <- function(filepath) {
  log_msg(paste("  Parsing as FTDNA format:", basename(filepath)))

  lines <- readLines(filepath, warn = FALSE)
  # FTDNA may have comment lines or metadata rows
  data_lines <- lines[!grepl("^#", lines) & nchar(trimws(lines)) > 0]

  if (length(data_lines) == 0) {
    log_warn(paste("  No data lines found in", basename(filepath)))
    return(NULL)
  }

  # Detect separator: FTDNA uses CSV typically
  sep <- if (grepl("\t", data_lines[1])) "\t" else ","

  # Try with header
  df <- tryCatch({
    read.table(textConnection(data_lines), sep = sep,
               stringsAsFactors = FALSE, header = TRUE,
               fill = TRUE, quote = "\"", comment.char = "")
  }, error = function(e) {
    # Try without quotes
    read.table(textConnection(data_lines), sep = sep,
               stringsAsFactors = FALSE, header = TRUE,
               fill = TRUE, quote = "", comment.char = "")
  })

  colnames(df) <- tolower(gsub("[^A-Za-z0-9]", "", colnames(df)))

  # FTDNA typically has: RSID, CHROMOSOME, POSITION, RESULT
  name_map <- c(
    "rsid" = "rsid", "snp" = "rsid", "marker" = "rsid",
    "chromosome" = "chromosome", "chr" = "chromosome",
    "position" = "position", "pos" = "position",
    "result" = "genotype", "genotype" = "genotype",
    "allele1" = "allele1", "allele2" = "allele2"
  )

  for (old_name in names(name_map)) {
    idx <- which(colnames(df) == old_name)
    if (length(idx) > 0) colnames(df)[idx[1]] <- name_map[old_name]
  }

  if ("genotype" %in% colnames(df) && !("allele1" %in% colnames(df))) {
    df$allele1 <- substr(df$genotype, 1, 1)
    df$allele2 <- ifelse(nchar(df$genotype) >= 2, substr(df$genotype, 2, 2), df$allele1)
    df$genotype <- NULL
  }

  required <- c("rsid", "chromosome", "position", "allele1", "allele2")
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0) {
    log_warn(paste("  Missing columns in FTDNA file:", paste(missing, collapse = ", ")))
    return(NULL)
  }

  df <- df[, required]
  df$allele1[is_nocall(df$allele1)] <- NA
  df$allele2[is_nocall(df$allele2)] <- NA
  df$chromosome <- as.character(df$chromosome)
  df$position   <- as.integer(df$position)

  log_msg(paste("  Loaded", nrow(df), "SNPs from", basename(filepath)))
  return(df)
}

parse_plink <- function(ped_file, map_file) {
  log_msg(paste("  Parsing PLINK pair:", basename(ped_file), "+", basename(map_file)))

  # Read .map file: chr, rsid, genetic_dist, position
  map_df <- read.table(map_file, stringsAsFactors = FALSE, header = FALSE,
                       fill = TRUE, comment.char = "")
  if (ncol(map_df) >= 4) {
    colnames(map_df)[1:4] <- c("chromosome", "rsid", "gen_dist", "position")
  } else {
    log_warn("  MAP file has unexpected format")
    return(NULL)
  }

  # Read .ped file: FID, IID, PID, MID, SEX, PHENO, then allele pairs
  ped_lines <- readLines(ped_file, warn = FALSE)
  results_list <- list()

  for (line_num in seq_along(ped_lines)) {
    fields <- strsplit(trimws(ped_lines[line_num]), "\\s+")[[1]]
    if (length(fields) < 7) next  # Skip malformed lines

    iid <- fields[2]
    # Genotype columns start at position 7 (1-indexed)
    geno_fields <- fields[7:length(fields)]
    n_markers <- nrow(map_df)

    if (length(geno_fields) < 2 * n_markers) {
      log_warn(paste("  PED line", line_num, "has fewer alleles than expected"))
      next
    }

    allele1 <- geno_fields[seq(1, 2 * n_markers, by = 2)]
    allele2 <- geno_fields[seq(2, 2 * n_markers, by = 2)]

    df <- data.frame(
      rsid       = map_df$rsid,
      chromosome = as.character(map_df$chromosome),
      position   = as.integer(map_df$position),
      allele1    = allele1,
      allele2    = allele2,
      stringsAsFactors = FALSE
    )

    df$allele1[is_nocall(df$allele1)] <- NA
    df$allele2[is_nocall(df$allele2)] <- NA

    log_msg(paste("    Individual", iid, ":", nrow(df), "SNPs"))
    results_list[[iid]] <- df
  }

  if (length(results_list) == 0) {
    log_warn("  No valid individuals found in PLINK files")
    return(NULL)
  }

  # Return list of data frames (one per individual in PED)
  return(results_list)
}

# ---------------------------------------------------------------------------
# Master file loader
# ---------------------------------------------------------------------------
load_input_file <- function(file_spec) {
  if (file_spec$type == "plink") {
    if (!file.exists(file_spec$ped)) stop(paste("PED file not found:", file_spec$ped))
    if (!file.exists(file_spec$map)) stop(paste("MAP file not found:", file_spec$map))
    return(parse_plink(file_spec$ped, file_spec$map))
  }

  filepath <- file_spec$file
  if (!file.exists(filepath)) stop(paste("File not found:", filepath))

  fmt <- detect_format(filepath)
  log_msg(paste("  Detected format:", fmt, "for", basename(filepath)))

  result <- switch(fmt,
    "23andme"   = parse_23andme(filepath),
    "ancestry"  = parse_ancestry(filepath),
    "ftdna"     = parse_ftdna(filepath),
    "plink_ped" = {
      # If someone passes a .ped without --ped flag, look for matching .map
      map_path <- sub("\\.ped$", ".map", filepath)
      if (!file.exists(map_path)) {
        log_error(paste("  PLINK .ped detected but no .map found at:", map_path))
        log_error("  Use -p flag to specify .ped and .map files explicitly")
        NULL
      } else {
        parse_plink(filepath, map_path)
      }
    },
    {
      # Unknown format - try 23andMe parser as fallback
      log_warn(paste("  Unknown format for", basename(filepath), "- trying generic parser"))
      parse_23andme(filepath)
    }
  )

  return(result)
}

# ---------------------------------------------------------------------------
# Allele frequency composite method
# ---------------------------------------------------------------------------
compute_composite <- function(sibling_data_list) {
  n_siblings <- length(sibling_data_list)
  log_msg(paste(rep("=", 70), collapse = ""))
  log_msg(paste("Computing composite from", n_siblings, "siblings"))
  log_msg(paste("Minimum calls threshold:", MIN_SIBLING_CALLS))
  log_msg(paste(rep("=", 70), collapse = ""))

  # --- Step 1: Build master SNP registry from all siblings ---
  log_msg("Step 1: Building master SNP registry...")

  # Collect all unique rsids and their chr/pos from the first sibling that has them
  all_snp_info <- data.frame(
    rsid       = character(0),
    chromosome = character(0),
    position   = integer(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_along(sibling_data_list)) {
    df <- sibling_data_list[[i]]
    new_rsids <- setdiff(df$rsid, all_snp_info$rsid)
    if (length(new_rsids) > 0) {
      new_rows <- df[df$rsid %in% new_rsids, c("rsid", "chromosome", "position")]
      new_rows <- new_rows[!duplicated(new_rows$rsid), ]
      all_snp_info <- rbind(all_snp_info, new_rows)
    }
  }

  total_snps <- nrow(all_snp_info)
  log_msg(paste("  Total unique SNPs across all siblings:", total_snps))

  # --- Step 2: Build allele count matrix ---
  log_msg("Step 2: Pooling alleles across siblings...")

  # For each rsid, collect alleles from each sibling
  # Use environment as hash for performance
  allele_env <- new.env(hash = TRUE, size = total_snps)
  call_count_env <- new.env(hash = TRUE, size = total_snps)

  for (i in seq_along(sibling_data_list)) {
    df <- sibling_data_list[[i]]
    log_msg(paste("  Processing sibling", i, "of", n_siblings, "..."))

    for (j in seq_len(nrow(df))) {
      rsid <- df$rsid[j]
      a1 <- df$allele1[j]
      a2 <- df$allele2[j]

      # Skip if both alleles are NA
      if (is.na(a1) && is.na(a2)) next

      # Get or create allele list for this SNP
      existing <- tryCatch(get(rsid, envir = allele_env), error = function(e) NULL)
      if (is.null(existing)) {
        existing <- character(0)
        assign(rsid, 0L, envir = call_count_env)
      }

      alleles_to_add <- character(0)
      if (!is.na(a1) && a1 %in% c("A", "C", "G", "T")) alleles_to_add <- c(alleles_to_add, a1)
      if (!is.na(a2) && a2 %in% c("A", "C", "G", "T")) alleles_to_add <- c(alleles_to_add, a2)

      if (length(alleles_to_add) > 0) {
        assign(rsid, c(existing, alleles_to_add), envir = allele_env)
        assign(rsid, get(rsid, envir = call_count_env) + 1L, envir = call_count_env)
      }
    }
  }

  # --- Step 3: Compute composite genotypes ---
  log_msg("Step 3: Computing composite genotypes...")

  composite_rsid <- character(total_snps)
  composite_geno <- character(total_snps)
  valid_count    <- 0L
  skipped_nocall <- 0L
  skipped_mincall <- 0L
  tiebreak_count <- 0L
  tiebreak_snps  <- character(0)

  for (k in seq_len(total_snps)) {
    rsid <- all_snp_info$rsid[k]

    # Check if SNP has data
    alleles <- tryCatch(get(rsid, envir = allele_env), error = function(e) NULL)
    n_calls <- tryCatch(get(rsid, envir = call_count_env), error = function(e) 0L)

    if (is.null(alleles) || length(alleles) == 0) {
      composite_geno[k] <- NA
      skipped_nocall <- skipped_nocall + 1L
      next
    }

    if (n_calls < MIN_SIBLING_CALLS) {
      composite_geno[k] <- NA
      skipped_mincall <- skipped_mincall + 1L
      next
    }

    # Count allele frequencies
    freq <- sort(table(alleles), decreasing = TRUE)
    allele_names <- names(freq)

    if (length(allele_names) == 1) {
      # Homozygous: only one allele seen
      composite_geno[k] <- paste0(allele_names[1], allele_names[1])
    } else {
      # Pick top 2 alleles
      top_freq <- freq[1]
      second_freq <- freq[2]

      # Check for ties
      tied_for_first <- allele_names[freq == top_freq]
      if (length(tied_for_first) >= 2) {
        # Tie for first place — pick first two alphabetically
        picked <- sort(tied_for_first)[1:2]
        tiebreak_count <- tiebreak_count + 1L
        if (tiebreak_count <= 100) {
          tiebreak_snps <- c(tiebreak_snps, rsid)
        }
      } else {
        # Clear first place; check for tie in second
        tied_for_second <- allele_names[freq == second_freq]
        if (length(tied_for_second) > 1) {
          # Tie for second — pick alphabetically first among tied
          second_allele <- sort(tied_for_second)[1]
          picked <- c(allele_names[1], second_allele)
          tiebreak_count <- tiebreak_count + 1L
          if (tiebreak_count <= 100) {
            tiebreak_snps <- c(tiebreak_snps, rsid)
          }
        } else {
          picked <- allele_names[1:2]
        }
      }

      # Sort alphabetically for consistent output (23andMe convention)
      picked <- sort(picked)
      composite_geno[k] <- paste0(picked[1], picked[2])
    }

    composite_rsid[k] <- rsid
    valid_count <- valid_count + 1L

    # Progress reporting
    if (k %% 100000 == 0) {
      log_msg(paste("  Processed", k, "of", total_snps, "SNPs..."))
    }
  }

  # --- Step 4: Assemble output data frame ---
  log_msg("Step 4: Assembling output...")

  # Filter to valid rows
  valid_mask <- !is.na(composite_geno)
  result <- data.frame(
    rsid       = all_snp_info$rsid[valid_mask],
    chromosome = all_snp_info$chromosome[valid_mask],
    position   = all_snp_info$position[valid_mask],
    genotype   = composite_geno[valid_mask],
    stringsAsFactors = FALSE
  )

  # Sort by chromosome (numeric order, X=23, Y=24, MT=25) then position
  chr_order <- function(chr) {
    chr <- toupper(gsub("chr", "", chr))
    chr_num <- suppressWarnings(as.integer(chr))
    chr_num[chr == "X"]  <- 23L
    chr_num[chr == "Y"]  <- 24L
    chr_num[chr == "MT"] <- 25L
    chr_num[chr == "M"]  <- 25L
    chr_num[is.na(chr_num)] <- 26L
    return(chr_num)
  }

  result <- result[order(chr_order(result$chromosome), result$position), ]
  rownames(result) <- NULL

  # --- Report statistics ---
  log_msg(paste(rep("=", 70), collapse = ""))
  log_msg("COMPOSITE SUMMARY")
  log_msg(paste(rep("=", 70), collapse = ""))
  log_msg(paste("  Total unique SNPs found:        ", total_snps))
  log_msg(paste("  SNPs in composite output:       ", valid_count))
  log_msg(paste("  Skipped (no valid calls):       ", skipped_nocall))
  log_msg(paste("  Skipped (below min call thresh):", skipped_mincall))
  log_msg(paste("  Tie-broken SNPs:                ", tiebreak_count))

  if (tiebreak_count > 0) {
    show_n <- min(tiebreak_count, 20)
    log_msg(paste("  First", show_n, "tie-broken rsIDs:"))
    for (tb in tiebreak_snps[1:show_n]) {
      log_msg(paste("    ", tb))
    }
    if (tiebreak_count > 20) {
      log_msg(paste("    ... and", tiebreak_count - 20, "more (see log)"))
    }
  }

  # Per-chromosome counts
  log_msg("")
  log_msg("  Per-chromosome SNP counts:")
  chr_table <- table(result$chromosome)
  chr_sorted <- chr_table[order(chr_order(names(chr_table)))]
  for (cn in names(chr_sorted)) {
    log_msg(sprintf("    Chr %-4s: %s", cn, chr_sorted[cn]))
  }

  return(result)
}

# ---------------------------------------------------------------------------
# Output writer — 23andMe format
# ---------------------------------------------------------------------------
write_23andme <- function(df, output_file, input_names, n_siblings) {
  log_msg(paste("Writing output to:", output_file))

  header_lines <- c(
    "# Family Composite DNA File",
    paste0("# Generated: ", Sys.time()),
    paste0("# Method: Allele frequency pooling across ", n_siblings, " siblings"),
    paste0("# Min sibling calls required: ", MIN_SIBLING_CALLS),
    paste0("# Total SNPs: ", nrow(df)),
    "#",
    "# Source files:",
    paste0("#   ", input_names),
    "#",
    "# This file is formatted as 23andMe raw data.",
    "# Each row: rsid <tab> chromosome <tab> position <tab> genotype",
    "# Genotype alleles are sorted alphabetically (e.g., AG not GA).",
    "# SNPs with tied allele frequencies were resolved alphabetically.",
    "#",
    "# rsid\tchromosome\tposition\tgenotype"
  )

  con <- file(output_file, open = "wt")
  writeLines(header_lines, con)

  write.table(df, con, sep = "\t", row.names = FALSE, col.names = FALSE,
              quote = FALSE)

  close(con)

  log_msg(paste("Output written successfully:", nrow(df), "SNPs"))
  log_msg(paste("File size:", file.info(output_file)$size, "bytes"))
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
main <- function() {
  args <- parse_args()

  init_logging(args$output_file)

  log_msg("Family Composite DNA Generator")
  log_msg(paste(rep("=", 70), collapse = ""))
  log_msg(paste("Number of input file specs:", length(args$input_files)))
  log_msg(paste("Output file:", args$output_file))
  log_msg(paste("Min sibling calls:", args$min_calls))

  # --- Load all input files ---
  log_msg("")
  log_msg("LOADING INPUT FILES")
  log_msg(paste(rep("-", 70), collapse = ""))

  sibling_data <- list()
  input_names  <- character(0)

  for (i in seq_along(args$input_files)) {
    spec <- args$input_files[[i]]
    log_msg(paste("Loading input", i, "of", length(args$input_files), "..."))

    result <- tryCatch(
      load_input_file(spec),
      error = function(e) {
        log_error(paste("  Failed to load:", e$message))
        NULL
      }
    )

    if (is.null(result)) {
      log_warn(paste("  Skipping input", i, "due to errors"))
      next
    }

    # PLINK can return multiple individuals
    if (is.data.frame(result)) {
      sibling_data <- c(sibling_data, list(result))
      input_names <- c(input_names, ifelse(spec$type == "plink",
                                           paste(basename(spec$ped), basename(spec$map), sep = " + "),
                                           basename(spec$file)))
    } else if (is.list(result)) {
      # Multiple individuals from PLINK
      for (nm in names(result)) {
        sibling_data <- c(sibling_data, list(result[[nm]]))
        input_names <- c(input_names, paste0(basename(spec$ped), " [", nm, "]"))
      }
    }
  }

  if (length(sibling_data) < 2) {
    log_error("Fewer than 2 valid input files. Cannot compute composite.")
    close_logging()
    quit(status = 1)
  }

  log_msg(paste("Successfully loaded", length(sibling_data), "sibling datasets"))

  # --- Compute composite ---
  log_msg("")
  composite <- compute_composite(sibling_data)

  if (nrow(composite) == 0) {
    log_error("No SNPs survived filtering. Check that files share common rsIDs.")
    close_logging()
    quit(status = 1)
  }

  # --- Write output ---
  log_msg("")
  log_msg("WRITING OUTPUT")
  log_msg(paste(rep("-", 70), collapse = ""))
  write_23andme(composite, args$output_file, input_names, length(sibling_data))

  log_msg("")
  log_msg(paste(rep("=", 70), collapse = ""))
  log_msg("DONE")
  log_msg(paste("Composite file: ", args$output_file))
  log_msg(paste("Log file:       ", LOG_FILE))
  log_msg(paste(rep("=", 70), collapse = ""))

  close_logging()
}

# Run
main()
