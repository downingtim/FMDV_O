library(Biostrings)
library(tidyverse)

# Function to read alignment
read_alignment <- function(file) {
  aln <- readDNAStringSet(file)
  return(aln)
}

# Function to parse GFF
parse_gff <- function(file) {
  gff <- read.delim(file, header = FALSE, comment.char = "#",
                    col.names = c("seqid", "source", "type", "start", "end",
                                  "score", "strand", "phase", "attributes"))
  gff <- gff %>% filter(type == "CDS")

  # Parse attributes to get gene name
  gff$gene_id <- str_extract(gff$attributes, "gene=([^;]+)") %>%
    str_remove("gene=")
  
  # If gene= not found, try ID=
  if (all(is.na(gff$gene_id))) {
    gff$gene_id <- str_extract(gff$attributes, "ID=[^;]+") %>%
      str_remove("ID=")
  }

  return(gff)
}

# Function to classify sequences by lineage
classify_sequences <- function(aln) {
  headers <- names(aln)

  lineages <- data.frame(
    seq_name = headers,
    lineage = case_when(
      str_detect(headers, "SEA") ~ "SEA",
      str_detect(headers, "PanAsia") ~ "PanAsia",
      str_detect(headers, "Ind") ~ "Ind",
      TRUE ~ "Unknown"
    )
  )

  return(lineages)
}

# Function to get codon at position (reverse complement for minus strand)
get_codon <- function(seq, pos, strand = "-") {
  # For minus strand (3' to 5'), we need to:
  # 1. Get the nucleotide at position
  # 2. Reverse complement the codon

  if (strand == "-") {
    # For minus strand, position counts from 5' end
    # We need to determine codon position
    codon_start <- pos - ((pos - 1) %% 3)
    codon_seq <- substr(seq, codon_start, codon_start + 2)

    # Reverse complement
    codon_seq <- as.character(reverseComplement(DNAString(codon_seq)))
  } else {
    codon_start <- pos - ((pos - 1) %% 3)
    codon_seq <- substr(seq, codon_start, codon_start + 2)
  }

  return(codon_seq)
}

# Function to translate codon
translate_codon <- function(codon) {
  if (nchar(codon) != 3 || grepl("-", codon) || grepl("N", codon)) {
    return(NA)
  }

  tryCatch({
    aa <- as.character(translate(DNAString(codon)))
    return(aa)
  }, error = function(e) {
    return(NA)
  })
}

# Function to determine position in codon (1, 2, or 3)
get_codon_position <- function(pos) {
  ((pos - 1) %% 3) + 1
}

# Function to calculate amino acid position within gene
get_aa_position <- function(pos, gene_start, strand) {
  if (strand == "-") {
    # For minus strand, count from gene end
    # Position relative to gene start
    rel_pos <- pos - gene_start + 1
  } else {
    # For plus strand, count from gene start
    rel_pos <- pos - gene_start + 1
  }
  
  # Calculate which amino acid this is (1-indexed)
  aa_pos <- ceiling(rel_pos / 3)
  return(aa_pos)
}

# Function to find gene at position
find_gene <- function(pos, gff) {
  # For minus strand genes, check if position falls within gene boundaries
  gene_info <- gff %>%
    filter(pos >= start & pos <= end) %>%
    slice(1)

  if (nrow(gene_info) == 0) {
    return(list(gene_id = "intergenic", strand = NA, start = NA, end = NA))
  }

  return(list(gene_id = gene_info$gene_id, 
              strand = gene_info$strand,
              start = gene_info$start,
              end = gene_info$end))
}

# Main analysis function
analyze_variants <- function(aln_file, gff_file) {

  # Read data
  cat("Reading alignment...\n")
  aln <- read_alignment(aln_file)

  cat("Reading GFF annotation...\n")
  gff <- parse_gff(gff_file)
  
  cat(sprintf("Loaded %d genes from GFF:\n", nrow(gff)))
  print(gff %>% select(gene_id, start, end, strand))

  cat("\nClassifying sequences...\n")
  lineages <- classify_sequences(aln)

  # Get sequence counts
  n_sea <- sum(lineages$lineage == "SEA")
  n_panasia <- sum(lineages$lineage == "PanAsia")
  n_ind <- sum(lineages$lineage == "Ind")

  cat(sprintf("Found %d SEA, %d PanAsia, %d Ind sequences\n",
              n_sea, n_panasia, n_ind))

  # Convert alignment to matrix
  aln_mat <- as.matrix(aln)
  aln_length <- ncol(aln_mat)

  cat(sprintf("Alignment length: %d bp\n", aln_length))

  # Initialize results
  results <- list()

  cat("Scanning for differentiating mutations...\n")

  for (pos in 1:aln_length) {
    if (pos %% 1000 == 0) cat(sprintf("  Processing position %d/%d\n", pos, aln_length))

    # Get nucleotides at this position
    nucs <- aln_mat[, pos]

    # Split by lineage
    sea_nucs <- nucs[lineages$lineage == "SEA"]
    panasia_nucs <- nucs[lineages$lineage == "PanAsia"]
    ind_nucs <- nucs[lineages$lineage == "Ind"]
    panasia_ind_nucs <- c(panasia_nucs, ind_nucs)

    # Remove gaps for frequency calculation
    sea_nucs_nogap <- sea_nucs[sea_nucs != "-"]
    panasia_ind_nucs_nogap <- panasia_ind_nucs[panasia_ind_nucs != "-"]

    if (length(sea_nucs_nogap) == 0 || length(panasia_ind_nucs_nogap) == 0) next

    # Get major alleles
    sea_table <- table(sea_nucs_nogap)
    panasia_ind_table <- table(panasia_ind_nucs_nogap)

    sea_major <- names(sea_table)[which.max(sea_table)]
    sea_major_count <- max(sea_table)

    panasia_ind_major <- names(panasia_ind_table)[which.max(panasia_ind_table)]
    panasia_ind_major_count <- max(panasia_ind_table)

    # Check thresholds: ≥20/21 SEA and ≥40/42 PanAsia+Ind different
    if (sea_major_count >= 20 && panasia_ind_major_count >= 40 &&
        sea_major != panasia_ind_major) {

      # Find gene context
      gene_info <- find_gene(pos, gff)

      if (gene_info$gene_id == "intergenic") {
        variant_type <- "intergenic"
        codon_pos <- NA
        aa_pos <- NA

        # Get genomic context
        context_start <- max(1, pos - 10)
        context_end <- min(aln_length, pos + 10)
        context_seq <- paste(aln_mat[1, context_start:context_end], collapse = "")

        results[[length(results) + 1]] <- data.frame(
          position = pos,
          variant_type = variant_type,
          gene = gene_info$gene_id,
          codon_position = NA,
          aa_position = NA,
          genomic_context_sequence = context_seq,
          major_SEA_allele = sea_major,
          major_SEA_allele_freq = sea_major_count,
          major_PanAsia_Ind_allele = panasia_ind_major,
          major_PanAsia_Ind_allele_freq = panasia_ind_major_count,
          major_SEA_codon_sequence = NA,
          major_SEA_codon_frequency = NA,
          major_PanAsia_codon_sequence = NA,
          major_PanAsia_codon_frequency = NA,
          major_Ind_codon_sequence = NA,
          major_Ind_codon_frequency = NA,
          major_SEA_amino_acid = NA,
          major_SEA_amino_acid_frequency = NA,
          major_PanAsia_amino_acid = NA,
          major_PanAsia_amino_acid_frequency = NA,
          major_Ind_amino_acid = NA,
          major_Ind_amino_acid_frequency = NA,
          stringsAsFactors = FALSE
        )

      } else {
        # In gene - analyze codons and amino acids
        codon_pos <- get_codon_position(pos)
        aa_pos <- get_aa_position(pos, gene_info$start, gene_info$strand)

        # Get codons for each sequence
        sea_codons <- sapply(which(lineages$lineage == "SEA"), function(i) {
          seq <- paste(aln_mat[i, ], collapse = "")
          get_codon(seq, pos, gene_info$strand)
        })

        panasia_codons <- sapply(which(lineages$lineage == "PanAsia"), function(i) {
          seq <- paste(aln_mat[i, ], collapse = "")
          get_codon(seq, pos, gene_info$strand)
        })

        ind_codons <- sapply(which(lineages$lineage == "Ind"), function(i) {
          seq <- paste(aln_mat[i, ], collapse = "")
          get_codon(seq, pos, gene_info$strand)
        })

        # Remove codons with gaps
        sea_codons <- sea_codons[!grepl("-", sea_codons)]
        panasia_codons <- panasia_codons[!grepl("-", panasia_codons)]
        ind_codons <- ind_codons[!grepl("-", ind_codons)]

        # Get major codons
        sea_codon_table <- table(sea_codons)
        panasia_codon_table <- table(panasia_codons)
        ind_codon_table <- table(ind_codons)

        sea_major_codon <- names(sea_codon_table)[which.max(sea_codon_table)]
        panasia_major_codon <- names(panasia_codon_table)[which.max(panasia_codon_table)]
        ind_major_codon <- names(ind_codon_table)[which.max(ind_codon_table)]

        # Translate
        sea_major_aa <- translate_codon(sea_major_codon)
        panasia_major_aa <- translate_codon(panasia_major_codon)
        ind_major_aa <- translate_codon(ind_major_codon)

        # Get amino acid frequencies
        sea_aas <- sapply(sea_codons, translate_codon)
        panasia_aas <- sapply(panasia_codons, translate_codon)
        ind_aas <- sapply(ind_codons, translate_codon)

        sea_aa_table <- table(sea_aas[!is.na(sea_aas)])
        panasia_aa_table <- table(panasia_aas[!is.na(panasia_aas)])
        ind_aa_table <- table(ind_aas[!is.na(ind_aas)])

        # Determine variant type
        if (!is.na(sea_major_aa) && !is.na(panasia_major_aa)) {
          if (sea_major_aa == "*" || panasia_major_aa == "*") {
            variant_type <- "nonsense"
          } else if (sea_major_aa == panasia_major_aa) {
            variant_type <- "synonymous"
          } else {
            variant_type <- "nonsynonymous"
          }
        } else {
          variant_type <- "unknown"
        }

        # Get genomic context
        context_start <- max(1, pos - 10)
        context_end <- min(aln_length, pos + 10)
        context_seq <- paste(aln_mat[1, context_start:context_end], collapse = "")

        results[[length(results) + 1]] <- data.frame(
          position = pos,
          variant_type = variant_type,
          gene = gene_info$gene_id,
          codon_position = codon_pos,
          aa_position = aa_pos,
          genomic_context_sequence = context_seq,
          major_SEA_allele = sea_major,
          major_SEA_allele_freq = sea_major_count,
          major_PanAsia_Ind_allele = panasia_ind_major,
          major_PanAsia_Ind_allele_freq = panasia_ind_major_count,
          major_SEA_codon_sequence = sea_major_codon,
          major_SEA_codon_frequency = max(sea_codon_table),
          major_PanAsia_codon_sequence = panasia_major_codon,
          major_PanAsia_codon_frequency = max(panasia_codon_table),
          major_Ind_codon_sequence = ind_major_codon,
          major_Ind_codon_frequency = max(ind_codon_table),
          major_SEA_amino_acid = ifelse(is.na(sea_major_aa), NA, sea_major_aa),
          major_SEA_amino_acid_frequency = ifelse(length(sea_aa_table) > 0,
                                                   max(sea_aa_table), NA),
          major_PanAsia_amino_acid = ifelse(is.na(panasia_major_aa), NA, panasia_major_aa),
          major_PanAsia_amino_acid_frequency = ifelse(length(panasia_aa_table) > 0,
                                                       max(panasia_aa_table), NA),
          major_Ind_amino_acid = ifelse(is.na(ind_major_aa), NA, ind_major_aa),
          major_Ind_amino_acid_frequency = ifelse(length(ind_aa_table) > 0,
                                                   max(ind_aa_table), NA),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # Combine results
  if (length(results) > 0) {
    results_df <- bind_rows(results)
    cat(sprintf("\nFound %d differentiating mutations\n", nrow(results_df)))
    return(results_df)
  } else {
    cat("\nNo differentiating mutations found\n")
    return(NULL)
  }
}

# Run analysis
results <- analyze_variants("fmdv2.aln",
                            "O_SEA_Mya_98_TAI_21_2016_transferred_annotation.gff")

# Save results
if (!is.null(results)) {
  write.csv(results, "fmdv_variant_effects.csv", row.names = FALSE)
  cat("\nResults saved to: fmdv_variant_effects.csv\n")

  # Print summary
  cat("\nVariant type summary:\n")
  print(table(results$variant_type))

  # Show first few rows
  cat("\nFirst few variants:\n")
  print(head(results))
}