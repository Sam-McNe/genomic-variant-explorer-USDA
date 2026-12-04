
### Get Genes | In: db connection, gene name, optional transcript ID | Out: list of gene tables
get_gene <- function(con, input_name, tx = NULL){
  input_name <- trimws(input_name)
  gene <- dbGetQuery(con, "SELECT * FROM genes WHERE gene_name = ? COLLATE NOCASE",
                     params = list(input_name))
  
  if (nrow(gene) == 0) return(NULL)
  
  transcripts <- dbGetQuery(con, "SELECT * FROM transcripts WHERE gene_id = ?",
                            params = list(gene$gene_id))
  primary <- transcripts$tx_id[transcripts$is_primary == 1]
  if (is.null(tx)) tx <- primary
  
  features <- dbGetQuery(con, "SELECT * FROM features WHERE tx_id IN (SELECT tx_id FROM transcripts WHERE gene_id = ?)",
                         params = list(gene$gene_id))
  
  sequence <- dbGetQuery(con, "SELECT * FROM sequences WHERE tx_id = ?",
                          params = list(tx))
  
  annotation <- dbGetQuery(con, "SELECT * FROM annotation WHERE tx_id = ?",
                           params = list(tx))
  
  return(list(gene = gene, transcripts = transcripts, primary = primary, tx = tx, features = features, sequence = sequence, annotation = annotation))
  
}

### Get variants within gene | In: VCF path, region | Out: variants table, genotype matrix, raw lines
get_variants <- function(vcf, chr, start, end){
  if (length(chr) != 1 || length(start) != 1 || length(end) != 1 ||
      is.na(chr) || is.na(start) || is.na(end))
    stop("get_variants() needs exactly one region (chr, start, end")
  
  gr <- GRanges(chr, IRanges(start, end))
  lines <- scanTabix(vcf, param = gr)[[1]]
  if (length(lines) == 0) return(NULL)
  
  mat <- do.call(rbind,strsplit(lines, "\t", fixed = TRUE))
  variants <- data.frame(
    chr = mat[, 1],
    pos = as.integer(mat[, 2]),
    ref = mat[, 4],
    alt = mat[ ,5],
    info = mat[ ,8]
  )
  
  # Split multi-allelic sites: one row per alt allele
  alts <- strsplit(variants$alt, ",", fixed = TRUE)
  rec <- rep(seq_len(nrow(variants)), lengths(alts))
  variants <- variants[rec, ]
  variants$alt <- unlist(alts)
  variants$allele <- unlist(lapply(lengths(alts), seq_len))
  variants$rec <- rec
  rownames(variants) <- NULL
  
  header <- headerTabix(vcf)$header
  samples <- strsplit(tail(header, 1), "\t")[[1]][-(1:9)]
  gt <- mat[, 10:ncol(mat), drop = FALSE]
  colnames(gt) <- samples
  gt[] <- sub(":.*","", gt)
  
  return(list(variants = variants, genotypes = gt, lines = lines))
}

### Parse ANN info from one variant | In: one INFO string | Out: table of all SNPEff entries
parse_ann <- function(info) {
  if (!grepl("ANN=", info)) return(NULL)
  ann <- sub(".*ANN=([^;]*).*", "\\1", info)
  entries <- strsplit(ann, ",")[[1]]
  f <- strsplit(entries, "|", fixed = TRUE)
  f <- lapply(f, function(x) { length(x) <- 16; x})
  ann_df <- as.data.frame(do.call(rbind, f))
  names(ann_df) <- c("allele", "effect", "impact", "gene_name", "gene_id", "feature_type", "tx", "biotype", "rank", "hgvs_c", "hgvs_p", "cdna_pos", "cds_pos", "aa_pos", "distance", "warnings")
  return(ann_df)
}

### Get annotation for main table | In: SNPEff table, allele, gene, transcript | Out: One entry row
pick_annotation <- function(ann_df, alt, gene_name, tx_name){
  if (is.null(ann_df)) return(NULL)
  
  a <- ann_df[ann_df$allele == alt, ]
  a <- a[a$gene_name == gene_name, ]
  if(nrow(a) == 0) return(NULL)
  
  if(any(a$tx == tx_name)) {
    a <- a[a$tx == tx_name, ]
  } else{
    rank <- c("HIGH" = 1, "MODERATE" = 2, "LOW" = 3, "MODIFIER" = 4)
    a <- a[order(rank[a$impact]), ]
  }
  return(a[1,])
}

### Get coding sequence positions (handles introns, minus strand without arithmetic) | In: CDS features, strand | Out: genome position of each CDS base
cds_positions <- function(cds_features, strand){
  cds <- cds_features[order(cds_features$start), ]
  pos <- unlist(Map(seq, cds$start, cds$end))
  if(strand == "-") pos <- rev(pos)
  return(pos)
}

### Apply one variant to CDS | In: CDS, CDS positions, strand, VCF pos/ref/alt | Out: list(status, altered CDS with variant applied)
flip <- function(b) chartr("ACGT", "TGCA", b) # compliment 
rc <- function(s) paste(rev(strsplit(flip(s), "")[[1]]), collapse = "") # reverse compliment

apply_variant <- function(cds, cds_pos, strand, var_pos, ref, alt) {
  
  # standardize alt, ref, and CDS to uppercase in case of VCF mismatch
  ref <- toupper(ref); alt <- toupper(alt); cds <- toupper(cds)
  if (grepl("[^ACGTN]", ref) || grepl("[^ACGTN]", alt))
    return(list(status = "unsupported_allele", cds = NULL))
  
  # Remove the anchor from VCF and move position by 1 to account for removal
  while (nchar(ref) > 0 && nchar(alt) > 0 && substr(ref, 1, 1) == substr(alt, 1, 1)) {
    ref <- substr(ref, 2, nchar(ref))
    alt <- substr(alt, 2, nchar(alt))
    var_pos <- var_pos + 1
  }
  
  # RC for minus strand
  if (strand == "-") { ref <- rc(ref); alt <- rc(alt) }
  
  # SNP/ MNP/ Deletions
  # Check if variant position is fully inside the CDS and then find the CDS 
  if (nchar(ref) > 0) {
    idx <- match(var_pos:(var_pos + nchar(ref) - 1), cds_pos) # match var
    if (all(is.na(idx))) return(list(status = "not_in_cds", cds = NULL))
    if (anyNA(idx))      return(list(status = "crosses_cds_boundary", cds = NULL))
    i0 <- min(idx); i1 <- max(idx)
    if (i1 - i0 + 1 != length(idx)) return(list(status = "crosses_cds_boundary", cds = NULL))
    if (substr(cds, i0, i1) != ref)  return(list(status = "ref_mismatch", cds = NULL)) # confirm vcf ref seq and generated ref sequence match
  } 
  # Insertions (ref is empty after removing anchor)
  else { 
    idx <- match(c(var_pos - 1, var_pos), cds_pos) # find positions on either side of the gap
    if (all(is.na(idx))) return(list(status = "not_in_cds", cds = NULL))
    if (anyNA(idx))
      return(list(status = "exon_edge", cds = NULL))
    if (abs(idx[1]- idx[2]) != 1)
      return(list(status = "crosses_cds_boundary", cds = NULL))
    i0 <- max(idx); i1 <- min(idx)
  }
  
  # splice cds before alt + alt + cds after alt
  list(status = "ok",
       cds = paste0(substr(cds, 1, i0 - 1), alt, substr(cds, i1 + 1, nchar(cds))))
}

### Describe a protein change | In: reference CDS, altered CDS | Out: list(class, pos, ref_aa, alt_aa, protein)
protein_change <- function(ref_cds, alt_cds) {
  trim3 <- function(s) substr(s, 1, nchar(s) - nchar(s) %% 3)
  tr    <- function(s) as.character(translate(DNAString(trim3(s)), no.init.codon = TRUE))
  
  # translate, remember whether each hit a stop, then cut at the first stop
  ref_full <- tr(ref_cds); alt_full <- tr(alt_cds)
  ref_stopped <- grepl("*", ref_full, fixed = TRUE)
  alt_stopped <- grepl("*", alt_full, fixed = TRUE)
  ref_p <- sub("\\*.*", "", ref_full)
  alt_p <- sub("\\*.*", "", alt_full)
  
  # compare residue by residue
  r <- strsplit(ref_p, "")[[1]]; a <- strsplit(alt_p, "")[[1]]
  n <- min(length(r), length(a))
  diffs <- which(r[seq_len(n)] != a[seq_len(n)])
  d <- if (length(diffs)) diffs[1] else n + 1          # first changed position
  nt_change <- nchar(alt_cds) - nchar(ref_cds)         # bases gained (+) or lost (-)
  
  # decide the label: first matching rule wins
  class <-
    if (substr(ref_cds, 1, 3) == "ATG" && substr(alt_cds, 1, 3) != "ATG") "start_lost"
  else if (identical(ref_p, alt_p) && alt_stopped == ref_stopped)       "synonymous"
  else if (nt_change %% 3 != 0)                                         "frameshift"
  else if (ref_stopped && !alt_stopped)                                 "stop_lost"
  else if (alt_stopped && length(a) < length(r) + nt_change/3)          "stop_gained"
  else if (nt_change > 0)                                               "inframe_insertion"
  else if (nt_change < 0)                                               "inframe_deletion"
  else if (length(diffs) == 1)                                          "missense"
  else if (length(diffs) > 1)                                           "multiple_missense"
  else                                                                  "unclassified"
  
  if (class == "synonymous"){
    rb <- strsplit(ref_cds, "")[[1]]; ab <- strsplit(alt_cds, "")[[1]]
    m <- min(length(rb), length(ab))
    first <- which(rb[seq_len(m)] != ab[seq_len(m)])[1]
    if(is.na(first)) first <- m + 1
    d <- ceiling(first/3)
  }
  
  list(class   = class,
       pos     = d,
       ref_aa  = if (!is.na(d) && d <= length(r)) r[d] else "*",
       alt_aa  = if (!is.na(d) && d <= length(a)) a[d] else "*",
       protein = alt_p)
}

### Short protein label | In: class, aa_pos, aa_ref, aa_alt | Out: e.g. "D306H", "P21fs", "Q43*"
protein_label <- function(class, pos, ref, alt) {
  ifelse(is.na(class), NA_character_,
  ifelse(class == "missense",          paste0(ref, pos, alt),
  ifelse(class == "synonymous",        paste0(ref, pos, "="),
  ifelse(class == "frameshift",        paste0(ref, pos, "fs"),
  ifelse(class == "stop_gained",       paste0(ref, pos, "*"),
  ifelse(class == "stop_lost",         paste0("*", pos, alt, "ext"),
  ifelse(class == "start_lost",        "M1?",
  ifelse(class == "inframe_deletion",  paste0(ref, pos, "del"),
  ifelse(class == "inframe_insertion", paste0(ref, pos, "ins"),
  paste0(ref, pos, alt))))))))))
}

### Genotype counts for one allele | In: genotype row (one VCF line), allele number | Out: called, het, hom, AF
gt_counts <- function(gt_row, allele) {
  a <- strsplit(gt_row, "[/|]")                       # "0/1" -> c("0","1"); works for phased "0|1" too
  called <- vapply(a, function(x) !any(x == "."), logical(1))
  n_alt  <- vapply(a, function(x) sum(x == as.character(allele)), integer(1))
  c(n_called = sum(called),
    n_het    = sum(called & n_alt == 1),
    n_hom    = sum(called & n_alt == 2),
    af       = sum(n_alt[called]) / (2 * sum(called)))   # diploid: 2 copies per plant
}

### Run one gene through the pipeline | In: db connection, VCF path, gene name, optional tx_id | Out: list(gene, variants, genotypes)
analyze_gene <- function(con, vcf, gene_name, tx = NULL) {
  x <- get_gene(con, gene_name, tx)
  if (is.null(x)) stop("Gene not found: ", gene_name)
  
  v <- get_variants(vcf, x$gene$chr, x$gene$start, x$gene$end)
  if (is.null(v)) return(list(gene = x, variants = NULL, genotypes = NULL))
  
  cds_feat <- x$features[x$features$tx_id == x$tx & x$features$type == "CDS", ]
  cds_pos  <- cds_positions(cds_feat, x$gene$strand)
  ref_cds  <- if (nrow(x$sequence) > 0) x$sequence$cds else ""   # non-coding: empty CDS
  tx_name  <- x$transcripts$tx_name[x$transcripts$tx_id == x$tx]
  
  vars <- v$variants
  vars$effect <- vars$impact <- vars$hgvs_p <- vars$hgvs_c <- NA_character_
  vars$status <- vars$class <- vars$aa_ref <- vars$aa_alt <- NA_character_
  vars$aa_pos <- NA_integer_
  
  for (k in seq_len(nrow(vars))) {
    # SnpEff's view
    a <- pick_annotation(parse_ann(vars$info[k]), vars$alt[k], x$gene$gene_name, tx_name)
    if (!is.null(a)) {
      vars$effect[k] <- a$effect; vars$impact[k] <- a$impact; vars$hgvs_p[k] <- a$hgvs_p; vars$hgvs_c[k] <- a$hgvs_c
    }
    # our view
    res <- apply_variant(ref_cds, cds_pos, x$gene$strand, vars$pos[k], vars$ref[k], vars$alt[k])
    vars$status[k] <- res$status
    if (res$status == "ok") {
      pc <- protein_change(ref_cds, res$cds)
      vars$class[k]  <- pc$class;  vars$aa_pos[k] <- pc$pos
      vars$aa_ref[k] <- pc$ref_aa; vars$aa_alt[k] <- pc$alt_aa
    }
  }
  
  gc   <- t(sapply(seq_len(nrow(vars)), function(k)
            gt_counts(v$genotypes[vars$rec[k], ], vars$allele[k])))
  vars <- cbind(vars, gc)
  
  vars$protein <- protein_label(vars$class, vars$aa_pos, vars$aa_ref, vars$aa_alt)
  
  list(gene = x, variants = vars, genotypes = v$genotypes, lines = v$lines)
}

