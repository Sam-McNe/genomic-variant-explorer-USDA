library(DBI)
library(RSQLite)
library(rtracklayer)
library(Rsamtools)
library(Biostrings)

setwd("/project/sugarbeet/samuel/VMT_Testing/vmt_db_v1")
source("config.R")

###### 1. Create db file if doesnt exist
con <- dbConnect(SQLite(), cfg$db)

###### 2. Read in GFF
gff <- import(cfg$gff)
# table(gff$type)
# names(mcols(gff))
# head(gff[gff$type == 'gene'])

######  2.5 Process gff a bit
gene_rows <- gff[gff$type == "gene"]
mrna_rows <- gff[gff$type == "mRNA"]
feat_rows <- gff[gff$type %in% c("exon","CDS","five_prime_UTR","three_prime_UTR")]

######  3. Create dataframes to be saved as tables in db
genes <- data.frame(
  gene_id = gene_rows$ID,
  gene_name = gene_rows$Name,
  chr = as.character(seqnames(gene_rows)),
  start = start(gene_rows),
  end = end(gene_rows),
  strand = as.character(strand(gene_rows))
)

transcripts <- data.frame(
  tx_id = mrna_rows$ID,
  tx_name = mrna_rows$Name,
  gene_id = as.character(mrna_rows$Parent),
  chr = as.character(seqnames(mrna_rows)),
  start = start(mrna_rows),
  end = end(mrna_rows),
  strand = as.character(strand(mrna_rows)),
  is_primary = mrna_rows$longest %in% "1"
)
# all(transcripts$gene_id %in% genes$gene_id)
# sum(transcripts$is_primary)
# table(table(transcripts$gene_id))

features <- data.frame(
  tx_id = as.character(feat_rows$Parent),
  type = as.character(feat_rows$type),
  chr = as.character(seqnames(feat_rows)),
  start = start(feat_rows),
  end = end(feat_rows),
  strand = as.character(strand(feat_rows)),
  phase = feat_rows$phase
)
# table(features$type)
# all(features$tx_id %in% transcripts$tx_id)
# table(features$phase[features$type == "CDS"])

## --- Annotation table ---
annotation <- read.delim(cfg$annot,
                         quote = "", check.names = FALSE)
# names(annotation)
# head(annotation)
names(annotation)[1] <- "pacId"
names(annotation) <- gsub("-","_", names(annotation))

annotation$tx_id <- transcripts$tx_id[match(annotation$transcriptName, transcripts$tx_name)]
sum(is.na(annotation$tx_id))

# ----- Sequences table -----

## Read fastas

cds_fa <- readDNAStringSet(cfg$cds_fa)
prot_fa <- readAAStringSet(cfg$prot_fa)
#head(names(cds_fa))

sequences <- data.frame(
  tx_id = sub(".* ID=(\\S+).*", "\\1", names(cds_fa)),
  cds = as.character(cds_fa)
)
prot_ids <- sub(".* ID=(\\S+).*", "\\1", names(prot_fa))
sequences$protein <- as.character(prot_fa)[match(sequences$tx_id, prot_ids)]
# all(sequences$tx_id %in% transcripts$tx_id)
# sum(is.na(sequences$protein))

# Meta table
meta <- data.frame(key = c("built","genome", "gff", "genome_fasta", "cds_fasta", "protein_fasta", "annotation" ),
                   value = c(as.character(Sys.time()), cfg$genome,
                             cfg$gff,
                             cfg$fasta,
                             cfg$cds_fa,
                             cfg$prot_fa,
                             cfg$annot))

######  4. Save dataframes as db tables
dbWriteTable(con, "genes", genes, overwrite = TRUE)
dbWriteTable(con, "transcripts", transcripts, overwrite = TRUE)
dbWriteTable(con, "features", features, overwrite = TRUE)
dbWriteTable(con, "annotation", annotation, overwrite = TRUE)
dbWriteTable(con, "sequences", sequences, overwrite = TRUE)
dbWriteTable(con, "meta", meta, overwrite = TRUE)

######  5. Create indices for tables
dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_gene_name on genes(gene_name)")
dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_tx_gene on transcripts(gene_id)")
dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_feat_tx on features(tx_id)")
dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_annot_tx on annotation(tx_id)")
dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_seq_tx on sequences(tx_id)")

######  Testing
dbGetQuery(con, "SELECT * FROM genes WHERE gene_name = ?", params = list("Bevul.1G000100"))

dbListTables(con)

dbDisconnect(con)
