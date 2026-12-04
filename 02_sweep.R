# Genome-wide run of analyze_gene(): stores variant effects + a log of errors/timing
library(DBI); library(RSQLite); library(Rsamtools); library(Biostrings)
setwd("/project/sugarbeet/samuel/VMT_Testing/vmt_db_v1")
source("R/functions.R")
source("config.R")

con <- dbConnect(SQLite(), cfg$db, flags = SQLITE_RO)   # read-only
out <- dbConnect(SQLite(), cfg$sweep_db)                     # separate results file
vcf <- cfg$vcf

genes <- dbGetQuery(con, "SELECT gene_name FROM genes")$gene_name

# Resume: skip genes already logged, and clear any half-written gene
if (dbExistsTable(out, "sweep_log")) {
  dbExecute(out, "DELETE FROM variant_effects
                  WHERE gene_name NOT IN (SELECT gene_name FROM sweep_log)")
  done  <- dbGetQuery(out, "SELECT gene_name FROM sweep_log")$gene_name
  genes <- setdiff(genes, done)
  message("Resuming: ", length(done), " genes already done, ", length(genes), " to go")
}

keep <- c("chr", "pos", "ref", "alt", "allele", "effect", "impact", "hgvs_p", "hgvs_c",
          "status", "class", "aa_pos", "aa_ref", "aa_alt", "protein",
          "n_called", "n_het", "n_hom", "af")

for (i in seq_along(genes)) {
  g <- genes[i]; t0 <- Sys.time()
  err <- NA_character_; n <- 0L
  
  tryCatch({
    a <- analyze_gene(con, vcf, g)
    if (!is.null(a$variants)) {
      v <- a$variants[, keep]
      v$gene_name <- g
      v$tx_id     <- a$gene$tx
      dbWriteTable(out, "variant_effects", v, append = TRUE)
      n <- nrow(v)
    }
  }, error = function(e) err <<- conditionMessage(e))
  
  dbWriteTable(out, "sweep_log", append = TRUE,
               data.frame(gene_name = g, n_variants = n,
                          secs = as.numeric(Sys.time() - t0, units = "secs"), error = err))
  if (i %% 1000 == 0) message(i, " / ", length(genes), " genes done")
}

dbExecute(out, "CREATE INDEX IF NOT EXISTS idx_ve_gene ON variant_effects(gene_name)")
dbWriteTable(out, "meta", overwrite = TRUE, data.frame(
  key   = c("run_date", "functions_md5", "genome", "vcf", "genome_db"),
  value = c(as.character(Sys.time()),
            unname(tools::md5sum("R/functions.R")),
            cfg$genome, cfg$vcf, cfg$db)))
dbDisconnect(con); dbDisconnect(out)
Sys.chmod(cfg$sweep_db, mode = "0444")
message("Finished")

#Sys.chmod(cfg$sweep_db, mode = "0644")