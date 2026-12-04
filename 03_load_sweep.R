# Copy sweep results into the main database and index them
library(DBI); library(RSQLite)
setwd("/project/sugarbeet/samuel/VMT_Testing/vmt_db_v1")
source("config.R")

stopifnot(file.exists(cfg$db), file.exists(cfg$sweep_db))

stopifnot(file.copy(cfg$db, paste0(cfg$db,".", format(Sys.time(), "%Y%m%d_%H%M"), ".bak")))

con <- dbConnect(SQLite(), cfg$db)
dbExecute(con, sprintf("ATTACH DATABASE '%s' AS sweep", cfg$sweep_db))

# refuse to load an incomplete sweep
n_err <- dbGetQuery(con, "SELECT COUNT(*) AS n FROM sweep.sweep_log WHERE error IS NOT NULL")$n
n_log <- dbGetQuery(con, "SELECT COUNT(*) AS n FROM sweep.sweep_log")$n
n_gen <- dbGetQuery(con, "SELECT COUNT(*) AS n FROM genes")$n
if (n_err > 0 || n_log != n_gen) stop("Sweep incomplete: ", n_log, "/", n_gen, " genes, ", n_err, " errors")

if (!"variant_effects" %in% dbGetQuery(con, "SELECT name FROM sweep.sqlite_master WHERE type = 'table'")$name)
  stop("sweep file has no variant_effects table")

dbExecute(con, "DROP TABLE IF EXISTS main.variant_effects")
dbExecute(con, "CREATE TABLE main.variant_effects AS SELECT * FROM sweep.variant_effects")
dbExecute(con, "DROP TABLE IF EXISTS main.sweep_meta")
dbExecute(con, "CREATE TABLE main.sweep_meta AS SELECT * FROM sweep.meta")

n_src <- dbGetQuery(con, "SELECT COUNT(*) AS n FROM sweep.variant_effects")$n
n_dst <- dbGetQuery(con, "SELECT COUNT(*) AS n FROM main.variant_effects")$n
if (n_src != n_dst) stop("Copy mismatch: ", n_src, " rows in sweep, ", n_dst, " in main")

dbExecute(con, "DETACH DATABASE sweep")

dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_ve_gene   ON variant_effects(gene_name)")
dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_ve_class  ON variant_effects(class)")
dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_ve_impact ON variant_effects(impact)")

message("Loaded ", dbGetQuery(con, "SELECT COUNT(*) AS n FROM variant_effects")$n, " variant rows")
dbDisconnect(con)