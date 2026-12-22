# Spike-in normalization of enrichment
# Organized from: raw/piwi_chip/scripts/processing_data/norm_enrich.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(optparse)
library(data.table)
library(tools)
library(stringdist)
library(stringr)
library(tools)

print(paste0("Using ", as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")), " cores"))
setDTthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))

parser <- OptionParser(
  usage =
    "Takes in a 4 column chip enrichment file and scaling factor table to normalize enrichment.
  Enrichment files are in log2 and normalization table is not log2")

parser <- add_option(parser, "--enrich", dest = "enrich_file", action = "store", type = "character",
                     help = "Counts need to be in bedgraph format.
                     EX: --enrich FILE1")
parser <- add_option(parser, "--normtable", dest = "normtable_file", action = "store", type = "character",
                     help = "Counts need to be in bedgraph format.
                     EX: --normtable FILE1")

#parse arguments
args <- parse_args(parser)
#assign arguments to variables
enrich_file <- args$enrich_file
normtable_file <- args$normtable_file

#enrich_file <- "../processed/enrich/100kb/DBCC030A1_mappedtodmel-all-chromosome-r6.61_100kb.enrich4"
#normtable_file <- "../../reference/tables/all_melchip_spikein_factor.txt"

if (is.null(enrich_file) || length(enrich_file) == 0 ||
    is.null(normtable_file) || length(normtable_file) == 0) {
  stop("Please provide at least one enrich and normalization file.")
}

norm_tab <- fread(normtable_file, header = TRUE, stringsAsFactors = FALSE)
norm_tab[, sample_id := norm_tab$Chip]

enrich_id  <- sub("_mappedto.*", "", basename(enrich_file))

enrich_hits  <- norm_tab[sample_id == enrich_id, spikenormfactor]

if (length(enrich_hits) == 0) {
  stop(sprintf("Median coverage for enrich sample_id '%s' not found in %s", enrich_id, normtable_file))
}
if (length(enrich_hits) > 1) {
  stop(sprintf("Duplicate scaling factor rows for enrich sample_id '%s' in %s", enrich_id, normtable_file))
}

scaling_factor  <- as.double(enrich_hits)

print(paste("Scaling factor for", enrich_file, "is", scaling_factor))

bed_enrich <- fread(enrich_file, header = FALSE, stringsAsFactors = FALSE, showProgress = T)

enrich_norm <- bed_enrich[[4]] - log2(scaling_factor)

norm_enrich_tab <- data.table(bed_enrich[[1]], bed_enrich[[2]], bed_enrich[[3]], enrich_norm)

if (grepl("\\.enrich", enrich_file)) {
  enrich_out <- sub(pattern = "\\.enrich", replacement = "_norm.enrich", basename(enrich_file))
} else {
  enrich_out <- paste0(basename(enrich_file),"_norm.enrich")
}

write.table(norm_enrich_tab, file = file.path(dirname(enrich_file), enrich_out), row.names = F, col.names = F, quote = F, sep = "\t")

