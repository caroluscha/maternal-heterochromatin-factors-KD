library(data.table)
library(optparse)


parser <- OptionParser(usage = "takes a list of bed graph files with the 4th row being the average
                       coverage of the window and calculates the median of the average coverage")
#arguments for command line
parser <- add_option(parser, "--files", dest = "files", action = "store", type = "character",
                     help = "coverage files need to be in bedgraph format. Enter files as comma separated.
                     EX: --files FILE1,FILE2,FILE3")
parser <- add_option(parser, "--chr", dest = "chr", action = "store", type = "character", default = "",
                     help = "list of chromosomes/scaffolds to calculate the median of. usually provide autosomes
                     EX: --chr CHR1,CHR2,CHR3")
parser <- add_option(parser, "--xchr", dest = "xchr", action = "store", type = "character", default = "",
                     help = "chromosome to calculate median coverage of the sex chromosome
                     EX: --xchr CHR4,CHR5")

parser <- add_option(parser, "--out", dest = "output", action = "store", type = "character", default = "",
                     help = "name of output file")

args <- parse_args(parser)

### Define function ###
#assign argument inputs to variables 
files <- unlist(strsplit(args$files, ","))
chr <- unlist(strsplit(args$chr, ","))
xchr <- unlist(strsplit(args$xchr, ","))

if (length(chr) == 1L && chr[1] == "")  chr  <- character(0)
if (length(xchr) == 1L && xchr[1] == "") xchr <- character(0)

output <- args$output

med_df <- data.table()

collapse_1kb_to_20kb <- function(df, drop_incomplete = TRUE) {
  # ensure data.table and standard column names
  dt <- as.data.table(df)
  setnames(dt, c("V1","V2","V3","V4"))
  
  # assign bin IDs based on genomic start (0-based coordinate)
  dt[, bin_id := V2 %/% 20000L]
  
  # summarize within each 20 kb bin
  res <- dt[, .(
    n_windows   = .N,
    median_20kb = median(as.numeric(V4), na.rm = TRUE),
    bin_start   = min(V2),
    bin_end     = max(V3)
  ), by = .(V1, bin_id)]
  
  # optionally drop incomplete bins (< 20 × 1 kb windows)
  if (drop_incomplete) res <- res[n_windows == 20L]
  
  # add absolute coordinates of the bin edges
  res[, `:=`(
    bin_start = bin_id * 20000L,
    bin_end   = bin_start + 20000L
  )]
  
  return(res[])
}


### Loops through all the files ###
for (i in seq_along(files)) {
  fle <- files[i]
  avg_cov <- fread(file = fle, header=F)
  
  bins20_med_cov <- collapse_1kb_to_20kb(avg_cov)

  #coverage files will be filtered for specified chromosomes if provided
  if (length(chr)) {
    bins20_auto <- bins20_med_cov[V1 %in% chr]
  } else if (length(xchr)) {
    # if no autosomes provided, infer autosomes as "everything that's not in xchr"
    bins20_auto <- bins20_med_cov[!V1 %in% xchr]
  } else {
    # neither provided -> treat all as autosomes
    bins20_auto <- bins20_med_cov
  }
  
  if (length(xchr)) {
    bins20_x <- bins20_med_cov[V1 %in% xchr]
  } else {
    bins20_x <- bins20_med_cov[0]  # empty
  }
  
  auto_med <- if (nrow(bins20_auto)) median(bins20_auto$median_20kb, na.rm = TRUE) else NA_real_
  x_med    <- if (nrow(bins20_x))    median(bins20_x$median_20kb,    na.rm = TRUE) else NA_real_
  
  print(fle)
  print(chr)
  print(xchr)
  print(paste("median autosome coverage (20kb medians):", auto_med))
  if (length(xchr)) print(paste("median xchr coverage (20kb medians):", x_med))
  

  med_df <- rbind(med_df,
                  data.table(file = fle,
                             auto_med_cov = auto_med,
                             xchr_med_cov = x_med))
}

if (nzchar(output)) {
  fwrite(med_df, file = output, sep = "\t", quote = FALSE)
  message("Wrote: ", output)
} else {
  print(med_df)
}




