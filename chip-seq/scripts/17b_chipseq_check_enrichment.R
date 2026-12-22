# QC: check enrichment
# Organized from: raw/piwi_chip/scripts/processing_data/check_enrich.R
# STATUS: organized (paths and helpers updated), not yet reviewed/cleaned
library(data.table)
library(dplyr)
library(ggplot2)

### Directories ###
counts_dir <- "../processed/counts/100kb/"

### Files ###
avg_cov_file <- "DBCC030B5_mappedtodmel-all-chromosome-r6.61_100kb_sorted_meancov.bed"
counts_file <- "DBCC030B5_mappedtodmel-all-chromosome-r6.61_100kb_sorted_counts.bed"
auto_chr <- c("2L", "2R", "3L", "3R", "4")

### Open Files ###
avg_cov_tab <- fread(file.path(counts_dir, avg_cov_file))
avg_cov_tab <- avg_cov_tab[,postion := seq(1, length(avg_cov_tab$V1), by = 1)]

avg_cov_tab_auto <- avg_cov_tab[V1 %in% auto_chr]

counts_tab <- fread(file.path(counts_dir, counts_file))
counts_tab <- counts_tab[,postion := seq(1, length(counts_tab$V1), by = 1)]

median(avg_cov_tab$V4)
median(avg_cov_tab[V4 > 0]$V4)
median(avg_cov_tab_auto$V4)
mean(avg_cov_tab$V4)
table((avg_cov_tab$V4))

p <- ggplot(avg_cov_tab[V4 > 0], aes(x = V4)) +
  geom_histogram(bins = 1000) +
  ylim(0, 50)
p

q <- ggplot(avg_cov_tab, aes(x = postion, y = V4)) +
  geom_point(size = 0.5,alpha = 0.5 ) +
  ylim(0, 100) +
  theme()
q

r <- ggplot(avg_cov_tab, aes(x = postion, y = log2(V4/median(avg_cov_tab$V4) + 0.01 ) ) ) +
  geom_point(size = 0.5,alpha = 0.5 ) +
  ylim(-20, 30)
r
