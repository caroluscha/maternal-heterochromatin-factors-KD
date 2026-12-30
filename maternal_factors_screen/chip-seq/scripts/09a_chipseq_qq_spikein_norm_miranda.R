# QQ spike-in normalization of embryo H3K9me3 ChIP (libraries spiked with D. miranda chromatin)
# Written by Kevin Wei (mel.chip.qq.mir.R); copied as is (paths pointed into the repo)
# STATUS: reviewed (Dec 30, 2026)
# Makes the mirspk object (ref / spk / tar windows, qq-normalized enrichment) used by the screen ANOVA (Ch2 Fig 2B-C)
# Note: needs zoo::rollapply; run interactively in the same R session as the ANOVA script
# Run from maternal_factors_screen/chip-seq/scripts/
data_dir <- "../processed/genome_coverage/1kb/"   # 1kb mean-coverage files from 04 (D. mel + spike-in)
meta_dir <- "../../../reference/metadata/"         # piwi.meta.txt: Kevin's sample sheet (not in the repo yet)


piwimeta <- read.table(file.path(meta_dir, "piwi.meta.txt"), sep = "\t", header = F)

win <- 25
win.spk <- win
winsize <- 10

reffiles <- list.files(path = data_dir, pattern = "miranda.*bed", full.names = T)

chp_ref <- grep(paste(paste0(piwimeta[,1], "_mappedtoD.miranda"), collapse =  "|"), reffiles, value = T)
inp_ref <- grep(paste(paste0(piwimeta[,2], "_mappedtoD.miranda"), collapse =  "|"), reffiles, value = T)

achrs <- c("MullerB", "MullerE") #autosomes
chrs <- c("Contig_Y1", "Contig_Y2", "MullerA", "MullerAD","MullerB", "MullerC", "MullerE", "MullerF") # all chromosomes

ref <- read.table(chp_ref[1], sep = "\t", header = F)
ref$V5 <- read.table(inp_ref[1], sep = "\t", header = F)[,4]
colnames(ref) <- c("chr", "start", "end", "chp", "inp")
ref$chp <- rep(0, nrow(ref))
ref$inp <- rep(0, nrow(ref))

names <- gsub(pattern = "_mapped.*$", "", basename(chp_ref))
refs <- list()
refs$chp <- read.table(chp_ref[1], sep = "\t", header = F)[, 1:3]
colnames(refs$chp) <- c("chr", "start", "end")
refs$inp <- refs$chp
refs$en <- refs$chp

refswin <- list()
chps <- c()
chrwin <- c()
startwin <- c()
endwin <- c()
all <- read.table(chp_ref[1], sep = "\t", header = F)
refallchr <- unique(all$V1)
for (c in refallchr) {
  chps <- c(chps, rollapply(all$V4[all$V1 == c], winsize, by = winsize, mean, partial = T, align = "left"))
  chrwin <- c(chrwin, all$V1[all$V1 == c][seq(1, sum(all$V1 == c), by = winsize)])
  startwin <- c(startwin, all$V2[all$V1 == c][seq(1, sum(all$V1 == c), by = winsize)])
  endwin <- c(endwin, all$V3[all$V1 == c][seq(1, sum(all$V1 == c), by = winsize)])
}
refswin$chp <- data.frame(chr = chrwin, start = startwin)
refswin$inp <- refswin$chp
refswin$en <- refswin$chp

for (i in 1:length(inp_ref)) {
  chp.t <- read.table(chp_ref[i], sep = "\t", header = F)
  inp.t <- read.table(inp_ref[i], sep = "\t", header = F)
  
  ref$chp <- ref$chp + chp.t[,4]
  ref$inp <- ref$inp + inp.t[,4]
  
  chps <- c()
  inps <- c()
  for (c in achrs) {
    chps <- c(chps, rollapply(chp.t[chp.t$V1 == c,4], win.spk, by = win.spk, mean, partial = T, align = "left"))
    inps <- c(inps, rollapply(inp.t[inp.t$V1 == c,4], win.spk, by = win.spk, mean, partial = T, align = "left"))
  }
  chp_med <- median(chps)
  inp_med <- median(inps)
  
  refs$chp[[names[i]]] <- chp.t[,4]
  refs$inp[[names[i]]] <- inp.t[,4]
  refs$en[[names[i]]] <- (chp.t[,4]/chp_med + 0.01)/(inp.t[,4]/inp_med + 0.01)
  
  chps <- c()
  inps <- c()
  for (c in refallchr) {
    chps <- c(chps, rollapply(chp.t[chp.t$V1 == c, 4], winsize, by = winsize, mean, partial = T, align = "left"))
    inps <- c(inps, rollapply(inp.t[inp.t$V1 == c, 4], winsize, by = winsize, mean, partial = T, align = "left"))
  }
  
  refswin$chp[[names[i]]] <- chps
  refswin$inp[[names[i]]] <- inps
  refswin$en[[names[i]]] <- ifelse(chps == 0 & inps == 0, NA, (chps/chp_med + 0.01)/(inps/inp_med + 0.01))
}



inps <- c()
chps <- c()
for (c in achrs) {
  inp.t <- ref$inp[ref$chr == c]
  chp.t <- ref$chp[ref$chr == c]
  inps <- c(inps, rollapply(inp.t, win.spk, by = win.spk, mean, partial = T, align = "left"))
  chps <- c(chps, rollapply(chp.t, win.spk, by = win.spk, mean, partial = T, align = "left"))
}
std_inps_med <- median(inps)
std_chps_med <- median(chps)
ref$chpnorm <- ref$chp/std_chps_med
ref$inpnorm <- ref$inp/std_inps_med
ref$enrich <- (ref$chpnorm + 0.01)/(ref$inpnorm + 0.01)

refwin <- refswin$chp[,1:2]
inps <- c()
chps <- c()
for (c in refallchr) {
  chp.t <- ref$chp[ref$chr == c]
  inp.t <- ref$inp[ref$chr == c]
  chps <- c(chps, rollapply(chp.t, winsize, by = winsize, mean, partial = T, align = "left"))
  inps <- c(inps, rollapply(inp.t, winsize, by = winsize, mean, partial = T, align = "left"))
}
std_chps_med <- median(chps)
std_inps_med <- median(inps)
refwin$chp <- chps
refwin$inp <- inps
refwin$en <- ((chps/std_chps_med + 0.01)/(inps/std_inps_med + 0.01))
plot(log2(refwin$en[!grepl(pattern = "Y", refwin$chr)]))

hist(log2(refwin$en[!grepl(pattern = "Y", refwin$chr)]), breaks = seq(-10.1,10, by=0.2), xlim = c(-5,5))
hist(log2(albspk$ref$en), breaks = seq(-10.1,10, by=0.2), xlim = c(-5,5))

#plot(log2(ref$enrich), pch = 20, cex = 0.5, col = rgb(1,0,0,0.2), ylim = c(-8,8))
#plot(log2(refs$en$DBCC030A1), pch = 20, cex = 0.5, col = rgb(0,0,1,0.2))

#refq <- quantile(refwin$en, probs = seq(0,1, by = 0.005))




## target (melanogaster) chip processing


tarfiles <- list.files(path = data_dir, pattern = "miranda.*bed", full.names = T)
tarfiles <- gsub("mappedtoD.miranda_PacBio2.1", "mappedtodmel-all-chromosome-r6.61", tarfiles)


chp_tar <- grep(paste(paste0(piwimeta[,1], "_mappedtodmel"), collapse =  "|"), tarfiles, value = T)
inp_tar <- grep(paste(paste0(piwimeta[,2], "_mappedtodmel"), collapse =  "|"), tarfiles, value = T)

achrs <- c("2L", "2R", "3L", "3R", "4") #autosomes
chrs <- c("X", "2L", "2R", "3L", "3R", "4") # all chromosomes

tar <- read.table(chp_tar[1], sep = "\t", header = F)
tar$V5 <- read.table(inp_tar[1], sep = "\t", header = F)[,4]
colnames(tar) <- c("chr", "start", "end", "chp", "inp")
tar$chp <- rep(0, nrow(tar))
tar$inp <- rep(0, nrow(tar))

names <- gsub(pattern = "_mapped.*$", "", basename(chp_tar))
tars <- list()
tars$chp <- read.table(chp_tar[1], sep = "\t", header = F)[, 1:3]
colnames(tars$chp) <- c("chr", "start", "end")
tars$inp <- tars$chp
tars$en <- tars$chp

tarswin <- list()
chps <- c()
chrwin <- c()
startwin <- c()
endwin <- c()
all <- read.table(chp_tar[1], sep = "\t", header = F)
allchr <- unique(all$V1)
contigs <- c(0)
for (c in allchr) {
  chps <- c(chps, rollapply(all$V4[all$V1 == c], winsize, by = winsize, mean, partial = T, align = "left"))
  chrwin <- c(chrwin, all$V1[all$V1 == c][seq(1, sum(all$V1 == c), by = winsize)])
  startwin <- c(startwin, all$V2[all$V1 == c][seq(1, sum(all$V1 == c), by = winsize)])
  endwin <- c(endwin, all$V3[all$V1 == c][seq(1, sum(all$V1 == c), by = winsize)])
  contigs <- c(contigs, contigs[length(contigs)] + length(seq(1, sum(all$V1 == c), by = winsize)))
}

tarswin$chp <- data.frame(chr = chrwin, start = startwin)
tarswin$inp <- tarswin$chp
tarswin$en <- tarswin$chp

for (i in 1:length(inp_tar)) {
  chp.t <- read.table(chp_tar[i], sep = "\t", header = F)
  inp.t <- read.table(inp_tar[i], sep = "\t", header = F)
  
  tar$chp <- tar$chp + chp.t[,4]
  tar$inp <- tar$inp + inp.t[,4]
  
  chps <- c()
  inps <- c()
  for (c in achrs) {
    chps <- c(chps, rollapply(chp.t[chp.t$V1 == c,4], win.spk, by = win.spk, mean, partial = T, align = "left"))
    inps <- c(inps, rollapply(inp.t[inp.t$V1 == c,4], win.spk, by = win.spk, mean, partial = T, align = "left"))
  }
  chp_med <- median(chps)
  inp_med <- median(inps)
  
  tars$chp[[names[i]]] <- chp.t[,4]
  tars$inp[[names[i]]] <- inp.t[,4]
  tars$en[[names[i]]] <- (chp.t[,4]/chp_med + 0.01)/(inp.t[,4]/inp_med + 0.01)
  
  chps <- c()
  inps <- c()
  for (c in allchr) {
    chps <- c(chps, rollapply(chp.t[chp.t$V1 == c, 4], winsize, by = winsize, mean, partial = T, align = "left"))
    inps <- c(inps, rollapply(inp.t[inp.t$V1 == c, 4], winsize, by = winsize, mean, partial = T, align = "left"))
  }
  
  tarswin$chp[[names[i]]] <- chps
  tarswin$inp[[names[i]]] <- inps
  tarswin$en[[names[i]]] <- ifelse(chps == 0 & inps == 0, NA, (chps/chp_med + 0.01)/(inps/inp_med + 0.01))
}



inps <- c()
chps <- c()
for (c in achrs) {
  inp.t <- tar$inp[tar$chr == c]
  chp.t <- tar$chp[tar$chr == c]
  inps <- c(inps, rollapply(inp.t, win.spk, by = win.spk, mean, partial = T, align = "left"))
  chps <- c(chps, rollapply(chp.t, win.spk, by = win.spk, mean, partial = T, align = "left"))
}
std_inps_med <- median(inps)
std_chps_med <- median(chps)
tar$chpnorm <- tar$chp/std_chps_med
tar$inpnorm <- tar$inp/std_inps_med
tar$enrich <- (tar$chpnorm + 0.01)/(tar$inpnorm + 0.01)

tarwin <- tarswin$chp[,1:3]
inps <- c()
chps <- c()
for (c in allchr) {
  chp.t <- tar$chp[tar$chr == c]
  inp.t <- tar$inp[tar$chr == c]
  chps <- c(chps, rollapply(chp.t, winsize, by = winsize, mean, partial = T, align = "left"))
  inps <- c(inps, rollapply(inp.t, winsize, by = winsize, mean, partial = T, align = "left"))
}
std_chps_med <- median(chps)
std_inps_med <- median(inps)
tarwin$chp <- chps
tarwin$inp <- inps
tarwin$en <- (chps/std_chps_med + 0.01)/(inps/std_inps_med + 0.01)


##processs qq normalization


qr <- quantile(log2(refwin$en[!grepl(pattern = "Y", refwin$chr)]), probs= seq(0,1, by = 0.001))
names(qr) <- as.numeric(sub("%", "", names(qr)))/100

refswin$qqen <- refswin$en
tarswin$qqen <- tarswin$en

for (i in 1:length(names)) {
#  pdf(file = paste(c(data_dir, names[[i]], ".qqnorm.pdf"), collapse= ""), width = 11.5, height = 8)
#  par(mar = c(4.5,4.5,4.5,1))
#  layout(matrix(c(1,2,3,3), 2, 2, byrow = TRUE), widths=c(1,2), heights=c(1,1))
  lci <- log2(refswin$en[[names[i]]][!grepl(pattern = "Y", refwin$chr)])
  zeronas <- is.na(lci)
  lci <- lci[!zeronas]
  q1 <- quantile(lci, probs= seq(0,1, by = 0.001))
  names(q1) <- as.numeric(sub("%", "", names(q1)))/100
  qq <- q1-qr # qr is the quantiles in the reference chip
  
  ## linear model fit
  
  names(qq) <- round(q1, digits = 4)
  l2fc <- as.numeric(names(qq))
  lmycept <- sapply(6:(length(qq)-5), function(x) {lm(as.numeric(qq[(x-2):(x+2)]) ~ l2fc[(x-2):(x+2)])$coefficients[1] })
  lmslope <- sapply(6:(length(qq)-5), function(x) {lm(as.numeric(qq[(x-2):(x+2)]) ~ l2fc[(x-2):(x+2)])$coefficients[2] })
  
  l2fc <- as.numeric(names(qq)[6:(length(qq)-5)])
  lmycept <- c(lm(as.numeric(qq[1:5]) ~ as.numeric(names(qq[1:5])))$coefficients[1], lmycept,
               lm(as.numeric(qq[(length(qq)-4):length(qq)]) ~ as.numeric(names(qq[(length(qq)-4):length(qq)])))$coefficients[1])
  lmslope <- c(lm(as.numeric(qq[1:5]) ~ as.numeric(names(qq[1:5])))$coefficients[2], lmslope,
               lm(as.numeric(qq[(length(qq)-4):length(qq)]) ~ as.numeric(names(qq[(length(qq)-4):length(qq)])))$coefficients[2])
  lmycept <- c(lmycept[1], lmycept)
  lmslope <- c(lmslope[1], lmslope)
  l2fc <- c(-100, as.numeric(qq[5]), l2fc, 100)
  
  lci <- log2(refswin$en[[names[i]]])
  zeronas <- is.na(lci)
  lci <- lci[!zeronas]
  qqdex <- sapply(lci, function(x) {tail(which(l2fc < x), n = 1) + 1})
  
  tr <- as.numeric(lci*lmslope[qqdex] + lmycept[qqdex])
  
#  plot(names(qq), qq, pch = 20, las = 1, cex.axis = 0.8, cex.axis = 0.8,
#       ylab = "adjustment", xlab = "spike in log2(enrichment)", main = "QQ adjustment")
#  sapply(which(is.finite(lmycept) & is.finite(lmslope)), function(x){abline(a=lmycept[x], b=lmslope[x], col = rgb(0,0,1,0.05))})
  
#  plot(lci, pch = 20, cex = 0.4, ylim = c(-3,6), cex.axis = 0.8, cex.lab = 0.8, col = rgb(0,0,1,0.5), las = 1, ylab = "log2(enrichment)",
#       main = paste(c(basename(chp_ref)[i], "spike enrichment"), collapse = " "))
#  points(lci - tr, pch = 20, cex = 0.4, col = rgb(1,0,0,0.5))
  refswin$qqen[[names[i]]][!zeronas] <- lci - tr
  
  
  ##target adjustment
  zeronas <- is.na(tarswin$en[[names[i]]])
  lci <- log2(tarswin$en[[names[i]]])[!zeronas]
  
  qqdex <- sapply(lci, function(x) {tail(which(l2fc < x), n = 1) + 1})
  tr <- as.numeric(lci*lmslope[qqdex] + lmycept[qqdex])
#  plot((1:nrow(tarswin$en))[!zeronas], lci, pch = 20, cex = 0.4, ylim = c(-2,5), cex.axis = 0.8, cex.lab = 0.8, col = rgb(0,0,1,0.5),
#       main = paste(c(basename(chp_tar)[i], "target enrichment"), collapse = " "), xaxt='n',
#       xlab = "Chr", ylab="log2(enrichment)", las = 1)
#  points((1:nrow(tarswin$en))[!zeronas], lci-tr, pch = 20, cex = 0.4, col = rgb(1,0,0,0.5))
#  abline(v=contigs[contigs[-1] - contigs[-(length(contigs))] > 10], lty = 2)
#  abline(v=contigs[which(contigs[-1] - contigs[-(length(contigs))] > 10) + 1], lty = 2)
#  axis(1, at = contigs[-length(contigs)] + (contigs[-1] - contigs[-length(contigs)])/2, labels = allchr)
  tarswin$qqen[[names[i]]][!zeronas] <- lci - tr
#  dev.off()
}
mirspk <- list(ref = refwin, 
               spk = refswin, 
               tar = tarswin)


