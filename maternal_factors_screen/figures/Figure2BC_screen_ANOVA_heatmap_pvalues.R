# Figure 2B-C (Ch2 / screen paper): per-window ANOVA of knockdown effects on qq-normalized H3K9me3 (enrich ~ gene + sex + chip_med_cov + input_med_cov),
# heatmap of effect sizes for FDR < 0.01 windows (2B) and window P values by position (2C); writes the cluster BED (mel.chip.anova.cluster.bed) used by Fig 2D-E
# Written by Kevin Wei (mel.chip.qqnorm.anova.R); copied as is, not yet reviewed/cleaned
# Needs albspk and mirspk in the session (maternal_factors_screen/chip-seq/scripts/09a, 09b); clusters picked by hand with identify(); hcrk8 and dentcol are not defined in this script

en.meta <- read.table("../../reference/metadata/chip_meta.txt", header = T, sep = "\t")
en.meta <- en.meta[-c(4,39:67),]
en.meta$sex <- ifelse(en.meta$sex == "F", "F", ifelse (en.meta$sex == "M", "M", "U"))
st4dex <- grepl(pattern =  "^emb_st4", x = en.meta$stage)
en.meta$gene[st4dex] <- paste(en.meta$gene[st4dex], "_st4", sep = "")
st5dex <- grepl(pattern =  "^emb_st5", x = en.meta$stage)
en.meta$gene[st5dex] <- paste(en.meta$gene[st5dex], "_st5", sep = "")
st5k9dex <- grepl(pattern =  "^H3K9me3", x = en.meta$mark) & !grepl(pattern =  "bad", x = en.meta$gene)

endf <- mirspk$tar$chp[,1:2]
rownames(endf) <- rownames(endf)
mixen <- cbind(albspk$tar$qqen[,-c(1:2)],
               mirspk$tar$qqen[,-c(1:2)])

enx <- mixen[,match(en.meta$chip_ID[st5k9dex ], colnames(mixen))]



reordex <- c(which(endf$chr == "X"),
             which(endf$chr == "2L"),
             which(endf$chr == "2R"), 
             which(endf$chr == "3L"),
             which(endf$chr == "3R"),
             which(endf$chr == "4"),
             which(!endf$chr %in% c("X", "2L", "2R", "3L", "3R", "4")))
enx <- enx[c(reordex),]
endf <- endf[c(reordex),]
chrdex <- endf$chr %in% c("X", "2L", "2R", "3L", "3R", "4")


chrtab <- c(sum(endf$chr == "X"),
            sum(endf$chr == "2L"),
            sum(endf$chr == "2R"), 
            sum(endf$chr == "3L"),
            sum(endf$chr == "3R"),
            sum(endf$chr == "4"))
names(chrtab) <- c("X", "2L", "2R", "3L", "3R", "4")
chrwin <- c(0, chrtab[1],sapply(2:length(chrtab), function(x){sum(chrtab[1:x])}))
chrticks <- chrwin[-length(chrwin)] + chrtab/2

meanenrich <- rowMeans(enx, na.rm = T)

enaov <- list(aovp = rep(NA, nrow(endf)), aoveffect =  matrix(ncol = 200, nrow = nrow(endf)), aovcoef = matrix(ncol = 200, nrow = nrow(endf)))

for (i in 1:nrow(enx)) {
  tab <- en.meta[st5k9dex,]
  tab$enrich <- as.numeric(enx[i,])
  tab <- rbind( tab, data.frame(chip_ID = "AAA", input_ID = "BBB", gene = "aaa", stage = "emb_st5", 
                                mark = "H3K9me3", sex = "F", chip_med_cov = 5, input_med_cov = 5, enrich = meanenrich[i]))
  if (sum(!is.na(tab$enrich)) > 0.5*nrow(tab)) {
    resaov <- aov(enrich ~ gene + sex + chip_med_cov + input_med_cov , data = tab)
    if (ncol(summary(resaov)[[1]]) >= 5) {
      enaov$aovp[i] <- summary(resaov)[[1]][1,5]
      enaov$aoveffect[i,1:length(resaov$effects)] <- resaov$effects
      enaov$aovcoef[i,1:length(resaov$coefficients)] <- resaov$coefficients
    }
  }
}
enaov$aovcoef <- enaov$aovcoef[,1:length(resaov$coefficients)]
colnames(enaov$aovcoef) <- names(resaov$coefficients)
enaov$aovcoef <- enaov$aovcoef[,grepl(pattern = "^gene", colnames(enaov$aovcoef))]
enaov$aovpadjust <- p.adjust(enaov$aovp, method = "fdr")
rownames(enaov$aovcoef) <- 1:nrow(enaov$aovcoef)
enaovhm <- enaov$aovcoef[enaov$aovpadjust < 0.01 & !is.na(rowSums(enaov$aovcoef)),]

colnames(enaovhm) <- gsub("gene", "", colnames(enaovhm))
#enaovhm[enaovhm < -5] <- -5
#enaovhm[enaovhm > 5] <- 5

paletteLength <- 50
myColor <- colorRampPalette(rev(RColorBrewer::brewer.pal(n=11, name = "RdYlBu")))(paletteLength)
# length(breaks) == length(paletteLength) + 1
# use floor and ceiling to deal with even/odd length pallettelengths
myBreaks <- seq(-3, 3, length.out = 101)
myColors <- colorRampPalette(rev(RColorBrewer::brewer.pal(n=11, name = "RdYlBu")))(length(myBreaks) - 1)

rankhm <- pheatmap::pheatmap(enaovhm, treeheight_row = 200, scale = "none",  color = myColors, breaks = myBreaks )

enaov20k <- enaov

#dentcol <- RColorBrewer::brewer.pal(n = 9, name = "Set1")[-6]
dent <- as.dendrogram(rankhm$tree_row)
dent <- dendextend::color_branches(dent, clusters = hcrk8[rankhm$tree_row$order], col = dentcol)
plot(dent)
cnum2 <- identify(dent)
cnumnew <- identify(dent)

clustbed <- endf
clustbed$end <- clustbed$start + 10000
clustbed$cluster <- 0
clustbed$cluster[as.numeric(names(cnumnew[[1]]))] <- 1
clustbed$cluster[as.numeric(names(cnumnew[[2]]))] <- 2
clustbed$cluster[as.numeric(names(cnumnew[[3]]))] <- 3
clustbed$cluster[as.numeric(names(cnumnew[[4]]))] <- 4
write.table(clustbed, "../../reference/tables/mel.chip.anova.cluster.bed", col.names = F, row.names = F, quote = F, sep = "\t")

clustcol <- c(rgb(0,0,0,0.2),  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3")
pvals <- -log10(enaov$aovpadjust)
pvals[pvals > 10] <- 10
plot(pvals[chrdex], xaxt = "n", pch = 20, cex = 0.8,
     col = clustcol[clustbed$cluster[chrdex] + 1],
     ylab = "-log10(p-value)", xlab = "chr", las = 1)
abline(v=chrwin, col = "red")
axis(side = 1, at = chrticks, labels = names(chrtab))
title(main = "10kb window ANOVA")

write.table(clustbed, "../../reference/tables/mel.chip.anova.cluster.new.bed", col.names = F, row.names = F, quote = F, sep = "\t")

genesl <- list()
for (u in unique(en.meta[st5k9dex,3])) {
  genesl[[u]] <- which(en.meta[st5k9dex,3] == u)
}

enxmean <- matrix(nrow = nrow(enx), ncol = length(genesl))
colnames(enxmean) <- names(genesl)
for (i in 1:length(genesl)) {
  enxmean[,i] <- rowSums(enx[,genesl[[i]]], na.rm = T)
}


c1 <- as.numeric(names(cnum2[[1]]))
c2 <- as.numeric(names(cnum2[[2]]))
c3 <- as.numeric(names(cnum2[[3]]))
c4 <- as.numeric(names(cnum2[[4]]))

par(mfrow= c(2,1))
plot(1:nrow(enxmean), enxmean[,2], ylim = c(-3,10), pch = 20, cex = 0.5, col = rgb(0,0,0,0.2), main = "stage 5 piwi-kd mean enrichment")
points((1:15850)[c1], enxmean[c1,2], col = rgb(1,0,0,0.8), pch = 20)
plot(1:15850, enaov20k$aovcoef[,26], ylim = c(-5,5), pch = 20, cex = 0.5, col = rgb(0,0,0,0.2), main = "stage 5 piwi-kd anova effect size")
points((1:15850)[c1], enaov20k$aovcoef[c1,26], pch = 20, col = rgb(1,0,0,0.8), main = "stage 5 piwi-kd anova effect size")
points((1:15850)[c2], enaov20k$aovcoef[c2,26], pch = 20, col = "#377EB8", main = "stage 5 piwi-kd anova effect size")
points((1:15850)[c3], enaov20k$aovcoef[c3,26], pch = 20, col = "#4DAF4A", main = "stage 5 piwi-kd anova effect size")
points((1:15850)[c4], enaov20k$aovcoef[c4,26], pch = 20, col = "#984EA3", main = "stage 5 piwi-kd anova effect size")


par(mfrow= c(2,1))
plot(1:nrow(enxmean), enxmean[,1], ylim = c(-3,10), pch = 20, cex = 0.5, col = rgb(0,0,0,0.2), main = "stage 5 hp1-kd mean enrichment")
points((1:15850)[c1], enxmean[c1,1], col = rgb(1,0,0,0.8), pch = 20)
plot(1:15850, enaov20k$aovcoef[,20], ylim = c(-5,5), pch = 20, cex = 0.5, col = rgb(0,0,0,0.2), main = "stage 5 hp1-kd anova effect size")
points((1:15850)[c1], enaov20k$aovcoef[c1,20], pch = 20, col = rgb(1,0,0,0.8), main = "stage 5 piwi-kd anova effect size")
