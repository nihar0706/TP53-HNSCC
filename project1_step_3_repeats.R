library(DESeq2)
library(ggplot2)

counts_dir <- path.expand("~/gse296367/counts")

sampleTable <- data.frame(
  sampleName = c("DMSO_KNO3_1","DMSO_KNO3_2","DMSO_KNO3_3",
                 "DMSO_KCl_1","DMSO_KCl_2","DMSO_KCl_3"),
  fileName   = c("GSM8969210.txt","GSM8969211.txt","GSM8969212.txt",
                 "GSM8969213.txt","GSM8969214.txt","GSM8969215.txt"),
  condition  = factor(c("KNO3","KNO3","KNO3","KCl","KCl","KCl"),
                      levels = c("KCl","KNO3"))
)

dds <- DESeqDataSetFromHTSeqCount(
  sampleTable = sampleTable,
  directory   = counts_dir,
  design      = ~ condition
)

dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "KNO3", "KCl"))
vsd <- vst(dds, blind = TRUE)

colSums(counts(dds))
sizeFactors(dds)

pcaData <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pv <- round(100 * attr(pcaData, "percentVar"))
ggplot(pcaData, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 3) +
  geom_text(vjust = -1.2, size = 3) +
  xlab(paste0("PC1: ", pv[1], "%")) +
  ylab(paste0("PC2: ", pv[2], "%"))
