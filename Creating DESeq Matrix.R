library(DESeq2)
library(tidyverse)

meta <- read_csv("metadata.csv")
counts <- read_csv("02.Results/matrices/gene_counts_raw.csv")
counts <- data.frame(counts)
meta <- data.frame(meta)
# make sample the rownames
rownames(meta) <- meta$sample
meta$sample <- NULL
rownames(counts) <- counts$gene_id
counts$gene_id <- NULL
#ensure all rownames in meta exist as column in counts
all(rownames(meta) == colnames(counts))

meta$group = factor(meta$group)
meta$group <- relevel(meta$group, ref = "Control_gRNA")

dds <- DESeqDataSetFromMatrix(countData = round(as.matrix(counts)), colData=meta, design= ~group)
dds  <-dds[rowSums(counts(dds)) >= 10, ]

dds<- DESeq(dds)

res_grhl_vs_ctrl <- results(
  dds,
  contrast = c("group", "grhl1_3", "Control_gRNA")
)
res_grhl_vs_ctrl <- as.data.frame(res_grhl_vs_ctrl) %>%
  rownames_to_column("gene_id") %>%
  arrange(padj)

write.csv(res_grhl_vs_ctrl, "GRHL1_3_vs_Control_gRNA.csv", row.names = FALSE)

