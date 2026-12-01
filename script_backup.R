# Input (Folder"data") :
#  TCGA-BRCA.star_counts.tsv.gz
#  TCGA-BRCA.clinical.tsv.gz
#  Gencode.v36.annotation.gtf.gene.probemap
# Outputs: CSV files in the project folder, charts in folder "figs"

# Note : The fitted DESeq2 object(dds) is not saved to disk. 

## Step 0 - Setup and checks 

stopifnot(  
  file.exists("data/TCGA-BRCA.star_counts.tsv.gz"),
  file.exists("data/TCGA-BRCA.clinical.tsv.gz"),
  file.exists("data/Gencode.v36.annotation.gtf.gene.probemap")
)

if (!requireNamespace("BiocManager", quietly = TRUE))
   install.packages("BiocManager")
bioc_pkgs <- c("DESeq2", "clusterProfiler", "org.Hs.eg.db")
missing_bioc <- bioc_pkgs[!bioc_pkgs %in%
rownames(installed.packages())]
if(length(missing_bioc) > 0) BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
cran_pkgs <- c("ggplot2", "stringr")
missing_cran <- cran_pkgs[!cran_pkgs %in%
rownames(installed.packages())]
if (length(missing_cran) > 0) install.packages(missing_cran)

library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(survival)
library(ggplot2)

dir.create("figs", showWarnings = FALSE)


## Step 01 : Load and fliter samples 

counts <- read.delim("data/TCGA-BRCA.star_counts.tsv.gz", row.names = 1, check.names = FALSE)
sample_code <- substr(colnames(counts), 14, 15)
keep <- sample_code %in% c("01", "11")
counts_f <- counts[, keep]
group <- ifelse(sample_code[keep] == "01", "tumor", "normal")
raw <- round(2^counts_f - 1)
table(group)
dim(raw)

## Step 02 : DESeq2 object 

coldata <- data.frame(row.names = colnames(raw), group = factor(group, levels = c("normal", "tumor")))
all(rownames(coldata) == colnames(raw))
raw_mat <- as.matrix(raw)
dds <- DESeqDataSetFromMatrix(countData = raw_mat, colData = coldata, design = ~ group)
dds

## Step 3 - Filter low count genes
# Keep genes with atleast 10 reads in atleast 113 samples

keep_genes <- rowSums(counts(dds) >= 10) >= 113
dds <- dds[keep_genes, ]
dim(dds) 

## Step 4 - Run DESeq2 model
# contrast : tumor vs normal (normal is the baseline)

dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "tumor", "normal"))
summary(res)

## Step 5 - Save results

write.csv(as.data.frame(res), "deseq2_results.csv")
file.exists("deseq2_results.csv")

## Step 6 - Stricter gene list
# Rule : adjusted p< 0.05 and atleast a 2-fold change (|log2FC| >= 1)

res_df <- as.data.frame(res)
sig <- subset(res_df, padj < 0.05 & abs(log2FoldChange) >= 1)
nrow(sig)
table(sig$log2FoldChange > 0)

## Step 7 - Ranking top 10 genes and save the file

sig <- sig[order(-abs(sig$log2FoldChange)), ]
head(sig[, c("baseMean", "log2FoldChange", "padj")], 10)
write.csv(sig, "deseq2_significant.csv")
file.exists("deseq2_significant.csv")

## Step 8 - Attaching gene names 

map <- read.delim("data/gencode.v36.annotation.gtf.gene.probemap")
head(map)
sig$gene <- map$gene[match(rownames(sig), map$id)]
sum(is.na(sig$gene))
head(sig[, c("gene", "baseMean", "log2FoldChange", "padj")], 10)
write.csv(sig, "deseq2_significant_named.csv")
file.exists("deseq2_significant_named.csv")


## Step 9 : Applying a rule to look up top 20 
# rule : average expression (baseMean) atleast 100.

summary(sig$baseMean)
short <- subset (sig, baseMean >= 100)
nrow(short)
short <- short[order(-abs(short$log2FoldChange)), ]
head(short[, c("gene", "baseMean", "log2FoldChange", "padj")], 20)
write.csv(short, "candidates_shortlist.csv")
file.exists("candidates_shortlist.csv")


## Step 10 : Prepare gene IDs for pathway analysis 
# Remove the version numver (ENSG...)

sig_ids <- sub("\\..*","", rownames(sig))
head(sig_ids)
length(unique(sig_ids)) == nrow(sig)


## Step 11 : Convert Ensembl Ids to Entrez IDs

conv <- bitr(sig_ids, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
nrow(conv)
length(unique(conv$ENSEMBL))
head(conv)


## Step - 12 - Building the background and running a test 
bg_ids <- sub("\\..*", "", rownames(res))
bg <- bitr(bg_ids, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
nrow(bg)
ego <- enrichGO(gene = unique(conv$ENTREZID), universe = unique(bg$ENTREZID), OrgDb = org.Hs.eg.db, ont= "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, readable = TRUE)
nrow(as.data.frame(ego))
head(as.data.frame(ego)[, c("Description", "Count", "p.adjust")], 10)


## Step - 13 - Simplify and plot 

write.csv(as.data.frame(ego), "go_bp_enrichment.csv")
ego_s <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
nrow(as.data.frame(ego_s))
head(as.data.frame(ego_s)[, c("Description", "Count", "p.adjust")], 10)
p_dot <- dotplot(ego_s, showCategory = 15)
p_dot
ggsave("figs/fig_go_dotplot.png", p_dot, width = 8, height = 6, dpi = 200)


## Step - 14 - Narrower merger and a short list to report 

write.csv(as.data.frame(ego_s), "go_bp_enrichment_simplified.csv")
ego_s5 <- simplify(ego, cutoff = 0.5, by = "p.adjust", select_fun = min)
nrow(as.data.frame(ego_s5))
write.csv(as.data.frame(ego_s5), "go_bp_enrichment_simplified_0.5.csv")

## Step - 15 : Survival Table 

# Time : days to death or days to last follow up 
# 1 if dead, 0 if alive 
clin <- read.delim("data/TCGA-BRCA.clinical.tsv.gz", check.names = FALSE)
tumor_ids <- colnames(counts)[sample_code == "01"]
stopifnot(all(tumor_ids %in% clin$sample), !any(duplicated(clin$sample)))

surv <- clin[match(tumor_ids, clin$sample), ]
surv$patient <- substr(surv$sample, 1, 12)
surv$event <- ifelse(surv$vital_status.demographic == "Dead", 1,
                     ifelse(surv$vital_status.demographic == "Alive", 0, NA))
surv$time  <- ifelse(surv$event == 1,
                     surv$days_to_death.demographic,
                     surv$days_to_last_follow_up.diagnoses)

# Drop rule 1: missing event, missing time, or time <= 0.
n_start <- nrow(surv)
surv_ok <- subset(surv, !is.na(time) & !is.na(event) & time > 0)
n_drop1 <- n_start - nrow(surv_ok)

# Drop rule 2: one row per patient (keep the first tumor sample listed).
n_before2 <- nrow(surv_ok)
surv_ok <- surv_ok[!duplicated(surv_ok$patient), ]
n_drop2 <- n_before2 - nrow(surv_ok)

cat("Tumor samples:", n_start,
    "| dropped (bad or missing time/event):", n_drop1,
    "| dropped (repeat patient):", n_drop2,
    "| patients analysed:", nrow(surv_ok),
    "| deaths:", sum(surv_ok$event), "\n")


## Step 16 - Survival test for the top 20 shortlist genes -------------

# The 20 genes are the top 20 by effect size, fixed before any survival result was seen. Median split (High vs Low) and log-rank test.
# p-values are corrected for 20 tests (Benjamini-Hochberg).

genes20 <- head(short[order(-abs(short$log2FoldChange)), ], 20)
out <- data.frame()
for (i in seq_len(nrow(genes20))) {
  id   <- rownames(genes20)[i]
  expr <- as.numeric(unlist(counts[id, surv_ok$sample]))
  grp  <- ifelse(expr > median(expr), "High", "Low")
  if (length(unique(grp)) < 2) next
  d <- survdiff(Surv(surv_ok$time, surv_ok$event) ~ grp)
  out <- rbind(out, data.frame(
    gene        = genes20$gene[i],
    n_high      = sum(grp == "High"),
    n_low       = sum(grp == "Low"),
    high_vs_low = round((d$obs[1] / d$exp[1]) / (d$obs[2] / d$exp[2]), 2),
    p           = 1 - pchisq(d$chisq, 1)))
}
out$padj <- p.adjust(out$p, method = "BH")
out <- out[order(out$p), ]
out

write.csv(out, "survival_top20_results.csv", row.names = FALSE)
write.csv(surv_ok[, c("sample", "patient", "time", "event")],
          "survival_table_clean.csv", row.names = FALSE)


## Step 17 

# Figure 1: samples by type
f1 <- data.frame(
  type = c("Primary tumor (kept)", "Solid tissue normal (kept)", "Metastatic (excluded)"),
  n    = c(sum(sample_code == "01"), sum(sample_code == "11"), sum(sample_code == "06")))
f1$type <- factor(f1$type, levels = f1$type)
p1 <- ggplot(f1, aes(type, n, fill = type)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4) +
  scale_fill_manual(values = c("#2b5c8a", "#d9822b", "#8a8f98")) +
  labs(title = "Figure 1. Samples in the TCGA-BRCA expression file", x = NULL, y = "Number of samples") +
  theme_classic()
ggsave("figs/fig1_samples.png", p1, width = 6.2, height = 3.6, dpi = 200)

# Figure 2: genes left after each filter
f2 <- data.frame(
  step = c("All genes in file", "After low-count filter",
           "Significant, >= 2-fold change", "Average expression >= 100"),
  n    = c(nrow(counts), nrow(res_df), nrow(sig), nrow(short)))
f2$step <- factor(f2$step, levels = f2$step)
p2 <- ggplot(f2, aes(step, n, fill = step)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4) +
  scale_fill_manual(values = c("#8a8f98", "#2b5c8a", "#2b5c8a", "#2b5c8a")) +
  scale_x_discrete(labels = function(x) stringr::str_wrap(x, 14)) +
  labs(title = "Figure 2. Genes remaining after each filtering step", x = NULL, y = "Number of genes") +
  theme_classic()
ggsave("figs/fig2_funnel.png", p2, width = 7.4, height = 3.9, dpi = 200)

# Figure 3: direction of change
f3 <- data.frame(
  dir = c("Higher in tumor", "Lower in tumor"),
  n   = c(sum(sig$log2FoldChange > 0), sum(sig$log2FoldChange < 0)))
p3 <- ggplot(f3, aes(n, dir, fill = dir)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.2) +
  scale_fill_manual(values = c("Higher in tumor" = "#2b5c8a", "Lower in tumor" = "#d9822b")) +
  scale_y_discrete(limits = rev) +
  xlim(0, 5200) +
  labs(title = "Figure 3. Direction of change in significant genes", x = "Number of genes", y = NULL) +
  theme_classic()
ggsave("figs/fig3_direction.png", p3, width = 7, height = 3.2, dpi = 200)

# Figure 4: top 20 shortlist genes by effect size
top <- head(short[order(-abs(short$log2FoldChange)), ], 20)
top$gene <- factor(top$gene, levels = rev(top$gene))
p4 <- ggplot(top, aes(log2FoldChange, gene, fill = log2FoldChange > 0)) +
  geom_col(show.legend = FALSE) +
  scale_fill_manual(values = c("TRUE" = "#2b5c8a", "FALSE" = "#d9822b")) +
  labs(title = "Figure 4. Top 20 genes by effect size (average expression >= 100)",
       x = "log2 fold change (tumor vs. normal)", y = NULL) +
  theme_classic()
ggsave("figs/fig4_top20.png", p4, width = 6.4, height = 5.4, dpi = 200)

# Figure 5: pathway terms before and after merging
f5 <- data.frame(
  step = c("Before merging", "After merging (cutoff 0.7)", "After merging (cutoff 0.5)"),
  n    = c(nrow(as.data.frame(ego)), nrow(as.data.frame(ego_s)), nrow(as.data.frame(ego_s5))))
f5$step <- factor(f5$step, levels = f5$step)
p5 <- ggplot(f5, aes(step, n, fill = step)) +
  geom_col(show.legend = FALSE) +
  geom_text(aes(label = n), vjust = -0.4) +
  scale_fill_manual(values = c("#8a8f98", "#2b5c8a", "#2b5c8a")) +
  labs(title = "Figure 5. Enriched biological process terms", x = NULL, y = "Enriched GO terms") +
  theme_classic()
ggsave("figs/fig5_pathways.png", p5, width = 5.8, height = 3.4, dpi = 200)

# Figure 6: survival curves for PAX7 (exploratory).
# PAX7 is shown because it had the smallest p-value in the 20-gene test.
# It is NOT significant after correction, and the title says so.
gene_plot <- "PAX7"
id_plot   <- rownames(short)[short$gene == gene_plot][1]
expr_plot <- as.numeric(unlist(counts[id_plot, surv_ok$sample]))
surv_ok$group <- ifelse(expr_plot > median(expr_plot), "High", "Low")
fit <- survfit(Surv(time / 365.25, event) ~ group, data = surv_ok)
n_hi <- sum(surv_ok$group == "High")
n_lo <- sum(surv_ok$group == "Low")
padj_plot <- round(out$padj[out$gene == gene_plot], 3)

png("figs/fig6_pax7_survival.png", width = 1400, height = 900, res = 200)
plot(fit, col = c("#2b5c8a", "#d9822b"), lwd = 2,
     xlab = "Years since diagnosis", ylab = "Proportion surviving",
     main = paste0("Figure 6. ", gene_plot, " expression and survival (exploratory)\n",
                   "Adjusted p = ", padj_plot, ", not significant after correction"),
     cex.main = 0.85)
legend("bottomleft",
       c(paste0("High ", gene_plot, " (n = ", n_hi, ")"),
         paste0("Low ", gene_plot, " (n = ", n_lo, ")")),
       col = c("#2b5c8a", "#d9822b"), lwd = 2, bty = "n")
dev.off()


## Step 18 - Final check against the numbers in the report -------------
# Every row should say TRUE. A FALSE means something changed.

checks <- data.frame(
  item = c("tumor samples", "normal samples", "genes after low-count filter",
           "significant genes", "shortlist (baseMean >= 100)",
           "GO terms before merging", "GO terms, cutoff 0.7", "GO terms, cutoff 0.5",
           "patients in survival analysis", "deaths in survival analysis"),
  expected = c(1106, 113, 26428, 6978, 3363, 754, 296, 60, 1072, 149),
  found    = c(sum(group == "tumor"), sum(group == "normal"), nrow(res_df),
               nrow(sig), nrow(short), nrow(as.data.frame(ego)),
               nrow(as.data.frame(ego_s)), nrow(as.data.frame(ego_s5)),
               nrow(surv_ok), sum(surv_ok$event)))
checks$match <- checks$expected == checks$found
print(checks)


