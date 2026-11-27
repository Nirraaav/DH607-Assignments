## DH607 Assignment 01 -- Problem 14 (programming)
## More DNA = more genes?

library(tidyverse)
theme_set(theme_bw(base_size = 11))

## ---- read the three NCBI genome reports -------------------------------
base <- "https://ftp.ncbi.nlm.nih.gov/genomes/GENOME_REPORTS/"
get_report <- function(f) {
  if (!file.exists(f)) download.file(paste0(base, f), f, quiet = TRUE)
  # every column is read as text: the reports use "-" for missing values,
  # so letting readr guess produces different types for different files
  read_tsv(f, col_types = cols(.default = col_character()), progress = FALSE)
}
eukaryotes  <- get_report("eukaryotes.txt")
prokaryotes <- get_report("prokaryotes.txt")
viruses     <- get_report("viruses.txt")

# the virus report stores size in Kb, the other two in Mb
viruses$`Size (Mb)` <- as.character(as.numeric(viruses$`Size (Kb)`) / 1000)

eukaryotes$taxon  <- "Eukaryote"
prokaryotes$taxon <- "Prokaryote"
viruses$taxon     <- "Virus"

FilterData <- function(df) {
  df %>% filter(Status %in% c("Chromosome", "Complete Genome", "Scaffold"))
}

all.data <- bind_rows(list(prokaryotes, viruses, eukaryotes))
data.filtered <- FilterData(all.data)
data.filtered$Genes       <- as.numeric(data.filtered$Genes)
data.filtered$`Size (Mb)` <- as.numeric(data.filtered$`Size (Mb)`)
data.filtered <- data.filtered %>%
  filter(!is.na(Genes)) %>%
  filter(!is.na(`Size (Mb)`)) %>%
  filter(Genes > 0, `Size (Mb)` > 0)

cat("rows before filtering:", nrow(all.data), "\n")
cat("rows after  filtering:", nrow(data.filtered), "\n")
print(table(data.filtered$taxon))

## ---- (a) distribution of the gene counts ------------------------------
cat("\n(a) summary of Genes\n")
print(summary(data.filtered$Genes))

p_a <- ggplot(data.filtered, aes(log10(Genes), fill = taxon)) +
  geom_histogram(bins = 60, colour = NA, alpha = 0.8) +
  scale_fill_brewer(palette = "Set1") +
  labs(x = expression(log[10](number~of~genes)), y = "count", fill = NULL)
ggsave("fig_hist.png", p_a, width = 7, height = 2.9, dpi = 300)

## ---- (b) 99.5% quantile -----------------------------------------------
percentile <- 0.995
ngenes_995percentile <- quantile(data.filtered$Genes, percentile)
cat("\n(b) 99.5% quantile of Genes\n")
print(ngenes_995percentile)

## ---- (c) drop the top 0.5% --------------------------------------------
data.ultrafiltered <- data.filtered %>% filter(Genes < ngenes_995percentile)
cat("\n(c) rows retained:", nrow(data.ultrafiltered),
    "  dropped:", nrow(data.filtered) - nrow(data.ultrafiltered), "\n")
print(table(data.ultrafiltered$taxon))
cat("largest gene counts that were dropped:\n")
print(data.filtered %>% filter(Genes >= ngenes_995percentile) %>%
        arrange(desc(Genes)) %>% select(`#Organism/Name`, taxon, Genes) %>% head(5))

## ---- (d) genes vs genome size -----------------------------------------
p_d <- ggplot(data.ultrafiltered, aes(`Size (Mb)`, Genes, colour = taxon)) +
  geom_point(size = 0.2, alpha = 0.3) +
  facet_wrap(~taxon, scales = "free_x") +
  scale_x_log10() + scale_y_log10() +
  scale_color_brewer(palette = "Set1") +
  theme(legend.position = "none", panel.spacing = unit(1, "lines")) +
  labs(x = "genome size (Mb)", y = "number of genes")
ggsave("fig_genes_vs_size.png", p_d, width = 7, height = 3.0, dpi = 300)

cat("\n(d) log-log fit of genes on genome size, per taxon\n")
print(data.ultrafiltered %>% group_by(taxon) %>%
        summarise(n = n(),
                  r = cor(log10(Genes), log10(`Size (Mb)`)),
                  slope = coef(lm(log10(Genes) ~ log10(`Size (Mb)`)))[2],
                  median_genes = median(Genes),
                  median_size_Mb = median(`Size (Mb)`),
                  median_genes_per_Mb = median(Genes / `Size (Mb)`)))

## ---- (e) the two clouds in the eukaryotes -----------------------------
euk <- data.ultrafiltered %>% filter(taxon == "Eukaryote")
p_e <- ggplot(euk, aes(`Size (Mb)`, Genes, colour = Group)) +
  geom_point(size = 0.9, alpha = 0.7) +
  scale_x_log10() + scale_y_log10() +
  scale_color_brewer(palette = "Set2") +
  labs(x = "genome size (Mb)", y = "number of genes", colour = NULL)
ggsave("fig_eukaryotes.png", p_e, width = 6.2, height = 3.4, dpi = 300)

cat("\n(e) eukaryotes by Group\n")
print(euk %>% group_by(Group) %>%
        summarise(n = n(),
                  median_size_Mb = median(`Size (Mb)`),
                  median_genes = median(Genes),
                  median_genes_per_Mb = median(Genes / `Size (Mb)`)) %>%
        arrange(median_size_Mb))

cat("\n(e) the low-lying band of eukaryotic entries (Genes < 100)\n")
print(euk %>% filter(Genes < 100) %>%
        select(`#Organism/Name`, Group, `Size (Mb)`, Genes, Proteins) %>% head(6))
print(euk %>% filter(Genes < 100) %>% count(Group))
