# Figures for the SV analysis (Aim 2) and the primate conservation check.
# Needs: ggplot2, dplyr, tidyr, readr   ->   install.packages(c("ggplot2", "dplyr", "tidyr", "readr"))
# Open in RStudio, select all (Cmd+A), and run (Cmd+Enter).
# If your project folder is not in Downloads, change data_dir below.

pkgs <- c("ggplot2", "dplyr", "tidyr", "readr")
install.packages(setdiff(pkgs, rownames(installed.packages())))

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)

data_dir <- "~/Downloads/gene7600_project-main/SV_Data"      # folder with the .tsv files
out_dir  <- "~/Downloads/gene7600_project-main/SV_Figures"   # where the PNGs are saved (made if missing)
dir.create(out_dir, showWarnings = FALSE)

blue <- "#257de0"; orange <- "#f47230"; aqua <- "#00b894"; gray <- "#b3b3b3"
theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
                  axis.title = element_text(color = "grey30"), strip.text = element_text(face = "bold", hjust = 0)))

trait_tissues <- c("Artery_Coronary", "Artery_Aorta", "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Pancreas",
                   "Adipose_Subcutaneous", "Adipose_Visceral_Omentum", "Liver", "Muscle_Skeletal")
pretty <- function(x) gsub("_", " ", x)
read <- function(f) read_tsv(file.path(data_dir, f), show_col_types = FALSE)


# ---- SV-eQTL fraction by tissue ----
tissue <- read("sv_eqtl_by_tissue.tsv") %>%
  mutate(group = ifelse(tissue %in% trait_tissues | startsWith(tissue, "Brain"), "Trait tissue", "Other tissue"),
         tissue = reorder(pretty(tissue), sv_fraction))

ggplot(tissue, aes(sv_fraction * 100, tissue, fill = group)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c("Trait tissue" = blue, "Other tissue" = gray), name = NULL) +
  labs(x = "eGenes whose lead eQTL is an SV (%)", y = NULL) +
  theme(legend.position = "top")
ggsave(file.path(out_dir, "sv_eqtl_by_tissue.png"), width = 6.5, height = 8.5, dpi = 300, bg = "white")

ggplot(tissue, aes(egenes, sv_fraction * 100, color = group)) +
  geom_point(size = 2.5) +
  scale_color_manual(values = c("Trait tissue" = blue, "Other tissue" = gray), name = NULL) +
  labs(x = "eGenes in tissue", y = "eGenes whose lead eQTL is an SV (%)") +
  theme(panel.grid.major.y = element_line(), legend.position = "top")
ggsave(file.path(out_dir, "sv_fraction_vs_egenes.png"), width = 5, height = 4, dpi = 300, bg = "white")


# ---- Where SV-eQTLs fall relative to their gene (unique SV-gene pairs) ----
# needs sv_eqtls_all.tsv in SV_Data (skipped with a message if it is not there)
if (file.exists(file.path(data_dir, "sv_eqtls_all.tsv"))) {
pairs <- read("sv_eqtls_all.tsv") %>%
  distinct(lead_sv, gene_id, .keep_all = TRUE) %>%
  filter(sv_type != "INV") %>%
  mutate(type = recode(sv_type, ALU = "Mobile element", LINE1 = "Mobile element", SVA = "Mobile element",
                       MEI = "Mobile element", MIXED = "Mixed CNV", DUP = "Duplication", DEL = "Deletion",
                       BND = "Breakpoint (BND)"),
         location = case_when(sv_in_cds ~ "Coding", sv_in_exon ~ "UTR only", TRUE ~ "Outside exons"))

location <- bind_rows(mutate(pairs, type = "All SV-eQTLs"), pairs) %>%
  count(type, location) %>%
  group_by(type) %>%
  mutate(pct = 100 * n / sum(n), label = paste0(type, " (n=", format(sum(n), big.mark = ","), ")")) %>%
  ungroup() %>%
  mutate(label = factor(label, levels = rev(unique(label[order(match(type, c("All SV-eQTLs", "Mixed CNV",
                        "Duplication", "Deletion", "Mobile element", "Breakpoint (BND)")))]))),
         location = factor(location, levels = c("Outside exons", "UTR only", "Coding")))

ggplot(location, aes(pct, label, fill = location)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(pct >= 6, paste0(round(pct), "%"), "")), position = position_stack(vjust = 0.5), size = 3) +
  scale_fill_manual(values = c("Coding" = blue, "UTR only" = orange, "Outside exons" = aqua), name = NULL,
                    breaks = c("Coding", "UTR only", "Outside exons")) +
  labs(x = "Unique SV-gene pairs (%)", y = NULL) +
  theme(legend.position = "top")
ggsave(file.path(out_dir, "sv_location_by_type.png"), width = 7, height = 3.5, dpi = 300, bg = "white")
} else message("sv_eqtls_all.tsv not in SV_Data, so skipping sv_location_by_type.png")


# ---- Candidate vs background genes in the expected trait tissues (250 kb clumping) ----
enrich <- read("sv_enrichment_trait_tissues.tsv") %>%
  filter(window == "kb_250") %>%
  mutate(Candidate = 100 * cand_sv / cand_egenes, Background = 100 * bg_sv / bg_egenes,
         significant = ifelse(fdr < 0.05, "Candidate genes, FDR < 0.05", "Candidate genes, FDR >= 0.05"),
         trait = factor(recode(trait, scz = "Schizophrenia", t2d = "Type 2 diabetes", cad = "Coronary artery disease"),
                        levels = c("Schizophrenia", "Type 2 diabetes", "Coronary artery disease")),
         tissue = reorder(pretty(sub("Brain_", "", tissue)), Candidate))

ggplot(enrich, aes(y = tissue)) +
  geom_segment(aes(x = Background, xend = Candidate, yend = tissue), color = "grey80", linewidth = 1) +
  geom_point(aes(x = Background, color = "Background genes"), size = 2.5) +
  geom_point(aes(x = Candidate, shape = significant), color = blue, size = 2.8, stroke = 1.2) +
  scale_color_manual(values = c("Background genes" = gray), name = NULL) +
  scale_shape_manual(values = c("Candidate genes, FDR < 0.05" = 16, "Candidate genes, FDR >= 0.05" = 1), name = NULL) +
  facet_grid(trait ~ ., scales = "free_y", space = "free_y") +
  labs(x = "eGenes whose lead eQTL is an SV (%)", y = NULL) +
  theme(panel.grid.major.x = element_line(), legend.position = "top", strip.text.y = element_text(angle = 0))
ggsave(file.path(out_dir, "sv_enrichment_trait_tissues.png"), width = 8, height = 7, dpi = 300, bg = "white")


# ---- Where schizophrenia candidate SV-eQTLs are active (top 12) ----
grid <- read("scz_sv_eqtl_tissue_grid.tsv") %>%
  rename(sv_eqtl = 1) %>%
  slice_max(n_tissues, n = 12, with_ties = FALSE) %>%
  separate(sv_eqtl, c("gene", "sv_id"), sep = " \\| ", remove = FALSE) %>%
  mutate(sv_type = case_when(grepl("MIXED", sv_id) ~ "mixed CNV", grepl("DUP", sv_id) ~ "duplication",
                             grepl("DEL", sv_id) ~ "deletion", grepl("MEI|ALU|LINE|SVA", sv_id) ~ "mobile element insertion",
                             TRUE ~ "SV"),
         size_kb = suppressWarnings(as.numeric(sub(".*_", "", sv_id)) - as.numeric(sub(".*_([0-9]+)_[0-9]+$", "\\1", sv_id))) / 1000,
         sv_eqtl = paste0(gene, ": ", sv_type, ifelse(is.na(size_kb), "", paste0(", ", round(size_kb, 1), " kb")),
                          "  [", n_tissues, "/48 tissues]")) %>%
  select(-gene, -sv_id, -sv_type, -size_kb) %>%
  pivot_longer(-c(sv_eqtl, n_tissues), names_to = "tissue", values_to = "active") %>%
  mutate(group = ifelse(startsWith(tissue, "Brain"), "Brain", "Other tissues"),
         tissue = pretty(sub("Brain_", "", tissue)),
         sv_eqtl = reorder(sv_eqtl, n_tissues),
         active = ifelse(active == 1, "SV is lead eQTL", "Not lead eQTL"))

ggplot(grid, aes(tissue, sv_eqtl, fill = active)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("SV is lead eQTL" = blue, "Not lead eQTL" = "grey94"), name = NULL) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Target gene: SV type, size") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7), panel.grid = element_blank(),
        legend.position = "top")
ggsave(file.path(out_dir, "scz_sv_eqtl_tissue_grid.png"), width = 11, height = 5, dpi = 300, bg = "white")


# ---- Primate conservation of candidate SV regions (SVs active in 2+ tissues) ----
species_names <- c(chimp = "Chimpanzee", bonobo = "Bonobo", gorilla = "Gorilla", orangutan = "Orangutan", macaque = "Macaque")
primate <- read("sv_primate_conservation.tsv") %>%
  filter(n_tissues >= 2) %>%
  mutate(locus = case_when(grepl("^17:4[34]", lead_sv_coord) ~ "17q21.31",
                           grepl("^6:(2[89]|3[0-3])[0-9]{6}", lead_sv_coord) ~ "MHC",
                           grepl("ZDHHC11B", genes) ~ "chr5 ZDHHC11B",
                           TRUE ~ "Other"),
         locus = factor(locus, levels = c("17q21.31", "MHC", "chr5 ZDHHC11B", "Other")),
         start = as.numeric(sub(".*:([0-9]+)-.*", "\\1", lead_sv_coord)),
         end = as.numeric(sub(".*-", "", lead_sv_coord)),
         type_name = recode(sv_type, MIXED = "mixed CNV", DUP = "duplication", DEL = "deletion",
                            MEI = "mobile element insertion", ALU = "Alu insertion", LINE1 = "LINE-1 insertion"),
         size = ifelse(end - start > 1, paste0(", ", round((end - start) / 1000, 1), " kb"), ""),
         sv = paste0(gsub(",", ", ", genes), ": ", type_name, size, "  [", lead_sv, "]")) %>%
  pivot_longer(ends_with("_frac_mapped"), names_to = "species", values_to = "frac") %>%
  mutate(species = factor(species_names[sub("_frac_mapped", "", species)], levels = species_names),
         sv = reorder(sv, n_tissues))

ggplot(primate, aes(species, sv, fill = frac)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = format(round(frac, 2), nsmall = 2), color = frac > 0.6), size = 2.6, show.legend = FALSE) +
  scale_color_manual(values = c("TRUE" = "white", "FALSE" = "grey15")) +
  scale_fill_gradient(low = "#eef4fc", high = "#0c447c", limits = c(0, 1),
                      name = "Fraction of SV region\nthat lifts over") +
  facet_grid(locus ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Primate genome the human SV region was lifted over to", y = "Human SV-eQTL (target genes: SV type, size)") +
  theme(panel.grid = element_blank(), axis.text.y = element_text(size = 7), strip.text.y = element_text(angle = 0),
        axis.text.x = element_text(size = 10, face = "bold", color = "grey15", angle = 45, hjust = 1, vjust = 1))
ggsave(file.path(out_dir, "primate_conservation.png"), width = 10, height = 9, dpi = 300, bg = "white")
