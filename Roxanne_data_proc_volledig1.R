library(tidyverse)

# 1. Werkmap instellen (pas dit pad aan naar een lokale map, bijv. Downloads)
# setwd("C:/Users/Roxan/Downloads")

# 2. Data manueel inladen
annot <- read_csv(file.choose())   # Kies protein_annotation.csv
npx_raw <- read_csv(file.choose()) # Kies proteins_npx_raw.csv
meta <- read_csv(file.choose())    # Kies sample_metadata.csv

# Controle of sample_kit_id exact gelijk loopt
stopifnot(identical(npx_raw$sample_kit_id, meta$sample_kit_id))

# 3. Kwaliteitscontrole en filtering op eiwitniveau (onafhankelijk van groepslabels)
annot_clean <- annot %>%
  filter(!duplicate_olink_id) %>%
  mutate(inflam_prio = ifelse(panel == "Inflammation", 1, 0)) %>%
  arrange(assay, desc(inflam_prio), pct_below_lod) %>%
  distinct(assay, .keep_all = TRUE) %>%
  filter(pct_missing <= 20, pct_below_lod <= 50) %>%
  select(-inflam_prio)

cat("Start aantal eiwitten:", nrow(annot), "\n")
cat("Na QC filtering behouden eiwitten:", nrow(annot_clean), "\n")

# 4. Selectie van de belangrijkste pro-inflammatoire cytokines
gekozen_cytokines <- c(
  "TNF_OID20473",   # TNF-alpha
  "IL1B",           # IL-1beta
  "IL6_OID20563",   # IL-6
  "IFNG",           # IFN-gamma
  "CXCL8_OID20631", # IL-8 (CXCL8)
  "IL17A",          # IL-17A
  "IL12B",          # IL-12
  "IL18",           # IL-18
  "CCL2"            # CCL2 (MCP-1)
)

cytokine_info <- annot_clean %>%
  filter(protein %in% gekozen_cytokines) %>%
  select(protein, assay, panel, pct_below_lod, pct_missing, npx_median)

print(cytokine_info)

# 5. Baseline tijdstip selecteren (Flu Year 1 Day 0) en koppelen
meta_baseline <- meta %>%
  filter(sample.visitName == "Flu Year 1 Day 0") %>%
  select(
    sample_kit_id,
    subject_id = subject.subjectGuid,
    age_group = subject.ageGroup,
    age = sample.subjectAgeAtDraw,
    sex = subject.biologicalSex,
    cmv_status,
    plate_id = olink_plate_id
  ) %>%
  mutate(
    age_group = factor(age_group, levels = c("Young Adult", "Older Adult")),
    cmv_status = factor(cmv_status, levels = c("Negative", "Positive")),
    sex = factor(sex)
  )

print(table(meta_baseline$age_group, meta_baseline$cmv_status))

# Einddataset met metadata + geselecteerde pro-inflammatoire cytokines
df_cytokines <- inner_join(
  meta_baseline,
  npx_raw %>% select(sample_kit_id, all_of(cytokine_info$protein)),
  by = "sample_kit_id"
)

# Eindresultaat tonen in Console en tabelvenster
cat("Einddataset:", nrow(df_cytokines), "samples en", ncol(df_cytokines), "kolommen\n")
print(head(df_cytokines[, 1:12]))
View(df_cytokines)

# 6. QC-plot: verdeling van % onder detectielimiet (LOD)
p_lod <- ggplot(annot, aes(x = pct_below_lod)) +
  geom_histogram(binwidth = 5, fill = "steelblue", color = "white") +
  geom_vline(xintercept = 50, linetype = "dashed", color = "red", linewidth = 0.8) +
  labs(
    title = "Verdeling metingen onder detectielimiet (LOD)",
    x = "Percentage samples onder LOD (%)",
    y = "Aantal eiwitten"
  ) +
  theme_minimal()

print(p_lod)

# 7. Boxplots per pro-inflammatoire cytokine op Flu Year 1 Day 0
df_long <- df_cytokines %>%
  pivot_longer(
    cols = all_of(cytokine_info$protein),
    names_to = "eiwit",
    values_to = "npx"
  )

p_cytokines <- ggplot(df_long, aes(x = age_group, y = npx, fill = cmv_status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.15), size = 1.2, alpha = 0.5) +
  facet_wrap(~ eiwit, scales = "free_y", ncol = 3) +
  labs(
    title = "Pro-inflammatoire cytokines op Flu Year 1 Day 0 (n = 92)",
    x = "Leeftijdsgroep",
    y = "NPX (log2-schaal)",
    fill = "CMV status"
  ) +
  theme_minimal()

print(p_cytokines)

# 8. Interactiemodel (voorbeeld met TNF_OID20473, gecorrigeerd voor geslacht)
model_tnf <- lm(TNF_OID20473 ~ age_group * cmv_status + sex, data = df_cytokines)
print(summary(model_tnf))

# 9. Plots en gefilterde eindtabel opslaan
ggsave("qc_lod_verdeling.png", plot = p_lod, width = 7, height = 5, dpi = 300)
ggsave("cytokines_baseline_y1d0.png", plot = p_cytokines, width = 10, height = 8.5, dpi = 300)
write_csv(df_cytokines, "cytokines_gefilterd_y1d0.csv")
