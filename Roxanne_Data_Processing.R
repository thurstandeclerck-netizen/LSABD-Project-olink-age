
> library(tidyverse)
── Attaching core tidyverse packages
✔ dplyr     1.2.1     ✔ readr     2.2.0
✔ forcats   1.0.1     ✔ stringr   1.6.0
✔ ggplot2   4.0.4     ✔ tibble    3.3.1
✔ lubridate 1.9.5     ✔ tidyr     1.3.2
✔ purrr     1.2.2     
── Conflicts ───────────────────────
✖ dplyr::filter() masks stats::filter()
✖ dplyr::lag()    masks stats::lag()
ℹ Use the conflicted package to force all conflicts to become errors
> 
  > # 1. Data manueel inladen
  > annot <- read_csv(file.choose())   # Kies protein_annotation.csv
Rows: 1481 Columns: 12              00.55MB/s, eta:  0s
── Column specification ────────────
Delimiter: ","
chr (6): protein, assay, olink_i...
dbl (5): npx_median, lod_median,...
lgl (1): duplicate_olink_id

ℹ Use `spec()` to retrieve the full column specification for this data.
ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.
> npx_raw <- read_csv(file.choose()) # Kies proteins_npx_raw.csv
Rows: 867 Columns: 1482             .16MB/s, eta:  0s
── Column specification ────────────
Delimiter: ","
chr    (1): sample_kit_id
dbl (1481): AARSD1, ABHD14B, ABL...

ℹ Use `spec()` to retrieve the full column specification for this data.
ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.
> meta <- read_csv(file.choose())    # Kies sample_metadata.csv
Rows: 867 Columns: 76               GB/s, eta:  0s
── Column specification ────────────
Delimiter: ","
chr (16): sample_kit_id, subject...
dbl (60): sample.subjectAgeAtDra...

ℹ Use `spec()` to retrieve the full column specification for this data.
ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.
> 
  > # Controle of sample volgorde overeenkomt
  > identical(npx_raw$sample_kit_id, meta$sample_kit_id)
[1] TRUE
> 
  > # 2. Kwaliteitscontrole en filtering op eiwitniveau
  > # Stap 2a: Dubbele Olink IDs (hernoemde genen) verwijderen
  > annot_clean <- annot %>%
  +     filter(!duplicate_olink_id) %>%
  +     # Stap 2b: Controle-assays die op meerdere panels staan ontdubbelen (voorkeur voor Inflammation panel)
  +     mutate(inflam_prio = ifelse(panel == "Inflammation", 1, 0)) %>%
  +     arrange(assay, desc(inflam_prio), pct_below_lod) %>%
  +     distinct(assay, .keep_all = TRUE) %>%
  +     # Stap 2c: Eiwitten met >20% ontbrekende waarden en >50% metingen onder detectielimiet (LOD) wegfilteren
  +     filter(pct_missing <= 20, pct_below_lod <= 50) %>%
  +     select(-inflam_prio)
> 
  > # Overzicht van behouden aantallen
  > nrow(annot)       # Start: 1481
[1] 1481
> nrow(annot_clean) # Na QC filtering: 1305
[1] 1305
> 
  > # 3. Selectie van pro-inflammatoire cytokines
  > gekozen_cytokines <- c(
    +     "TNF_OID20473",   # TNF-alpha
    +     "IL1B",           # IL-1beta
    +     "IL6_OID20563",   # IL-6
    +     "IFNG",           # IFN-gamma
    +     "CXCL8_OID20631", # IL-8
    +     "IL17A",          # IL-17A
    +     "IL12B",          # IL-12
    +     "IL18",           # IL-18
    +     "CCL2"            # CCL2 (MCP-1)
    + )
> 
  > cytokine_info <- annot_clean %>%
  +     filter(protein %in% gekozen_cytokines) %>%
  +     select(protein, assay, panel, pct_below_lod, pct_missing, npx_median)
> 
  > print(cytokine_info)
# A tibble: 9 × 6
protein  assay panel pct_below_lod
<chr>    <chr> <chr>         <dbl>
  1 CCL2     CCL2  Neur…           0  
2 CXCL8_O… CXCL8 Infl…           0  
3 IFNG     IFNG  Infl…          10.4
4 IL12B    IL12B Infl…           0  
5 IL17A    IL17A Infl…          40  
6 IL18     IL18  Infl…           0  
7 IL1B     IL1B  Infl…          37.9
8 IL6_OID… IL6   Infl…           6.1
9 TNF_OID… TNF   Infl…           3.5
# ℹ 2 more variables:
#   pct_missing <dbl>,
#   npx_median <dbl>
> 
  > # 4. Baseline tijdstip selecteren (Flu Year 1 Day 0) en koppelen
  > meta_baseline <- meta %>%
  +     filter(sample.visitName == "Flu Year 1 Day 0") %>%
  +     select(
    +         sample_kit_id,
    +         subject_id = subject.subjectGuid,
    +         age_group = subject.ageGroup,
    +         age = sample.subjectAgeAtDraw,
    +         sex = subject.biologicalSex,
    +         cmv_status,
    +         plate_id = olink_plate_id
    +     ) %>%
  +     mutate(
    +         age_group = factor(age_group, levels = c("Young Adult", "Older Adult")),
    +         cmv_status = factor(cmv_status, levels = c("Negative", "Positive")),
    +         sex = factor(sex)
    +     )
> 
  > table(meta_baseline$age_group, meta_baseline$cmv_status)

Negative Positive
Young Adult       29       18
Older Adult       21       24
> 
  > # Dataset met alle 1305 schone eiwitten (voor eventuele bredere analyses)
  > df_all_proteins <- inner_join(
    +     meta_baseline,
    +     npx_raw %>% select(sample_kit_id, all_of(annot_clean$protein)),
    +     by = "sample_kit_id"
    + )
> 
  > # Dataset met enkel de geselecteerde pro-inflammatoire cytokines
  > df_cytokines <- inner_join(
    +     meta_baseline,
    +     npx_raw %>% select(sample_kit_id, all_of(cytokine_info$protein)),
    +     by = "sample_kit_id"
    + )
> 
  > head(df_cytokines)
# A tibble: 6 × 16
sample_kit_id subject_id age_group
<chr>         <chr>      <fct>    
  1 KT00001       BR1001     Young Ad…
2 KT00002       BR1002     Young Ad…
3 KT00003       BR1003     Young Ad…
4 KT00004       BR1004     Young Ad…
5 KT00006       BR1005     Young Ad…
6 KT00010       BR1006     Young Ad…
# ℹ 13 more variables: age <dbl>,
#   sex <fct>, cmv_status <fct>,
#   plate_id <chr>, CCL2 <dbl>,
#   CXCL8_OID20631 <dbl>,
#   IFNG <dbl>, IL12B <dbl>,
#   IL17A <dbl>, IL18 <dbl>,
#   IL1B <dbl>, …
> 
  > # 5. QC-plot: verdeling van % onder detectielimiet (LOD)
  > p_lod <- ggplot(annot, aes(x = pct_below_lod)) +
  +     geom_histogram(binwidth = 5, fill = "steelblue", color = "white") +
  +     geom_vline(xintercept = 50, linetype = "dashed", color = "red", linewidth = 0.8) +
  +     labs(
    +         title = "Verdeling metingen onder detectielimiet (LOD)",
    +         x = "Percentage samples onder LOD (%)",
    +         y = "Aantal eiwitten"
    +     ) +
  +     theme_minimal()
> 
  > print(p_lod)
> 
  > # 6. Boxplots per pro-inflammatoire cytokine op Flu Year 1 Day 0
  > df_long <- df_cytokines %>%
  +     pivot_longer(
    +         cols = all_of(cytokine_info$protein),
    +         names_to = "eiwit",
    +         values_to = "npx"
    +     )
> 
  > p_cytokines <- ggplot(df_long, aes(x = age_group, y = npx, fill = cmv_status)) +
  +     geom_boxplot(outlier.shape = NA, alpha = 0.75) +
  +     geom_jitter(position = position_jitterdodge(jitter.width = 0.15), size = 1.2, alpha = 0.5) +
  +     facet_wrap(~ eiwit, scales = "free_y", ncol = 3) +
  +     labs(
    +         title = "Pro-inflammatoire cytokines op Flu Year 1 Day 0 (n = 92)",
    +         x = "Leeftijdsgroep",
    +         y = "NPX (log2-schaal)",
    +         fill = "CMV status"
    +     ) +
  +     theme_minimal()
> 
  > print(p_cytokines)
> 
  > # 7. Statistisch interactiemodel (voorbeeld met TNF_OID20473, gecorrigeerd voor geslacht)
  > model_tnf <- lm(TNF_OID20473 ~ age_group * cmv_status + sex, data = df_cytokines)
> summary(model_tnf)

Call:
  lm(formula = TNF_OID20473 ~ age_group * cmv_status + sex, data = df_cytokines)

Residuals:
  Min      1Q  Median      3Q 
-1.1585 -0.2319 -0.0084  0.1694 
Max 
1.9580 

Coefficients:
  Estimate
(Intercept)                              0.34933
age_groupOlder Adult                    -0.11253
cmv_statusPositive                      -0.13137
sexMale                                  0.16743
age_groupOlder Adult:cmv_statusPositive  0.50848
Std. Error
(Intercept)                                0.08817
age_groupOlder Adult                       0.12373
cmv_statusPositive                         0.12893
sexMale                                    0.09142
age_groupOlder Adult:cmv_statusPositive    0.18402
t value
(Intercept)                               3.962
age_groupOlder Adult                     -0.910
cmv_statusPositive                       -1.019
sexMale                                   1.832
age_groupOlder Adult:cmv_statusPositive   2.763
Pr(>|t|)
(Intercept)                             0.000152
age_groupOlder Adult                    0.365597
cmv_statusPositive                      0.311065
sexMale                                 0.070439
age_groupOlder Adult:cmv_statusPositive 0.006985

(Intercept)                             ***
  age_groupOlder Adult                       
cmv_statusPositive                         
sexMale                                 .  
age_groupOlder Adult:cmv_statusPositive ** 
  ---
  Signif. codes:  
  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’
0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 0.4289 on 87 degrees of freedom
Multiple R-squared:  0.1344,	Adjusted R-squared:  0.09455 
F-statistic: 3.376 on 4 and 87 DF,  p-value: 0.01287

> 
  > # 8. Bestanden en plots opslaan
  > ggsave("qc_lod_verdeling.png", plot = p_lod, width = 7, height = 5, dpi = 300)
> ggsave("cytokines_baseline_y1d0.png", plot = p_cytokines, width = 10, height = 8.5, dpi = 300)
> write_csv(df_cytokines, "cytokines_gefilterd_y1d0.csv")

> # Open de eindtabel als apart tabblad in RStudio
  > View(df_cytokines)
> 
  > # Print een compacte samenvatting van het eindresultaat in de Console
  > cat("Einddataset: ", nrow(df_cytokines), "samples (rijen) en", ncol(df_cytokines), "variabelen (kolommen)\n")
Einddataset:  92 samples (rijen) en 16 variabelen (kolommen)
