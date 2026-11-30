# Part 1: Preprocessing of the sample metadata

# Folder with the data (forward slashes are needed in R on Windows)
data_dir <- "C:/Users/Thurstan/Documents/UGent/Master 1/LSABD/project/Project-LSABD-Proteomics-Olink-age/LSABD-Project-olink-age/proteins-thurstan/Data_Proteins"
out_dir  <- file.path(dirname(data_dir), "Output_metadata_preprocessing")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

metadata <- read.csv(file.path(data_dir, "sample_metadata.csv"), na.strings = c("", "NA"))
# (or: metadata <- read.csv(file.choose(), na.strings = c("", "NA")))
dim(metadata)   # 867 samples, 76 variables

# Step 1: Check that the table is consistent
#
# Before changing anything we test the rules the data should follow. A failed check means a
# data-entry or merge error that would corrupt every later analysis.
# Every line should give TRUE (or FALSE for the duplicate checks).
#
any(duplicated(metadata$sample_kit_id))                                            # FALSE: IDs unique
any(duplicated(metadata[, c("subject.subjectGuid", "sample.visitName")]))          # FALSE: one sample per person per visit
all(metadata$subject_guid == metadata$subject.subjectGuid)                         # TRUE: subject_guid is a copy
all(metadata$sample.subjectAgeAtDraw ==
      metadata$sample.drawYear - metadata$subject.birthYear)                       # TRUE: age = draw year - birth year
# sex, age group and CMV should be the same at every visit of one person
sapply(c("subject.ageGroup", "subject.biologicalSex", "cmv_status"), function(v)
  all(tapply(metadata[[v]], metadata$subject.subjectGuid, function(x) length(unique(x))) == 1))   # all TRUE
# where CMV serology was measured it should agree with cmv_status (checked now, because
# step 3 removes the serology columns)
has_ser <- !is.na(metadata$cmv.igg_serology_interpretation)
all(metadata$cmv.igg_serology_interpretation[has_ser] == metadata$cmv_status[has_ser])   # TRUE (92 samples)

# Step 2: What type is each variable, and where are the values missing?
#
# The type decides which summaries are valid. Variables with very few distinct values are
# "coarse" (for example hemoglobin is recorded as whole numbers) and are poor continuous variables.
#
n_unique <- sapply(metadata, function(x) length(unique(na.omit(x))))
coarse   <- names(n_unique)[sapply(metadata, is.numeric) & n_unique <= 12]
n_unique[coarse]    # chem.protein (4), bc.red_blood_cell_count (5), bc.hemoglobin (9), ...
# Missings per variable and per visit: the pattern tells why values are missing.
# Here it is mostly "test only done at some visits" (by design), not random holes.
pct_missing <- round(colMeans(is.na(metadata)) * 100, 1)
sort(pct_missing[pct_missing > 0], decreasing = TRUE)
visit_n <- as.vector(table(metadata$sample.visitName))
round(100 * rowsum(is.na(metadata[, c("am.bmi", "chem.protein", "cmv.igg_serology",
                                      "infl.anti_ccp3", "chem.egfr_aa", "lip.cholesterol_ldl")]) * 1,
                   metadata$sample.visitName) / visit_n)       # % missing per visit

# Step 3: Remove variables that are mostly empty
#
# CMV serology, anti-CCP, rheumatoid factor and eGFR are missing in 83 to 89% of the samples,
# because these tests were only done at some visits. chem.protein is missing in 29%. We remove
# them. For CMV we use cmv_status, which is complete.
#
remove_vars <- c("cmv.igg_serology", "cmv.igg_serology_interpretation",
                 "infl.anti_ccp3", "infl.anti_ccp31",
                 "infl.rf_iga_interpretation", "infl.rf_iga_result",
                 "infl.rf_igm_interpretation", "infl.rf_igm_result",
                 "chem.egfr_aa", "chem.egfr_non_aa",
                 "chem.protein")
round(colMeans(is.na(metadata[, remove_vars])) * 100)   # % missing
metadata <- metadata[, !(colnames(metadata) %in% remove_vars)]
ncol(metadata)   # 76 - 11 = 65 variables

# Step 4: Weight or BMI of 0 is impossible
#
# Nobody weighs 0 kg, so these values are errors. We change them into NA (missing).
#
sum(metadata$am.weight == 0, na.rm = TRUE)   # 6 samples with weight 0
sum(metadata$am.bmi == 0,    na.rm = TRUE)   # 2 samples with BMI 0
metadata$am.weight[metadata$am.weight == 0] <- NA
metadata$am.bmi[metadata$am.bmi == 0]       <- NA

# Step 5: Fill in missing height from another visit of the same person
#
# An adult's height does not change between visits. So if height is missing at one visit, we
# use the median height of that same person from their other visits.
# ave() calculates something per group (here: the median height per person) and gives the
# result back for every row.
#
sum(is.na(metadata$am.height))   # missing height before
person_height <- ave(metadata$am.height, metadata$subject.subjectGuid,
                     FUN = function(h) median(h, na.rm = TRUE))
missing_height <- is.na(metadata$am.height)
metadata$am.height[missing_height] <- person_height[missing_height]
# people who never had their height measured get NaN; we make that NA
metadata$am.height[is.nan(metadata$am.height)] <- NA
sum(is.na(metadata$am.height))   # missing height after (29, from 8 people)

# Step 6: Calculate the missing BMI 
#
# BMI = weight (kg) / height (m)^2. Height is in cm, so we divide by 100 first.
# We remember which BMIs were calculated, so later analyses can leave them out.
#
sum(is.na(metadata$am.bmi))      # missing BMI before
missing_bmi <- is.na(metadata$am.bmi)
metadata$am.bmi[missing_bmi] <- metadata$am.weight[missing_bmi] /
  (metadata$am.height[missing_bmi] / 100)^2
metadata$bmi.calculated <- missing_bmi & !is.na(metadata$am.bmi)   # flag
sum(is.na(metadata$am.bmi))      # missing BMI after
# The BMI that is still missing belongs to samples where weight is missing, or to people whose
# height was never measured. The 10 samples without routine lab values are left as they are.

# Step 7: One impossible creatinine value
#
# A value that is far above the same person's own other visits is most likely an error.
# We use the rule: above 2 and more than 3 times that person's median. It catches one value:
# 3.73 for a person whose other visits are about 0.8. One value this extreme would dominate any
# mean or correlation, so we set it to NA. Values that repeat at every visit are not touched
# (see step 12).
#
donor_med <- ave(metadata$chem.creatinine, metadata$subject.subjectGuid,
                 FUN = function(x) median(x, na.rm = TRUE))
spike <- which(metadata$chem.creatinine > 2 & metadata$chem.creatinine > 3 * donor_med)
metadata[spike, c("sample_kit_id", "subject.subjectGuid", "sample.visitName", "chem.creatinine")]
metadata$chem.creatinine[spike] <- NA

# Step 8: Values at the limit of the assay (censored values)
#
# hs-CRP at 0.3 (lowest) or 10 (highest) and ESR at 2 (lowest) mean "below / above what the
# test can measure", not an exact number. We keep the values but add a column that marks them,
# so later analyses can use ranks or categories instead of treating them as exact.
#
metadata$crp.censored <- ifelse(is.na(metadata$infl.hs_crp), NA,
                                ifelse(metadata$infl.hs_crp <= 0.3, "below limit",
                                       ifelse(metadata$infl.hs_crp >= 10, "above limit", "measured")))
metadata$esr.censored <- ifelse(is.na(metadata$infl.esr), NA,
                                ifelse(metadata$infl.esr <= 2, "below limit", "measured"))
table(metadata$crp.censored, useNA = "ifany")   # 208 below, 13 above
table(metadata$esr.censored, useNA = "ifany")   # 542 below

# Step 9: Remove columns that are exact copies of others
#
# Some columns carry no new information and cause perfect collinearity in models:
# - the 5 cell percentages sum to 100, and cell counts = percentage x WBC
# - non-HDL cholesterol = total - HDL, and the HDL ratio = total / HDL
# - subject_guid and cohort.cohortGuid repeat the person ID and the age group
# First we check that this is really true:
#
max(abs(metadata$lip.cholesterol_total - metadata$lip.cholesterol_hdl -
          metadata$lip.cholesterol_non_hdl), na.rm = TRUE)                       # 0
expected_neut <- metadata$bc.perc_neutrophils / 100 * metadata$bc.wbc * 1000
max(abs(metadata$bc.neutrophil_count - expected_neut) / expected_neut, na.rm = TRUE)   # about 0.001
redundant <- c(grep("^bc.perc_", names(metadata), value = TRUE),
               "lip.cholesterol_non_hdl", "lip.chlesterol_hdl_ratio",
               "subject_guid", "cohort.cohortGuid")
metadata <- metadata[, !(colnames(metadata) %in% redundant)]
ncol(metadata)

# Step 10: Make clear design variables
#
# Short factors with a fixed order make tables, plots and models behave. "Baseline" is the
# one sample per person taken before any vaccination (Flu Year 1 Day 0): the cleanest slice
# for comparing age groups. The original columns are kept.
#
metadata$age_group <- factor(ifelse(metadata$subject.ageGroup == "Young Adult", "Young", "Older"),
                             levels = c("Young", "Older"))
metadata$sex   <- factor(metadata$subject.biologicalSex)
metadata$cmv   <- factor(metadata$cmv_status)
metadata$batch <- factor(metadata$olink_batch_id,
                         levels = c("20201752", "20211036", "20211037", "20212223", "Q-02017", "Q-04064"))
metadata$plate <- factor(metadata$olink_plate_id)
visit_levels <- c("Flu Year 1 Day 0", "Flu Year 1 Day 7", "Flu Year 1 Day 90", "Flu Year 1 Stand-Alone",
                  "Flu Year 2 Day 0", "Flu Year 2 Day 7", "Flu Year 2 Day 90", "Flu Year 2 Stand-Alone",
                  "Flu Year 3 Stand-Alone", "Immune Variation Day 0", "Immune Variation Day 7",
                  "Immune Variation Day 90")
metadata$visit <- factor(metadata$sample.visitName, levels = visit_levels, ordered = TRUE)
metadata$series <- ifelse(grepl("^Immune", metadata$sample.visitName), "Immune Variation",
                          ifelse(grepl("Stand-Alone", metadata$sample.visitName), "Stand-alone", "Flu series"))
metadata$is_baseline <- metadata$sample.visitName == "Flu Year 1 Day 0"
sum(is.na(metadata$visit))   # 0: every visit name was recognised
table(metadata$is_baseline)  # 92 baseline samples

# Step 11: Log-transform skewed lab variables
#
# Many labs are right-skewed (a few very high values: ALT, creatinine, CRP, triglycerides).
# Methods based on variance or distance (PCA, clustering, linear models) are then dominated by
# those tails. log1p(x) = log(1 + x) compresses them and keeps zeros valid. We add new columns
# (".log") and keep the originals. Z-scoring is not stored: it depends on which samples go into
# an analysis, so we do it at analysis time (step 13).
#
labs <- names(metadata)[grepl("^(chem|bc|lip|infl)\\.", names(metadata)) & sapply(metadata, is.numeric)]
labs <- c(labs, "am.bmi")
skew <- function(x) { x <- x[!is.na(x)]; mean((x - mean(x))^3) / sd(x)^3 }
sk <- sapply(metadata[, labs], skew)
mn <- sapply(metadata[, labs], min, na.rm = TRUE)
to_log <- names(sk)[sk > 1 & mn >= 0]
round(sort(sk, decreasing = TRUE), 2)
to_log
for (v in to_log) metadata[[paste0(v, ".log")]] <- log1p(metadata[[v]])
png(file.path(out_dir, "fig_log_transform.png"), width = 1400, height = 500)
top <- names(sort(sk[to_log], decreasing = TRUE))[1:4]
par(mfrow = c(2, 4))
for (v in top) hist(metadata[[v]], main = paste(v, "(raw)"), xlab = "", col = "firebrick")
for (v in top) hist(metadata[[paste0(v, ".log")]], main = paste(v, "(log1p)"), xlab = "", col = "steelblue")
dev.off()

# Step 12: Flag outliers, but do not delete them
#
# An extreme value can be an error or real biology. We flag values far from the typical value,
# using the median and MAD (not mean and SD, because outliers inflate the SD and hide themselves).
# This is done within sex, because many labs (hemoglobin, creatinine) differ by sex.
# Rule: robust z-score above 4 in absolute value.
# A flag is "persistent" if it occurs in at least half of that person's visits (and the person has
# at least 3): that is a real trait of the person, so we keep it. Otherwise it is "isolated":
# a possible error or a transient event.
#
robust_z <- function(x) (x - median(x, na.rm = TRUE)) / (1.4826 * mad(x, constant = 1, na.rm = TRUE) + 1e-9)
metadata$n.outlier.flags <- 0
metadata$n.persistent.flags <- 0
flag_list <- list()
for (v in labs) {
  z    <- ave(metadata[[v]], metadata$subject.biologicalSex, FUN = robust_z)
  flag <- !is.na(z) & abs(z) > 4
  n_obs <- ave(as.numeric(!is.na(metadata[[v]])), metadata$subject.subjectGuid, FUN = sum)
  n_out <- ave(as.numeric(flag), metadata$subject.subjectGuid, FUN = sum)
  persistent <- flag & n_obs >= 3 & (n_out / n_obs) >= 0.5
  metadata$n.outlier.flags    <- metadata$n.outlier.flags + flag
  metadata$n.persistent.flags <- metadata$n.persistent.flags + persistent
  if (any(flag)) flag_list[[v]] <- data.frame(sample_kit_id = metadata$sample_kit_id[flag],
                                              subject = metadata$subject.subjectGuid[flag],
                                              variable = v, value = metadata[[v]][flag], robust_z = z[flag],
                                              type = ifelse(persistent[flag], "persistent", "isolated"))
}
outliers <- do.call(rbind, flag_list)
table(outliers$type)        # about two thirds persistent
# which people/variables are flagged most often? (expect e.g. low MCV/high RDW in one person,
# BMI over 40 in two people, high triglycerides in one person)
head(sort(table(paste(outliers$subject, outliers$variable, outliers$type)), decreasing = TRUE), 10)
write.csv(outliers, file.path(out_dir, "outlier_values.csv"), row.names = FALSE)

# Step 13: Do the samples cluster by biology or by a technical factor?
#
# PCA finds the main directions of variation between samples in the lab values. For each of the
# first 4 directions we ask how much of it each factor explains (adjusted R-squared, 0 to 1).
# Biology = person, sex, age group, CMV. Technical = Olink batch, plate, draw year.
# We use the log versions of skewed labs and scale each variable (prcomp scale. = TRUE), so no
# variable dominates because of its units. Only samples without missing values are used.
#
use <- c(setdiff(labs, to_log), paste0(to_log, ".log"))
cc  <- complete.cases(metadata[, use])
sum(cc)     # about 830 of 867 samples
pca <- prcomp(metadata[cc, use], center = TRUE, scale. = TRUE)
round(100 * pca$sdev[1:6]^2 / sum(pca$sdev^2), 1)     # % variance of the first 6 PCs

adj_r2 <- function(y, g) {
  g <- factor(g); n <- length(y); k <- nlevels(g)
  r2 <- summary(lm(y ~ g))$r.squared
  max(0, 1 - (1 - r2) * (n - 1) / (n - k))
}
factors <- c("subject.subjectGuid", "subject.biologicalSex", "subject.ageGroup", "cmv_status",
             "olink_batch_id", "olink_plate_id", "sample.drawYear", "sample.visitName")
r2 <- sapply(1:4, function(i) sapply(factors, function(f) adj_r2(pca$x[, i], metadata[cc, f])))
colnames(r2) <- paste0("PC", 1:4)
round(r2, 2)   # expect: person high (about 0.7-0.85), sex moderate, age group small, batch about 0

# Is the design itself confounded with batch? Cramer's V: 0 = unrelated, 1 = perfectly linked.
cramers_v <- function(a, b) {
  t <- table(a, b)
  chi <- as.numeric(suppressWarnings(chisq.test(t, correct = FALSE)$statistic))
  sqrt(chi / (sum(t) * (min(dim(t)) - 1)))
}
round(c(batch_vs_agegroup = cramers_v(metadata$batch, metadata$age_group),
        batch_vs_sex      = cramers_v(metadata$batch, metadata$sex),
        batch_vs_cmv      = cramers_v(metadata$batch, metadata$cmv),
        batch_vs_drawyear = cramers_v(metadata$batch, metadata$sample.drawYear)), 2)

png(file.path(out_dir, "fig_pca_labs.png"), width = 1500, height = 500)
par(mfrow = c(1, 3))
plot(pca$x[, 1], pca$x[, 2], pch = 19, cex = 0.6, xlab = "PC1", ylab = "PC2", main = "colour = sex",
     col = c("hotpink", "steelblue")[as.integer(metadata$sex[cc])])
plot(pca$x[, 1], pca$x[, 2], pch = 19, cex = 0.6, xlab = "PC1", ylab = "PC2", main = "colour = age group",
     col = c("#2a9d8f", "#c98a2b")[as.integer(metadata$age_group[cc])])
plot(pca$x[, 1], pca$x[, 2], pch = 19, cex = 0.6, xlab = "PC1", ylab = "PC2", main = "colour = Olink batch",
     col = rainbow(6)[as.integer(metadata$batch[cc])])
dev.off()

# Step 14: Save the cleaned metadata   
#
# Same 867 samples; more columns than the short version (flags, design variables, log columns).
#
stopifnot(nrow(metadata) == 867, !any(duplicated(metadata$sample_kit_id)))
write.csv(metadata, file.path(out_dir, "sample_metadata_clean.csv"), row.names = FALSE)
dim(metadata)
View(metadata)

