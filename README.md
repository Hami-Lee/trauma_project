# CTQ Trauma Profile Analysis

This R analysis examines childhood abuse and neglect in a clinical sample of 195 participants. It describes how Childhood Trauma Questionnaire (CTQ) scores vary by major depressive disorder (MDD) status and uses the five CTQ subscales to define four descriptive profiles.

## Analysis overview

1. Summarise the distribution of CTQ total and subscale scores and count participants at each score.
2. Count participants scoring below 52 or at least 52 on the CTQ by MDD status. Repeat the comparison for three groups including controls, participants with MDD alone and participants with both MDD and post-traumatic stress disorder (PTSD).
3. Examine the five CTQ subscales using principal component analysis (PCA).
4. Calculate separate abuse and neglect composite scores and standardise each as a z-score.
5. Define four profiles by comparing each participant’s two scores with the corresponding sample means (`z = 0`).
6. Plot the distribution of the four profiles and report participant counts by MDD status.

> **Data privacy.** The raw clinical data (`SNP_CTQ_score.csv`), personally identifiable information and R session files (`.RData` and `.Rhistory`) are excluded from this repository.

## 1. Set up the R environment

```r
required_packages <- c(
  "tidyverse",
  "janitor",
  "writexl",
  "factoextra",
  "psych",
  "mclust"
)

packages_to_install <- setdiff(required_packages, rownames(installed.packages()))

if (length(packages_to_install) > 0) {
  install.packages(packages_to_install)
}

invisible(
  lapply(required_packages, library, character.only = TRUE)
)
```

The code uses `dplyr::count()` explicitly because other packages, including `plyr`, can mask `count()`.

## 2. Import the CSV file and clean the column names

If a CSV file containing Korean text triggers an `invalid multibyte string` error, specify the file encoding when reading it. CSV files saved in Excel on Korean-language Windows systems often use `CP949`. For a UTF-8 file, change the encoding below to `UTF-8`.

```r
input_file <- "SNP_CTQ_score.csv"

dat <- readr::read_csv(
  input_file,
  locale = readr::locale(encoding = "CP949"),
  name_repair = "minimal",
  show_col_types = FALSE
) %>%
  janitor::clean_names()

names(dat)
```

The following check verifies that all required columns are present after cleaning the names.

```r
ctq_vars <- c(
  "ctq_total",
  "ctq_emotional_abuse",
  "ctq_physical_abuse",
  "ctq_sexual_abuse",
  "ctq_emotional_neglect",
  "ctq_physical_neglect"
)

subscale_vars <- c(
  "ctq_emotional_abuse",
  "ctq_physical_abuse",
  "ctq_sexual_abuse",
  "ctq_emotional_neglect",
  "ctq_physical_neglect"
)

required_vars <- c("mdd_c", "mdd_c_ptsd", "sex", "age", ctq_vars)
missing_vars <- setdiff(required_vars, names(dat))

if (length(missing_vars) > 0) {
  stop("Missing variables: ", paste(missing_vars, collapse = ", "))
}
```

Parse the numeric variables and assign labels to the two MDD groups.

```r
dat <- dat %>%
  mutate(
    analysis_id = dplyr::row_number(),
    across(
      all_of(c("mdd_c", "mdd_c_ptsd", "age", ctq_vars)),
      ~ readr::parse_number(as.character(.x))
    ),
    mdd_group = factor(
      mdd_c,
      levels = c(0, 1),
      labels = c("Control", "MDD")
    )
  )
```

## 3. Check missing values and define the analysis sample

The full dataset retains all 195 participants. One participant had incomplete CTQ data, leaving 194 participants for analyses that require the CTQ total and all five subscale scores.

```r
ctq_missing_summary <- dat %>%
  summarise(
    total_n = dplyr::n(),
    complete_ctq_n = sum(complete.cases(pick(all_of(ctq_vars)))),
    incomplete_ctq_n = sum(!complete.cases(pick(all_of(ctq_vars))))
  )

ctq_complete <- dat %>%
  tidyr::drop_na(all_of(ctq_vars))

ctq_missing_summary
dplyr::count(ctq_complete, mdd_group, name = "n")
```

## 4. Reshape the data to long format and calculate descriptive statistics

```r
ctq_label_map <- c(
  ctq_total = "CTQ total",
  ctq_emotional_abuse = "Emotional abuse",
  ctq_physical_abuse = "Physical abuse",
  ctq_sexual_abuse = "Sexual abuse",
  ctq_emotional_neglect = "Emotional neglect",
  ctq_physical_neglect = "Physical neglect"
)

ctq_long <- dat %>%
  select(analysis_id, mdd_group, all_of(ctq_vars)) %>%
  pivot_longer(
    cols = all_of(ctq_vars),
    names_to = "variable",
    values_to = "score"
  ) %>%
  mutate(
    label = unname(ctq_label_map[variable]),
    label = factor(label, levels = unname(ctq_label_map))
  )

ctq_summary <- ctq_long %>%
  group_by(label, mdd_group) %>%
  summarise(
    n_available = sum(!is.na(score)),
    n_missing = sum(is.na(score)),
    mean = mean(score, na.rm = TRUE),
    sd = sd(score, na.rm = TRUE),
    median = median(score, na.rm = TRUE),
    iqr = IQR(score, na.rm = TRUE),
    minimum = min(score, na.rm = TRUE),
    maximum = max(score, na.rm = TRUE),
    .groups = "drop"
  )

ctq_summary
```

## 5. Participant counts for each subscale score

### 5.1 Full sample

```r
subscale_long <- ctq_long %>%
  filter(variable != "ctq_total", !is.na(score)) %>%
  mutate(label = droplevels(label))

subscale_score_n <- subscale_long %>%
  dplyr::count(label, score, name = "n") %>%
  tidyr::complete(
    label,
    score = 5:25,
    fill = list(n = 0)
  ) %>%
  arrange(label, score)

subscale_score_n_wide <- subscale_score_n %>%
  pivot_wider(
    names_from = label,
    values_from = n,
    values_fill = 0
  ) %>%
  janitor::adorn_totals(where = "row", name = "Total")

subscale_score_n_wide
```

### 5.2 Counts by MDD status

```r
subscale_score_n_by_mdd <- subscale_long %>%
  filter(!is.na(mdd_group)) %>%
  dplyr::count(label, mdd_group, score, name = "n") %>%
  tidyr::complete(
    label,
    mdd_group,
    score = 5:25,
    fill = list(n = 0)
  ) %>%
  arrange(label, mdd_group, score)

subscale_score_n_by_mdd_wide_core <- subscale_score_n_by_mdd %>%
  pivot_wider(
    names_from = label,
    values_from = n,
    values_fill = 0
  ) %>%
  mutate(score = as.character(score))

subscale_score_n_by_mdd_totals <- subscale_score_n_by_mdd_wide_core %>%
  group_by(mdd_group) %>%
  summarise(
    across(-score, sum),
    .groups = "drop"
  ) %>%
  mutate(score = "Total", .after = mdd_group)

subscale_score_n_by_mdd_wide <- bind_rows(
  subscale_score_n_by_mdd_wide_core,
  subscale_score_n_by_mdd_totals
) %>%
  mutate(
    score = factor(score, levels = c(as.character(5:25), "Total"))
  ) %>%
  arrange(mdd_group, score) %>%
  mutate(score = as.character(score))

subscale_score_n_by_mdd_wide
```

### 5.3 Export the tables to Excel

```r
writexl::write_xlsx(
  subscale_score_n_wide,
  "CTQ_subscale_score_N.xlsx"
)

writexl::write_xlsx(
  subscale_score_n_by_mdd_wide,
  "CTQ_subscale_score_N_by_MDD.xlsx"
)
```

## 6. CTQ score distributions

### 6.1 Total scores by MDD status with a reference line at 52

```r
p_ctq_total_distribution <- ggplot(
  dat %>% filter(!is.na(ctq_total), !is.na(mdd_group)),
  aes(x = ctq_total)
) +
  geom_histogram(
    aes(y = after_stat(density)),
    binwidth = 3,
    fill = "#5B8DB8",
    colour = "white",
    alpha = 0.70
  ) +
  geom_density(colour = "#C43C39", linewidth = 1) +
  geom_vline(
    xintercept = 52,
    linetype = "dashed",
    linewidth = 0.7
  ) +
  facet_wrap(~ mdd_group, ncol = 1) +
  labs(
    title = "Distribution of CTQ total score by MDD status",
    subtitle = "Dashed line indicates the prespecified cutoff of 52",
    x = "CTQ total score",
    y = "Density"
  ) +
  theme_classic(base_size = 13)

p_ctq_total_distribution

ggsave(
  "CTQ_total_distribution_by_MDD.png",
  p_ctq_total_distribution,
  width = 11,
  height = 7,
  dpi = 300
)
```

### 6.2 Subscale scores and clinical thresholds by MDD status

The bars show the number of participants at each score. The red dashed line marks the lowest score in the moderate-to-severe category for each subscale.

```r
subscale_cutoffs <- tibble::tibble(
  label = factor(
    c(
      "Emotional abuse",
      "Emotional neglect",
      "Physical abuse",
      "Physical neglect",
      "Sexual abuse"
    ),
    levels = levels(subscale_long$label)
  ),
  cutoff = c(13, 15, 10, 10, 8)
)

p_subscale_n <- ggplot(
  subscale_score_n_by_mdd,
  aes(x = score, y = n)
) +
  geom_col(fill = "#5B8DB8", width = 0.85) +
  geom_vline(
    data = subscale_cutoffs,
    aes(xintercept = cutoff),
    inherit.aes = FALSE,
    colour = "#C43C39",
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_text(
    data = subscale_score_n_by_mdd %>% filter(n > 0),
    aes(label = n),
    vjust = -0.25,
    size = 2.2
  ) +
  facet_grid(mdd_group ~ label) +
  scale_x_continuous(breaks = 5:25) +
  scale_y_continuous(
    name = "Number of participants (N)",
    expand = expansion(mult = c(0, 0.13))
  ) +
  labs(
    title = "Distribution of CTQ subscale scores by MDD status",
    subtitle = paste(
      "Red dashed lines indicate moderate-to-severe cutoffs;",
      "numbers show participant N"
    ),
    x = "CTQ subscale score"
  ) +
  theme_classic(base_size = 13)

p_subscale_n

ggsave(
  "CTQ_subscale_score_N_by_MDD.png",
  p_subscale_n,
  width = 16,
  height = 8,
  dpi = 300
)
```

## 7. Participant counts by diagnosis and CTQ total score

The plots show how many participants in each group scored below 52 or at least 52.

### 7.1 CTQ total score by MDD status (0 or 1)

```r
ctq_cutoff_data <- dat %>%
  filter(!is.na(ctq_total), !is.na(mdd_c)) %>%
  mutate(
    ctq_52_group = factor(
      if_else(ctq_total < 52, "CTQ < 52", "CTQ >= 52"),
      levels = c("CTQ < 52", "CTQ >= 52")
    )
  )

x_low <- with(
  ctq_cutoff_data,
  (min(ctq_total[ctq_total < 52]) + 51) / 2
)

x_high <- with(
  ctq_cutoff_data,
  (52 + max(ctq_total[ctq_total >= 52])) / 2
)

mdd_ctq_n <- ctq_cutoff_data %>%
  dplyr::count(mdd_c, ctq_52_group, name = "n") %>%
  mutate(
    label_x = if_else(ctq_52_group == "CTQ < 52", x_low, x_high),
    label_y = if_else(mdd_c == 0, 0.18, 0.82)
  )

p_ctq_mdd_quadrant <- ggplot(
  ctq_cutoff_data,
  aes(x = ctq_total, y = mdd_c)
) +
  geom_jitter(height = 0.04, width = 0, alpha = 0.45) +
  geom_vline(xintercept = 52, linetype = "dashed", colour = "#C43C39") +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey45") +
  geom_label(
    data = mdd_ctq_n,
    aes(x = label_x, y = label_y, label = paste0("N = ", n)),
    inherit.aes = FALSE,
    size = 4
  ) +
  scale_y_continuous(
    breaks = c(0, 1),
    labels = c("Control", "MDD"),
    limits = c(-0.12, 1.12)
  ) +
  labs(
    title = "CTQ total score by MDD status",
    x = "CTQ total score",
    y = "MDD status"
  ) +
  theme_classic(base_size = 13)

p_ctq_mdd_quadrant

ggsave(
  "CTQ_total_52_by_MDD_with_N.png",
  p_ctq_mdd_quadrant,
  width = 10,
  height = 6,
  dpi = 300
)
```

### 7.2 CTQ total score by MDD and PTSD status (0, 1 or 2)

Before using these labels, check the study codebook to confirm that `0 = Control`, `1 = MDD` and `2 = MDD + PTSD`.

```r
ctq_diagnosis_data <- dat %>%
  filter(!is.na(ctq_total), !is.na(mdd_c_ptsd)) %>%
  mutate(
    ctq_52_group = factor(
      if_else(ctq_total < 52, "CTQ < 52", "CTQ >= 52"),
      levels = c("CTQ < 52", "CTQ >= 52")
    )
  )

diagnosis_ctq_n <- ctq_diagnosis_data %>%
  dplyr::count(mdd_c_ptsd, ctq_52_group, name = "n") %>%
  mutate(
    label_x = if_else(ctq_52_group == "CTQ < 52", x_low, x_high),
    label_y = mdd_c_ptsd + 0.18
  )

p_ctq_diagnosis <- ggplot(
  ctq_diagnosis_data,
  aes(x = ctq_total, y = mdd_c_ptsd)
) +
  geom_jitter(height = 0.04, width = 0, alpha = 0.45) +
  geom_vline(xintercept = 52, linetype = "dashed", colour = "#C43C39") +
  geom_hline(
    yintercept = c(0.5, 1.5),
    linetype = "dashed",
    colour = "grey45"
  ) +
  geom_label(
    data = diagnosis_ctq_n,
    aes(x = label_x, y = label_y, label = paste0("N = ", n)),
    inherit.aes = FALSE,
    size = 3.8
  ) +
  scale_y_continuous(
    breaks = 0:2,
    labels = c("Control", "MDD", "MDD + PTSD"),
    limits = c(-0.12, 2.35)
  ) +
  labs(
    title = "CTQ total score by MDD/PTSD status",
    x = "CTQ total score",
    y = "Clinical status"
  ) +
  theme_classic(base_size = 13)

p_ctq_diagnosis

ggsave(
  "CTQ_total_52_by_MDD_PTSD_with_N.png",
  p_ctq_diagnosis,
  width = 10,
  height = 7,
  dpi = 300
)
```

## 8. Principal component analysis of the five CTQ subscales

The PCA used only the five continuous CTQ subscale scores. It excluded MDD and PTSD status, single-nucleotide polymorphisms (SNPs) and clinical cutoffs.

```r
pca_input <- ctq_complete %>%
  select(all_of(subscale_vars))

pca_fit <- prcomp(
  pca_input,
  center = TRUE,
  scale. = TRUE
)

pca_variance <- tibble::tibble(
  PC = paste0("PC", seq_along(pca_fit$sdev)),
  variance_percent = (pca_fit$sdev^2 / sum(pca_fit$sdev^2)) * 100,
  cumulative_percent = cumsum(variance_percent)
) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

pca_loadings <- pca_fit$rotation %>%
  as.data.frame() %>%
  tibble::rownames_to_column("subscale") %>%
  mutate(across(starts_with("PC"), ~ round(.x, 3)))

pca_variance
pca_loadings
```

The table shows the percentage of variance explained by each component and the cumulative percentage.

| Component | Variance (%) | Cumulative (%) |
|---|---:|---:|
| PC1 | 55.72 | 55.72 |
| PC2 | 18.34 | 74.06 |
| PC3 | 13.88 | 87.94 |
| PC4 | 6.79 | 94.73 |
| PC5 | 5.27 | 100.00 |

### 8.1 Scree plot

```r
p_pca_scree <- factoextra::fviz_eig(
  pca_fit,
  addlabels = TRUE,
  ylim = c(0, 65)
) +
  labs(
    title = "Variance explained by CTQ principal components",
    x = "Principal component",
    y = "Variance explained (%)"
  ) +
  theme_classic(base_size = 13)

p_pca_scree

ggsave(
  "CTQ_PCA_scree_plot.png",
  p_pca_scree,
  width = 8,
  height = 6,
  dpi = 300
)
```

### 8.2 Subscale loadings on PC1 and PC2

The plot uses `PC1` and `PC2` in place of the default `factoextra` axis labels, `Dim1` and `Dim2`.

```r
pc1_percent <- pca_variance$variance_percent[1]
pc2_percent <- pca_variance$variance_percent[2]

p_pca_loadings <- factoextra::fviz_pca_var(
  pca_fit,
  axes = c(1, 2),
  col.var = "contrib",
  repel = TRUE
) +
  labs(
    title = "CTQ subscale loadings on PC1 and PC2",
    x = paste0("PC1 (", pc1_percent, "%)"),
    y = paste0("PC2 (", pc2_percent, "%)")
  ) +
  theme_classic(base_size = 13)

p_pca_loadings

ggsave(
  "CTQ_PCA_PC1_PC2_loadings.png",
  p_pca_loadings,
  width = 9,
  height = 8,
  dpi = 300
)
```

### 8.3 Participant scores on PC1 and PC2

```r
pca_scores <- bind_cols(
  ctq_complete %>% select(analysis_id, mdd_group),
  as_tibble(pca_fit$x[, 1:2])
)

p_pca_participants <- ggplot(
  pca_scores,
  aes(x = PC1, y = PC2, colour = mdd_group)
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_point(alpha = 0.75, size = 2.4) +
  labs(
    title = "Participant scores on CTQ PC1 and PC2",
    x = paste0("PC1 (", pc1_percent, "%)"),
    y = paste0("PC2 (", pc2_percent, "%)"),
    colour = "MDD status"
  ) +
  theme_classic(base_size = 13)

p_pca_participants

ggsave(
  "CTQ_PCA_participant_scores.png",
  p_pca_participants,
  width = 8,
  height = 7,
  dpi = 300
)
```

### 8.4 Parallel analysis

```r
set.seed(20260908)

parallel_result <- psych::fa.parallel(
  pca_input,
  fa = "pc",
  n.iter = 100,
  plot = TRUE
)
```

Parallel analysis supported retaining one component. PC1 appeared to capture overall trauma severity. The contrast between abuse and neglect on PC2 was exploratory. Because the sign of a principal component is arbitrary, the interpretation depends on the relative directions of the subscale loadings.

## 9. Why we excluded exploratory clustering from the final analysis

Model-based clustering of participants’ PC1 and PC2 scores identified three groups. They differed mainly in overall trauma severity (low, moderate and high). The groups did not show distinct patterns of abuse or neglect, so the final analysis did not use these clusters to define participant profiles.

```r
set.seed(20260908)

mclust_fit <- mclust::Mclust(
  pca_scores %>% select(PC1, PC2),
  G = 1:5
)

ctq_clustered <- pca_scores %>%
  mutate(cluster = factor(mclust_fit$classification)) %>%
  left_join(
    ctq_complete %>% select(analysis_id, all_of(subscale_vars)),
    by = "analysis_id"
  )

# Specify dplyr::count to avoid a conflict with plyr::count.
cluster_n <- ctq_clustered %>%
  dplyr::count(cluster, name = "n")

cluster_profile <- ctq_clustered %>%
  group_by(cluster) %>%
  summarise(
    n = dplyr::n(),
    PC1_mean = mean(PC1),
    PC2_mean = mean(PC2),
    across(all_of(subscale_vars), mean),
    .groups = "drop"
  )

cluster_solution <- tibble::tibble(
  selected_cluster_number = mclust_fit$G,
  selected_model = mclust_fit$modelName,
  BIC = max(mclust_fit$bic, na.rm = TRUE),
  mean_uncertainty = mean(mclust_fit$uncertainty),
  maximum_uncertainty = max(mclust_fit$uncertainty)
)

cluster_n
cluster_profile
cluster_solution
```

The selected VVE model produced three clusters with 104, 35 and 55 participants. These counts refer to the exploratory clusters. Section 11 describes the four profiles used in the final analysis.

## 10. Calculate and standardise the abuse and neglect composite scores

The abuse composite is the mean of the emotional, physical and sexual abuse subscales. The neglect composite is the mean of the emotional and physical neglect subscales.

Averaging keeps the two composites on a comparable scale despite the different numbers of subscales. Within each domain, the sum is a fixed multiple of the mean. Standardising either measure therefore gives the same z-scores and profile assignments.

```r
abuse_vars <- c(
  "ctq_emotional_abuse",
  "ctq_physical_abuse",
  "ctq_sexual_abuse"
)

neglect_vars <- c(
  "ctq_emotional_neglect",
  "ctq_physical_neglect"
)

dat$ctq_abuse_mean <- rowMeans(
  dat[, abuse_vars],
  na.rm = FALSE
)

dat$ctq_neglect_mean <- rowMeans(
  dat[, neglect_vars],
  na.rm = FALSE
)

abuse_sample_mean <- mean(dat$ctq_abuse_mean, na.rm = TRUE)
abuse_sample_sd <- sd(dat$ctq_abuse_mean, na.rm = TRUE)

neglect_sample_mean <- mean(dat$ctq_neglect_mean, na.rm = TRUE)
neglect_sample_sd <- sd(dat$ctq_neglect_mean, na.rm = TRUE)

dat <- dat %>%
  mutate(
    ctq_abuse_z = (ctq_abuse_mean - abuse_sample_mean) / abuse_sample_sd,
    ctq_neglect_z = (ctq_neglect_mean - neglect_sample_mean) /
      neglect_sample_sd
  )
```

For this sample, the z-scores for each participant were calculated as follows.

$$
z_{\text{abuse}} = \frac{\text{Individual mean abuse score} - 7.07732}{2.695501}
$$

$$
z_{\text{neglect}} = \frac{\text{Individual mean neglect score} - 10.20361}{3.908412}
$$

### 10.1 Descriptive statistics and correlation between domains

```r
domain_summary <- dat %>%
  summarise(
    total_n = dplyr::n(),
    abuse_n = sum(!is.na(ctq_abuse_mean)),
    abuse_missing = sum(is.na(ctq_abuse_mean)),
    abuse_mean = mean(ctq_abuse_mean, na.rm = TRUE),
    abuse_sd = sd(ctq_abuse_mean, na.rm = TRUE),
    neglect_n = sum(!is.na(ctq_neglect_mean)),
    neglect_missing = sum(is.na(ctq_neglect_mean)),
    neglect_mean = mean(ctq_neglect_mean, na.rm = TRUE),
    neglect_sd = sd(ctq_neglect_mean, na.rm = TRUE)
  )

domain_complete <- dat %>%
  drop_na(ctq_abuse_mean, ctq_neglect_mean)

abuse_neglect_correlation <- cor.test(
  domain_complete$ctq_abuse_mean,
  domain_complete$ctq_neglect_mean,
  method = "pearson"
)

domain_summary
abuse_neglect_correlation
```

The abuse and neglect composite scores were positively correlated (Pearson’s *r* = 0.528, *p* = 2.69 × 10<sup>−15</sup>). Participants with higher abuse scores tended to have higher neglect scores, although the two scores did not correspond exactly.

## 11. Define four descriptive profiles using z-scores

Each participant with scores for both domains was assigned to one of four profiles. For each domain, the score was compared with the mean across the pooled sample (`z = 0`). The same reference values apply to both MDD groups.

| Profile | Abuse z-score | Neglect z-score | Interpretation |
|---|---:|---:|---|
| Neither elevated | `< 0` | `< 0` | Both scores below their respective means |
| Abuse elevated only | `>= 0` | `< 0` | Only the abuse score at or above its mean |
| Neglect elevated only | `< 0` | `>= 0` | Only the neglect score at or above its mean |
| Both elevated | `>= 0` | `>= 0` | Both scores at or above their respective means |

**Interpretation.** The threshold `z = 0` represents the sample mean. It is not a clinical cutoff. The label *Neither elevated* does not establish that a participant had no history of trauma or was at low clinical risk.

```r
profile_levels <- c(
  "Neither elevated",
  "Abuse elevated only",
  "Neglect elevated only",
  "Both elevated"
)

profile_labels_en <- c(
  "Neither elevated" = "Both below the mean",
  "Abuse elevated only" = "Only abuse at or above the mean",
  "Neglect elevated only" = "Only neglect at or above the mean",
  "Both elevated" = "Both at or above the mean"
)

dat <- dat %>%
  mutate(
    trauma_profile = case_when(
      is.na(ctq_abuse_z) | is.na(ctq_neglect_z) ~ NA_character_,
      ctq_abuse_z < 0 & ctq_neglect_z < 0 ~ "Neither elevated",
      ctq_abuse_z >= 0 & ctq_neglect_z < 0 ~ "Abuse elevated only",
      ctq_abuse_z < 0 & ctq_neglect_z >= 0 ~ "Neglect elevated only",
      ctq_abuse_z >= 0 & ctq_neglect_z >= 0 ~ "Both elevated"
    ),
    trauma_profile = factor(
      trauma_profile,
      levels = profile_levels
    )
  )

profile_n <- dat %>%
  filter(!is.na(trauma_profile)) %>%
  dplyr::count(trauma_profile, name = "n") %>%
  tidyr::complete(
    trauma_profile = factor(profile_levels, levels = profile_levels),
    fill = list(n = 0)
  )

profile_n_by_mdd_observed <- dat %>%
  filter(!is.na(trauma_profile), !is.na(mdd_group)) %>%
  dplyr::count(trauma_profile, mdd_group, name = "n")

profile_grid <- tidyr::expand_grid(
  trauma_profile = factor(profile_levels, levels = profile_levels),
  mdd_group = factor(
    c("Control", "MDD"),
    levels = c("Control", "MDD")
  )
)

profile_n_by_mdd <- profile_grid %>%
  left_join(
    profile_n_by_mdd_observed,
    by = c("trauma_profile", "mdd_group")
  ) %>%
  mutate(n = replace_na(n, 0L))

profile_n
profile_n_by_mdd
```

## 12. Plot abuse and neglect z-scores by MDD status

Each point represents one participant. The dashed lines mark the pooled sample means for abuse and neglect. Each quadrant shows the number of participants in that profile for the corresponding MDD group.

```r
x_negative <- min(dat$ctq_abuse_z, na.rm = TRUE) * 0.75
x_positive <- max(dat$ctq_abuse_z, na.rm = TRUE) * 0.75
y_negative <- min(dat$ctq_neglect_z, na.rm = TRUE) * 0.75
y_positive <- max(dat$ctq_neglect_z, na.rm = TRUE) * 0.75

profile_n_labels <- profile_n_by_mdd %>%
  mutate(
    label_x = if_else(
      trauma_profile %in% c("Abuse elevated only", "Both elevated"),
      x_positive,
      x_negative
    ),
    label_y = if_else(
      trauma_profile %in% c("Neglect elevated only", "Both elevated"),
      y_positive,
      y_negative
    )
  )

profile_colours <- c(
  "Neither elevated" = "#7A7A7A",
  "Abuse elevated only" = "#D95F02",
  "Neglect elevated only" = "#1B9E77",
  "Both elevated" = "#7570B3"
)

p_profile_mdd <- dat %>%
  filter(
    !is.na(ctq_abuse_z),
    !is.na(ctq_neglect_z),
    !is.na(mdd_group)
  ) %>%
  ggplot(
    aes(
      x = ctq_abuse_z,
      y = ctq_neglect_z,
      colour = trauma_profile
    )
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#C43C39") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#C43C39") +
  geom_point(alpha = 0.70, size = 2.4) +
  geom_label(
    data = profile_n_labels,
    aes(
      x = label_x,
      y = label_y,
      label = paste0("N = ", n)
    ),
    inherit.aes = FALSE,
    size = 3.8,
    label.size = 0.2
  ) +
  facet_wrap(~ mdd_group) +
  scale_colour_manual(
    values = profile_colours,
    breaks = profile_levels,
    labels = profile_labels_en[profile_levels]
  ) +
  labs(
    title = "CTQ Abuse/Neglect profiles by MDD status",
    subtitle = "Red dashed lines indicate the pooled-sample mean (z = 0)",
    x = "Abuse composite z-score",
    y = "Neglect composite z-score",
    colour = "Trauma profile"
  ) +
  theme_classic(base_size = 13)

p_profile_mdd

ggsave(
  "CTQ_abuse_neglect_z_profiles_by_MDD.png",
  p_profile_mdd,
  width = 11,
  height = 6.5,
  dpi = 300
)
```

## 13. Analytical decisions

- The PCA preserved the continuous scores on all five CTQ subscales.
- MDD status, PTSD status, SNPs and clinical cutoffs were excluded from the PCA.
- PC1 primarily reflected overall trauma severity.
- PC2 suggested a contrast between abuse and neglect. Parallel analysis supported only one component, so the evidence was insufficient to establish a two-factor structure.
- Clustering on the component scores mainly separated participants by severity. The final analysis therefore excluded the cluster assignments.
- The four descriptive profiles follow the rules in Section 11, with the pooled sample means as thresholds.
- Cross-tabulating the four profiles by MDD status gives eight cells for describing participant counts and distributions.
- For the main inferential analyses, retaining continuous abuse and neglect z-scores would preserve information and reduce problems associated with small cell counts.

## 14. Planned analysis using logistic regression

The proposed model uses MDD status as the outcome and each participant’s continuous abuse and neglect z-scores as predictors, adjusting for age and sex. It does not require a new classification of participants.

```r
dat <- dat %>%
  mutate(sex = factor(sex))

model_ctq_domains <- glm(
  mdd_c ~ ctq_abuse_z + ctq_neglect_z + age + sex,
  family = binomial,
  data = dat
)

summary(model_ctq_domains)
exp(cbind(OR = coef(model_ctq_domains), confint(model_ctq_domains)))
```

### Testing whether associations vary by genotype

After quality control, code each SNP as an allele dosage (`0`, `1` or `2`) where appropriate. Test each SNP separately, replacing `snp_dose` with the corresponding dosage variable in the models below.

```r
# Test the SNP-by-abuse interaction while adjusting for neglect.
model_snp_abuse <- glm(
  mdd_c ~ snp_dose + ctq_abuse_z + ctq_neglect_z +
    snp_dose:ctq_abuse_z + age + sex,
  family = binomial,
  data = dat
)

# Test the SNP-by-neglect interaction while adjusting for abuse.
model_snp_neglect <- glm(
  mdd_c ~ snp_dose + ctq_abuse_z + ctq_neglect_z +
    snp_dose:ctq_neglect_z + age + sex,
  family = binomial,
  data = dat
)
```

The interaction terms of interest are `snp_dose:ctq_abuse_z` and `snp_dose:ctq_neglect_z`. When testing multiple SNPs across both domains, specify the primary hypotheses in advance and adjust for multiple testing, for example by controlling the false discovery rate (FDR). For SNPs in *MAOA* on the X chromosome, consider sex and allele coding separately.

## 15. Save the results and R session

```r
# Save the selected results tables in one Excel workbook.
writexl::write_xlsx(
  list(
    CTQ_summary = ctq_summary,
    Subscale_N = subscale_score_n_wide,
    Subscale_N_by_MDD = subscale_score_n_by_mdd_wide,
    PCA_variance = pca_variance,
    PCA_loadings = pca_loadings,
    Profile_N = profile_n,
    Profile_N_by_MDD = profile_n_by_mdd
  ),
  "CTQ_analysis_results.xlsx"
)

# Save the objects in the global environment.
save.image("2026-09-08_trauma_CTQ_workspace.RData")

# Save the console command history.
savehistory("2026-09-08_trauma_CTQ.Rhistory")

# Record the R and package versions.
capture.output(
  sessionInfo(),
  file = "2026-09-08_sessionInfo.txt"
)
```

The `.RData` file stores the objects in the global environment. It does not preserve which packages were loaded or the full history of the RStudio Plots pane. Save the analysis code in a separate `.R` script for reproducibility.

## 16. Files to exclude from GitHub

Add the following entries to `.gitignore`.

```gitignore
# Sensitive clinical data
*.csv
*.xlsx

# R session files
*.RData
*.Rhistory
.Rproj.user/

# Generated figures and temporary outputs
*.png
*.pdf
outputs/
```

## Future research

The proposed analysis will examine how the odds of MDD vary with reported childhood abuse and neglect, and whether these associations differ by SNP genotype. The CTQ total score threshold of 52 and the four z-score profiles will serve as descriptive summaries of the sample.

Once mouse RNA sequencing data are available, the next step will be to examine whether trauma-related behaviour and gene expression changes in mice implicate genes or biological pathways that also emerge from the human SNP, CTQ and MDD analyses. The comparison will focus on shared genes and pathways without assuming a direct correspondence between mouse experimental groups and human CTQ profiles.
