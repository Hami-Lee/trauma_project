# CTQ Trauma Profile Analysis

Human clinical data에서 Childhood Trauma Questionnaire (CTQ) 점수의 분포를 확인하고, MDD 여부와 함께 표본을 기술하며, CTQ의 abuse/neglect domain을 이용한 participant profile을 구성한 R 분석 기록이다.

이 저장소의 목적은 다음과 같다.

1. CTQ total 및 5개 subscale의 분포와 점수별 참여자 수(`N`) 확인
2. CTQ total 52점 기준과 MDD/MDD+PTSD 상태를 교차한 표본 수 확인
3. 5개 CTQ subscale의 PCA 구조 확인
4. Abuse/Neglect composite를 연속형 z-score로 표준화
5. 두 z-score의 표본 평균(`z = 0`)을 기준으로 4개 participant profile 구성
6. MDD 여부별 profile의 분포와 표본 수 시각화

> **Privacy:** 원자료 `SNP_CTQ_score.csv`, 개인 식별정보, `.RData`, `.Rhistory`는 GitHub에 업로드하지 않는다.

## 1. 분석 환경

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

`plyr` 등 다른 패키지가 `count()`를 가리는 경우가 있으므로 이 문서에서는 `dplyr::count()`를 명시적으로 사용한다.

## 2. CSV 불러오기와 변수명 정리

한국어가 포함된 CSV에서 `invalid multibyte string` 오류가 발생하면 파일 인코딩을 지정한다. Windows Excel에서 저장한 CSV는 보통 `CP949`이고, UTF-8 CSV라면 아래 인코딩만 `UTF-8`로 변경한다.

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

분석에 사용한 정리된 변수명은 다음과 같다.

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

숫자형 변수를 확인하고 MDD 집단명을 지정한다.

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

## 3. 결측치와 분석 표본 확인

전체 자료는 유지하고, CTQ가 필요한 분석에서만 complete-case 표본을 만든다. 본 분석에서는 전체 195명 중 CTQ 결측치가 있는 1명을 제외하여 194명을 사용하였다.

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

## 4. Long format과 기술통계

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

## 5. 각 subscale 점수별 N

### 5.1 전체 표본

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

### 5.2 MDD 여부별 N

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

### 5.3 Excel로 저장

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

## 6. CTQ 분포 그래프

### 6.1 CTQ total 분포와 52점 기준선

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

### 6.2 Subscale 점수별 N, MDD facet 및 임상 기준선

Moderate-to-severe 범주의 시작점을 붉은 점선으로 표시하였다.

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

## 7. CTQ total 52점 기준 교차 그래프

### 7.1 MDD 0/1과 CTQ total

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

### 7.2 MDD+PTSD 0/1/2와 CTQ total

아래 label은 자료 codebook에서 `0 = Control`, `1 = MDD`, `2 = MDD+PTSD`가 맞는지 확인한 뒤 사용한다.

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

## 8. CTQ 5개 subscale PCA

PCA에는 MDD, PTSD, SNP 및 임상 cutoff를 넣지 않고 5개 연속형 CTQ subscale만 사용하였다.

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

관찰된 분산 설명률은 다음과 같았다.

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

### 8.2 PC1-PC2 loading plot

`factoextra`의 기본 `Dim1`, `Dim2` 표기를 `PC1`, `PC2`로 변경하였다.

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

### 8.3 Participant PC score plot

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

Parallel analysis는 1개 component를 제안하였다. 따라서 PC1은 전반적인 trauma severity 축으로 해석하고, PC2의 abuse-neglect 대비는 탐색적 패턴으로만 해석하였다. PCA loading의 부호는 임의적이므로 부호 자체보다 subscale 간 상대적 방향을 해석한다.

## 9. 탐색적 participant clustering: 최종 분석에서 제외

PC1과 PC2를 이용한 model-based clustering을 탐색했으나, 선택된 3개 집단은 주로 낮음/중간/높음의 trauma severity를 구분하였다. 뚜렷한 abuse-specific 또는 neglect-specific participant subtype을 제공하지 않아 최종 grouping에는 사용하지 않았다.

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

# dplyr::count를 명시하여 plyr::count와의 충돌을 방지한다.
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

탐색 결과는 3개 집단(`N = 104`, `35`, `55`)과 VVE model을 선택했지만, 이 결과는 최종 participant profile로 사용하지 않는다.

## 10. Abuse/Neglect composite와 z-score

Abuse는 emotional, physical, sexual abuse의 평균이고, Neglect는 emotional, physical neglect의 평균이다. 평균을 사용하면 두 domain의 원점수 범위를 비교하기 쉽다. 각 domain 안에서 합계와 평균은 고정된 상수배 관계이므로, 표준화된 z-score와 participant grouping은 동일하다.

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

본 자료에서 사용한 공식은 다음과 같다.

\[
Abuse\ z = \frac{individual\ Abuse\ mean - 7.07732}{2.695501}
\]

\[
Neglect\ z = \frac{individual\ Neglect\ mean - 10.20361}{3.908412}
\]

### 10.1 Domain 기술통계와 상관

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

Abuse와 Neglect composite의 Pearson 상관은 `r = 0.528`, `p = 2.69 × 10^-15`였다. 두 domain은 관련되어 있지만 완전히 동일하지 않았다.

## 11. z-score 기반 participant profile

이 단계는 clustering이 아니다. 각 참여자의 연속형 Abuse/Neglect z-score가 전체 분석 표본의 평균(`z = 0`)보다 낮은지 또는 평균 이상인지에 따라 기술적으로 구분한다.

| Profile | Abuse z | Neglect z | 한국어 표시 |
|---|---:|---:|---|
| Neither elevated | `< 0` | `< 0` | 모두 평균 미만 |
| Abuse elevated only | `>= 0` | `< 0` | 학대만 평균 이상 |
| Neglect elevated only | `< 0` | `>= 0` | 방임만 평균 이상 |
| Both elevated | `>= 0` | `>= 0` | 모두 평균 이상 |

`z = 0`은 임상적 cutoff가 아니라 이 표본의 평균이다. 따라서 `Neither elevated`를 trauma 비노출군 또는 임상적 저위험군으로 해석하지 않는다.

```r
profile_levels <- c(
  "Neither elevated",
  "Abuse elevated only",
  "Neglect elevated only",
  "Both elevated"
)

profile_labels_kr <- c(
  "Neither elevated" = "모두 평균 미만",
  "Abuse elevated only" = "학대만 평균 이상",
  "Neglect elevated only" = "방임만 평균 이상",
  "Both elevated" = "모두 평균 이상"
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

## 12. MDD-faceted Abuse/Neglect z-score profile plot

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
    labels = profile_labels_kr[profile_levels]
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

## 13. 분석 결정

- CTQ 5개 subscale의 연속성을 유지한 상태에서 PCA를 수행하였다.
- PCA에는 MDD, PTSD, SNP 또는 cutoff를 넣지 않았다.
- PC1은 전반적인 trauma severity를 주로 반영하였다.
- PC2에서는 abuse와 neglect의 상대적 방향 차이가 관찰되었지만, parallel analysis는 1개 component를 제안했으므로 이를 확정된 두 요인 구조로 해석하지 않았다.
- PC score clustering은 주로 trauma severity 집단을 만들었으므로 최종 분석에서 제외하였다.
- 최종 4개 profile은 data-driven cluster가 아니라 pooled-sample z-score의 평균을 기준으로 한 기술적 분류이다.
- 4개 profile과 MDD를 교차한 8개 집단은 표본 수와 분포를 보여주는 기술적 분석에 사용한다.
- 범주화로 인한 정보 손실과 작은 cell 문제를 줄이기 위해, 주요 추론 분석에서는 Abuse/Neglect z-score를 연속형으로 유지하는 방안을 검토한다.

## 14. 다음 분석: 연속형 logistic regression

아래 분석은 participant를 다시 분류하는 방법이 아니다. MDD를 결과변수로 하고 각 참여자의 정확한 Abuse/Neglect z-score를 그대로 사용하는 분석이다.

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

SNP moderation은 각 SNP를 allele dosage(`0/1/2`)로 QC 및 coding한 뒤 별도로 검정한다. 아래 `snp_dose`는 분석할 SNP dosage 변수명으로 교체한다.

```r
# Abuse moderation: Neglect score를 함께 보정
model_snp_abuse <- glm(
  mdd_c ~ snp_dose + ctq_abuse_z + ctq_neglect_z +
    snp_dose:ctq_abuse_z + age + sex,
  family = binomial,
  data = dat
)

# Neglect moderation: Abuse score를 함께 보정
model_snp_neglect <- glm(
  mdd_c ~ snp_dose + ctq_abuse_z + ctq_neglect_z +
    snp_dose:ctq_neglect_z + age + sex,
  family = binomial,
  data = dat
)
```

주요 관심항은 각각 `snp_dose:ctq_abuse_z`와 `snp_dose:ctq_neglect_z`이다. 여러 SNP와 두 domain을 검정할 경우 사전에 주요 가설을 정하고 FDR 등 다중검정 보정을 적용한다. X chromosome에 위치한 MAOA SNP는 성별과 allele coding을 별도로 검토한다.

## 15. 분석 결과 및 세션 저장

```r
# 필요한 결과표를 한 Excel 파일에 저장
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

# Global Environment 객체 저장
save.image("2026-09-08_trauma_CTQ_workspace.RData")

# Console 명령 기록 저장
savehistory("2026-09-08_trauma_CTQ.Rhistory")

# R 및 package version 기록
capture.output(
  sessionInfo(),
  file = "2026-09-08_sessionInfo.txt"
)
```

`.RData`는 Global Environment의 객체를 저장하지만, loaded package 상태와 RStudio Plot pane의 전체 기록을 보존하지 않는다. 재현 가능한 분석을 위해 코드는 별도의 `.R` script로도 저장한다.

## 16. GitHub에 포함하지 않을 파일

다음 내용을 `.gitignore`에 추가한다.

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

## 연구 연결 방향

Human data에서는 아동기 abuse와 neglect 정도가 높아질수록 MDD 가능성이 달라지는지, 그리고 이 관계가 SNP에 따라 강해지거나 약해지는지를 확인하는 방향을 검토한다. CTQ total 52점 집단과 z-score profile은 표본의 구성과 특성을 쉽게 보여주기 위한 보조 분석으로 사용한다.

Mouse RNA-seq 자료가 확보되면 mouse의 trauma-related behaviour 및 유전자 발현 변화와 human SNP-CTQ-MDD 결과가 공통된 유전자 또는 biological pathway로 연결되는지 살펴본다. Mouse 실험군과 human CTQ profile을 동일한 trauma 유형으로 직접 대응시키지는 않는다.

