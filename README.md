# analysis-notes

Basic analysis scripts and notes.

Used for quick checks and reproducibility.

# basic script
# placeholder for analysis
---
title: "Natural History of T2D – 5-year Trajectory Analysis (Characteristics_table)"
author: "Deepali"
date: "`r Sys.Date()`"
output:
  html_document:
    toc: true
    toc_float: true
    theme: cosmo
    self_contained: true
always_allow_html: true
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(
  echo = FALSE,
  message = FALSE,
  warning = FALSE,
  fig.width = 8,
  fig.height = 5
)

options(repos = c(CRAN = "https://cloud.r-project.org"))

pkgs <- c("dplyr","ggplot2","openxlsx","plotly","gt","bslib","htmltools","lme4","lmerTest","tidyr","stringr")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, dependencies = TRUE)
  library(p, character.only = TRUE)
}
```

# 1. Data

```{r}
base_dir <- "C:/Users/IDM/Desktop/T2D_Naturalhistory_data"

data <- read.csv(file.path(base_dir, "data", "data_final.csv"))
clustering <- read.csv(file.path(base_dir, "data", "prediabetes-cluster-2025-11-26.csv"))
homa2 <- openxlsx::read.xlsx(file.path(base_dir, "data", "data_homa2.xlsx")) %>% 
  mutate(cpept_nmoll_000 = cpept_nmoll_000 * 1000)

data <- data %>%
  left_join(clustering %>% select(PATNO, cluster_prediab = Cluster),
            by = c("patno" = "PATNO")) %>%
  mutate(cluster_prediab = as.character(cluster_prediab)) %>%
  filter(cluster_prediab %in% c("1","2","3","4","5","6"))

data <- data %>% left_join(homa2, by = c("glucose_mmoll_000", "cpept_nmoll_000"))

high_risk_clusters <- c("3","5","6")
data <- data %>% mutate(
  cluster_risk3 = case_when(
    cluster_prediab %in% high_risk_clusters ~ "High Risk",
    cluster_prediab %in% c("1","4","2") ~ "Low Risk",
    TRUE ~ NA_character_
  )
) %>%
  filter(!is.na(cluster_risk3))

data_5y <- data %>%
  filter(!is.na(time_to_dia), time_to_dia >= -5, time_to_dia <= 0)

# --- HbA1c: standardize to a single column name HbA1c_pct (if present) ---
hba_candidates <- names(data_5y)[stringr::str_detect(tolower(names(data_5y)),
                                                         "^(hba1c|hb_a1c)|hba1c|glycated")]
hba_col <- if (length(hba_candidates) > 0) hba_candidates[1] else NA_character_

data_5y <- data_5y %>%
  mutate(
    HbA1c_pct = if (!is.na(hba_col)) as.numeric(.data[[hba_col]]) else NA_real_
  )

# --- Diagnosis OR-rule check at diagnosis/closest visit ---
diag_dx <- data_5y %>%
  group_by(patno) %>%
  mutate(abs_t = abs(time_to_dia)) %>%
  arrange(abs_t) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    dx_fasting_glu = !is.na(glucose_mgdl_000) & glucose_mgdl_000 >= 125,
    dx_2h_glu      = !is.na(glucose_mgdl_120) & glucose_mgdl_120 >= 200,
    dx_hba1c       = !is.na(HbA1c_pct) & HbA1c_pct >= 6.5,
    dx_any         = dx_fasting_glu | dx_2h_glu | dx_hba1c
  )

# Attach dx flag back to long data and (by default) keep only correctly diagnosed cases
data_5y <- data_5y %>%
  left_join(diag_dx %>% select(patno, dx_any), by = "patno")

n_total_pat <- dplyr::n_distinct(diag_dx$patno)
n_fail_pat  <- sum(!diag_dx$dx_any, na.rm = TRUE)

if (!is.na(hba_col)) {
  message("HbA1c column detected and used: ", hba_col, " (standardized as HbA1c_pct).")
} else {
  message("No HbA1c column detected. Diagnosis check will rely on fasting and 2h glucose only, and HbA1c will appear as NA in tables.")
}

message("Diagnosis OR-rule check (closest-to-diagnosis visit): excluded ",
        n_fail_pat, " / ", n_total_pat, " participants who did not meet ANY criterion.")

data_5y <- data_5y %>% filter(dx_any)
```

```{r dx_summary, results='asis'}
dx_summary <- diag_dx %>%
  summarise(
    Participants = dplyr::n_distinct(patno),
    `Fasting glucose ≥125` = mean(dx_fasting_glu, na.rm = TRUE),
    `2h glucose ≥200` = mean(dx_2h_glu, na.rm = TRUE),
    `HbA1c ≥6.5%` = mean(dx_hba1c, na.rm = TRUE),
    `Any criterion met` = mean(dx_any, na.rm = TRUE)
  ) %>%
  pivot_longer(-Participants, names_to = "Criterion", values_to = "Proportion") %>%
  mutate(
    Proportion = ifelse(is.na(Proportion), NA_real_, Proportion * 100),
    Proportion = ifelse(is.na(Proportion), "NA", sprintf("%.1f%%", Proportion))
  )


```

# 2. Markers 

```{r}
marker_labels <- c(
  glucose_mgdl_000="Fasting Glucose",
  glucose_mgdl_120="2h Glucose",
  HbA1c_pct="HbA1c (%)",
  HOMAIR="HOMA-IR",
  HOMAB="HOMA-B",
  HOMA2IR="HOMA2-IR",
  HOMA2B="HOMA2-B",
  HOMA2S="HOMA2-S",
  OGIS="OGIS",
  matsuda="Matsuda Index",
  DI="Disposition Index",
  adap_index="Adaptation Index",
  cpept_nmoll_000="Fasting C-peptide",
  AUC_cpept_vs_AUC_glu="Insulin Secretion",
  VAT_l="VAT (L)",
  IHL_combined="IHL (%)",
  bmi="BMI"
)

markers <- names(marker_labels)[names(marker_labels) %in% names(data_5y)]
```

# 3. Mixed-effects statistics 

```{r helpers, include=FALSE}
get_ylim_default <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
get_ylim_cluster <- function(x) quantile(x, c(0.05, 0.95), na.rm = TRUE)

fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

mixed_traj_stats <- function(df, var, group_var) {

  df <- df[!is.na(df[[group_var]]) & !is.na(df[[var]]) &
             !is.na(df$time_to_dia) & !is.na(df$patno), ]

  if (nrow(df) < 20) return(list(table = data.frame(), p_traj = NA_real_))

  df$z <- as.numeric(scale(df[[var]]))

  out <- list()
  for (g in unique(df[[group_var]])) {
    sub <- df[df[[group_var]] == g, ]
    if (nrow(sub) < 20) next

    m <- tryCatch(lmer(z ~ time_to_dia + (1|patno), data = sub),
                  error = function(e) NULL)
    if (is.null(m)) next

    sm <- summary(m)$coefficients
    out[[length(out)+1]] <- data.frame(
      group = g,
      n = nrow(sub),
      std_slope_per_year = sm["time_to_dia","Estimate"],
      p_slope = sm["time_to_dia","Pr(>|t|)"]
    )
  }

  tbl <- do.call(rbind, out)
  if (is.null(tbl)) return(list(table = data.frame(), p_traj = NA_real_))

  tbl$delta_5y_std <- tbl$std_slope_per_year * 5
  tbl$p_slope_fmt <- vapply(tbl$p_slope, fmt_p, character(1))
  tbl$interpretation <- ifelse(
    tbl$p_slope < 0.05,
    ifelse(tbl$std_slope_per_year > 0,
           "Significant increase over time",
           "Significant decrease over time"),
    "No significant change over time"
  )

  m0 <- lmer(z ~ df[[group_var]] + (1|patno), data = df, REML = FALSE)
  m1 <- lmer(z ~ df[[group_var]] * time_to_dia + (1|patno), data = df, REML = FALSE)
  p_traj <- tryCatch(anova(m0, m1)$`Pr(>Chisq)`[2], error = function(e) NA_real_)

  list(table = tbl, p_traj = p_traj)
}
```

# 4. Plotting 

```{r plotfun}
make_loess_plot <- function(df, var, ylab, group_var) {

  df <- df[!is.na(df[[group_var]]) & !is.na(df[[var]]), ]

  ylim_fun <- if (group_var == "cluster_prediab") get_ylim_cluster else get_ylim_default

  g <- ggplot(df, aes(x = time_to_dia, y = df[[var]], color = df[[group_var]])) +
    geom_smooth(
      method = "loess",
      span = 0.8,
      se = TRUE,
      linewidth = 1.3,
      fill = "grey80",
      alpha = 0.25
    ) +
    coord_cartesian(ylim = ylim_fun(df[[var]])) +
    labs(
      title = ylab,
      subtitle = paste0(
        "Grouped by ", group_var,
        " | LOESS | Y-axis zoom: ",
        ifelse(group_var == "cluster_prediab","5–95%","2.5–97.5%")
      ),
      x = "Years before diagnosis",
      y = ylab,
      color = group_var
    ) +
    theme_classic() +
    theme(legend.position = "top")

  p <- ggplotly(g)
  bad <- which(sapply(p$x$data, function(x) is.null(x$name) || grepl("NA", x$name)))
  if (length(bad) > 0) p$x$data <- p$x$data[-bad]
  p
}
```

# 5. Cluster characteristics at diagnosis 

```{r char_table, results='asis'}
diag <- data_5y %>%
  group_by(patno) %>%
  mutate(abs_t = abs(time_to_dia)) %>%
  arrange(abs_t) %>%
  slice(1) %>%
  ungroup()

char_tab <- diag %>%
  select(cluster_prediab, all_of(markers)) %>%
  pivot_longer(-cluster_prediab, names_to = "Marker", values_to = "Value") %>%
  group_by(cluster_prediab, Marker) %>%
  summarise(
    med = median(Value, na.rm = TRUE),
    q1  = quantile(Value, 0.25, na.rm = TRUE),
    q3  = quantile(Value, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Display = ifelse(
      is.na(med),
      "–",
      sprintf("%.2f [%.2f, %.2f]", med, q1, q3)
    )
  ) %>%
  select(Marker, cluster_prediab, Display) %>%
  pivot_wider(names_from = cluster_prediab, values_from = Display) %>%
  mutate(Marker = ifelse(Marker %in% names(marker_labels), marker_labels[Marker], Marker))

gt(char_tab) %>%
  tab_source_note(
    md("Values shown at time of diagnosis (or closest available visit). ‘–’ indicates no measurement at diagnosis for that marker in the cluster; no participants are missing.")
  )
```

# 6. Trajectory Explorer 

```{r trajectories, results='asis'}
# Detailed grouping for risk plot: Low Risk together; separate lines for selected high-risk clusters
data_5y <- data_5y %>%
  mutate(
    cluster_risk_detailed = case_when(
      cluster_prediab %in% c("1","4") ~ "Low Risk (1,2,4)",
      cluster_prediab == "3" ~ "High Risk 3",
      cluster_prediab == "5" ~ "High Risk 5",
      cluster_prediab == "6" ~ "High Risk 6",
      TRUE ~ NA_character_
    )
  )

tabs <- lapply(markers, function(v) {

  label <- marker_labels[[v]]

  s1 <- mixed_traj_stats(data_5y, v, "cluster_prediab")
  s2 <- mixed_traj_stats(data_5y, v, "cluster_risk_detailed")

  bslib::nav_panel(
    title = label,

    tags$h4("LOESS – Prediabetes clusters (enhanced zoom)"),
    make_loess_plot(data_5y, v, label, "cluster_prediab"),

    if (nrow(s1$table) > 0) {
      gt_tbl1 <- gt(s1$table) %>%
        cols_label(
          group = "Cluster",
          n = "N",
          std_slope_per_year = "Std. slope / year",
          delta_5y_std = "Std. Δ over 5 years",
          p_slope_fmt = "p (slope)",
          interpretation = "Interpretation"
        ) %>%
        fmt_number(columns = c(std_slope_per_year, delta_5y_std), decimals = 3)

      tags$div(
        tags$p(tags$strong("Between-cluster trajectory difference (time × cluster): "),
               if (!is.na(s1$p_traj)) paste0("p = ", fmt_p(s1$p_traj)) else "Not estimable"),
        HTML(as_raw_html(gt_tbl1))
      )
    },

    tags$hr(),

    tags$h4("LOESS – Low risk together vs separate high-risk clusters (3/5/6)"),
    make_loess_plot(data_5y, v, label, "cluster_risk_detailed"),

    if (nrow(s2$table) > 0) {
      gt_tbl2 <- gt(s2$table) %>%
        cols_label(
          group = "Group",
          n = "N",
          std_slope_per_year = "Std. slope / year",
          delta_5y_std = "Std. Δ over 5 years",
          p_slope_fmt = "p (slope)",
          interpretation = "Interpretation"
        ) %>%
        fmt_number(columns = c(std_slope_per_year, delta_5y_std), decimals = 3)

      tags$div(
        tags$p(tags$strong("Between-group trajectory difference (time × group): "),
               if (!is.na(s2$p_traj)) paste0("p = ", fmt_p(s2$p_traj)) else "Not estimable"),
        HTML(as_raw_html(gt_tbl2))
      )
    }
  )
})

do.call(bslib::navset_tab, tabs)
```

# 7. Session Info

```{r}
sessionInfo()
```
