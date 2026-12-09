# ======================================================================
# STIMULUS FEATURES AND BEHAVIOURAL SENSITIVITY ANALYSES
# ======================================================================
# Required input: dataset_respTask
#
# Stimulus features:
#   - stimulus_frequency_bpm
#   - stimulus_frequency_variability_bpm
#
# Behavioural outcomes:
#   - PLV
#   - mean_relative_phase_deg
#   - WCC_mean_maxCorr
#   - WCC_mean_maxLag_sec
# ======================================================================

library(dplyr)
library(tidyr)
library(nlme)
library(emmeans)
library(readxl)
library(writexl)


# Define paths
path_info_survey <- "C:/Users/Francesco/Desktop/Open data/Data/Final datasets/ParticipantInfoAndSurvey.xlsx"
path_resp_task   <- "C:/Users/Francesco/Desktop/Open data/Data/Final datasets/RespiratorySync_dataset.csv"
output_path_xlsx <- "C:/Users/Francesco/Desktop/Open data/Data/Final datasets/RespSync_FinalDataset.xlsx"

# Load participant information and survey data
info_and_survey <- read_excel(path_info_survey) %>%
  mutate(
    ID        = as.numeric(ID),
    Condition = as.character(Condition),
    group     = as.character(group)
  )

# Load respiratory synchronization task data
respTask <- read.csv(path_resp_task) %>%
  mutate(
    ID        = as.numeric(ID),
    Condition = as.character(Condition),
    group     = as.character(group)
  )


# Harmonise condition labels
respTask <- respTask %>%
  mutate(
    Condition = dplyr::recode(
      Condition,
      "RespSync_LP_data"  = "Resp1_LP",
      "RespSync_HP_data"  = "Resp1_HP",
      "RespSync_HEA_data" = "Resp2_Hea",
      "RespSync_PAT_data" = "Resp2_Pat"
    )
  )

# Merge respiratory task data with participant/survey data
dataset_respTask <- respTask %>%
  full_join(
    info_and_survey,
    by = c("ID", "Condition", "group")
  )

# Clean group labels
dataset_respTask <- dataset_respTask %>%
  mutate(
    group = dplyr::recode(
      group,
      "PAZIENTI"  = "Patients",
      "CONTROLLI" = "Controls"
    )
  )

# Prepare variables
dataset_respTask <- dataset_respTask %>%
  mutate(
    ID        = factor(ID),
    Condition = factor(Condition),
    group     = factor(group, levels = c("Controls", "Patients")),
    gender    = factor(gender),
    age       = as.numeric(age)
  )

options(contrasts = c("contr.sum", "contr.poly"))

behaviour_vars <- c(
  "PLV",
  "mean_relative_phase_deg",
  "WCC_mean_maxCorr",
  "WCC_mean_maxLag_sec"
)

required_vars <- c(
  "ID", "Condition", "group",
  "stimulus_frequency_bpm",
  "stimulus_frequency_variability_bpm",
  behaviour_vars
)

missing_vars <- setdiff(required_vars, names(dataset_respTask))

if (length(missing_vars) > 0) {
  stop(
    "Missing required variables: ",
    paste(missing_vars, collapse = ", ")
  )
}

# ======================================================================
# ANALYSIS FUNCTIONS
# ======================================================================

# Descriptive statistics for stimulus frequency and variability.
summarise_stimulus_features <- function(data) {
  data %>%
    group_by(Condition, group) %>%
    summarise(
      n = n(),
      frequency_mean = mean(stimulus_frequency_bpm),
      frequency_sd = sd(stimulus_frequency_bpm),
      variability_mean = mean(
        stimulus_frequency_variability_bpm
      ),
      variability_sd = sd(
        stimulus_frequency_variability_bpm
      ),
      .groups = "drop"
    )
}


# Welch control-patient comparisons within each stimulus condition.
# The contrast direction is Controls minus Patients.
test_stimulus_features <- function(data) {
  data %>%
    group_by(Condition) %>%
    group_modify(~ {
      controls_frequency <- .x$stimulus_frequency_bpm[
        .x$group == "Controls"
      ]
      patients_frequency <- .x$stimulus_frequency_bpm[
        .x$group == "Patients"
      ]
      
      controls_variability <-
        .x$stimulus_frequency_variability_bpm[
          .x$group == "Controls"
        ]
      patients_variability <-
        .x$stimulus_frequency_variability_bpm[
          .x$group == "Patients"
        ]
      
      if (
        length(controls_frequency) == 0 ||
        length(patients_frequency) == 0
      ) {
        stop("Both groups must be present in every condition.")
      }
      
      frequency_test <- t.test(
        controls_frequency,
        patients_frequency
      )
      
      variability_test <- t.test(
        controls_variability,
        patients_variability
      )
      
      tibble(
        property = c("Frequency", "Variability"),
        controls_mean = c(
          mean(controls_frequency),
          mean(controls_variability)
        ),
        patients_mean = c(
          mean(patients_frequency),
          mean(patients_variability)
        ),
        difference_controls_minus_patients = c(
          mean(controls_frequency) - mean(patients_frequency),
          mean(controls_variability) - mean(patients_variability)
        ),
        t = c(
          unname(frequency_test$statistic),
          unname(variability_test$statistic)
        ),
        df = c(
          unname(frequency_test$parameter),
          unname(variability_test$parameter)
        ),
        p = c(
          frequency_test$p.value,
          variability_test$p.value
        )
      )
    }) %>%
    ungroup()
}


# Fit the original and stimulus-adjusted LMMs for one outcome.
# Both models use the same complete observations.
fit_stimulus_models <- function(outcome, data) {
  d <- data %>%
    filter(complete.cases(
      .data[[outcome]],
      stimulus_frequency_z,
      stimulus_variability_z
    ))
  
  f_original <- as.formula(
    paste(outcome, "~ Condition * group")
  )
  
  f_adjusted <- as.formula(paste(
    outcome,
    "~ Condition * group +",
    "stimulus_frequency_z + stimulus_variability_z"
  ))
  
  m_original <- lme(
    f_original,
    random = ~ 1 | ID,
    data = d,
    method = "REML",
    na.action = na.exclude
  )
  
  m_adjusted <- lme(
    f_adjusted,
    random = ~ 1 | ID,
    data = d,
    method = "REML",
    na.action = na.exclude
  )
  
  list(
    n_observations = nrow(d),
    n_participants = n_distinct(d$ID),
    models = list(
      original = m_original,
      adjusted = m_adjusted
    ),
    anova = list(
      original = anova(m_original, type = "marginal"),
      adjusted = anova(m_adjusted, type = "marginal")
    ),
    contrasts = list(
      group_original = pairs(
        emmeans(m_original, ~ group),
        adjust = "none"
      ),
      group_adjusted = pairs(
        emmeans(m_adjusted, ~ group),
        adjust = "none"
      ),
      group_by_condition_adjusted = pairs(
        emmeans(m_adjusted, ~ group | Condition),
        adjust = "none"
      )
    )
  )
}


# Extract stimulus-property coefficients and original/adjusted group effects.
summarise_stimulus_models <- function(results, outcome_order) {
  property_terms <- c(
    Frequency = "stimulus_frequency_z",
    Variability = "stimulus_variability_z"
  )
  
  property_results <- bind_rows(
    lapply(names(results), function(outcome) {
      tt <- summary(results[[outcome]]$models$adjusted)$tTable
      terms <- unname(property_terms)
      
      tibble(
        outcome = outcome,
        property = names(property_terms),
        estimate = tt[terms, "Value"],
        SE = tt[terms, "Std.Error"],
        df = tt[terms, "DF"],
        t = tt[terms, "t-value"],
        p = tt[terms, "p-value"]
      )
    })
  ) %>%
    mutate(
      # Eight tests: four outcomes x two stimulus properties.
      p_BH = p.adjust(p, method = "BH"),
      outcome = factor(outcome, levels = outcome_order),
      property = factor(
        property,
        levels = c("Frequency", "Variability")
      )
    ) %>%
    arrange(outcome, property)
  
  group_robustness <- bind_rows(
    lapply(names(results), function(outcome) {
      
      bind_rows(
        as.data.frame(
          results[[outcome]]$contrasts$group_original
        ) %>%
          mutate(
            outcome = outcome,
            model = "Original"
          ),
        
        as.data.frame(
          results[[outcome]]$contrasts$group_adjusted
        ) %>%
          mutate(
            outcome = outcome,
            model = "Adjusted"
          )
      )
    })
  ) %>%
    transmute(
      outcome,
      model,
      contrast,
      estimate,
      SE,
      df,
      t = t.ratio,
      p_raw = p.value
    ) %>%
    mutate(
      domain = dplyr::case_when(
        outcome %in% c(
          "PLV",
          "WCC_mean_maxCorr"
        ) ~ "Strength",
        
        outcome %in% c(
          "mean_relative_phase_deg",
          "WCC_mean_maxLag_sec"
        ) ~ "Timing",
        
        TRUE ~ NA_character_
      )
    ) %>%
    group_by(
      model,
      domain
    ) %>%
    mutate(
      p_holm = p.adjust(
        p_raw,
        method = "holm"
      )
    ) %>%
    ungroup() %>%
    mutate(
      outcome = factor(
        outcome,
        levels = outcome_order
      ),
      
      model = factor(
        model,
        levels = c(
          "Original",
          "Adjusted"
        )
      )
    ) %>%
    arrange(
      outcome,
      model
    )
  
  list(
    property_results = property_results,
    group_robustness = group_robustness
  )
}


# ======================================================================
# PREDICTABILITY: HP VERSUS LP
# ======================================================================

respTask_predictability <- dataset_respTask %>%
  filter(
    Condition %in% c("Resp1_HP", "Resp1_LP"),
    group %in% c("Controls", "Patients")
  ) %>%
  mutate(
    ID = factor(ID),
    Condition = factor(
      Condition,
      levels = c("Resp1_HP", "Resp1_LP")
    ),
    group = factor(
      group,
      levels = c("Controls", "Patients")
    )
  ) %>%
  filter(complete.cases(
    stimulus_frequency_bpm,
    stimulus_frequency_variability_bpm
  )) %>%
  group_by(Condition) %>%
  mutate(
    # Within-condition standardisation retains patient-control differences.
    stimulus_frequency_z = as.numeric(
      scale(stimulus_frequency_bpm)
    ),
    stimulus_variability_z = as.numeric(
      scale(stimulus_frequency_variability_bpm)
    )
  ) %>%
  ungroup()


# Condition-specific descriptives and patient-control comparisons.
predictability_stimulus_summary <-
  summarise_stimulus_features(respTask_predictability)

predictability_stimulus_tests <-
  test_stimulus_features(respTask_predictability)

# Correlation between frequency and variability within each condition.
predictability_stimulus_correlations <-
  respTask_predictability %>%
  group_by(Condition) %>%
  summarise(
    n = n(),
    r_frequency_variability = cor(
      stimulus_frequency_bpm,
      stimulus_frequency_variability_bpm,
      use = "complete.obs"
    ),
    .groups = "drop"
  )

# Behavioural sensitivity models
predictability_results <- setNames(
  lapply(
    behaviour_vars,
    fit_stimulus_models,
    data = respTask_predictability
  ),
  behaviour_vars
)

predictability_tables <- summarise_stimulus_models(
  predictability_results,
  behaviour_vars
)

predictability_tables


# Full results for all stimulus-adjusted predictability models
for (outcome in behaviour_vars) {
  
  cat("\n\n============================================\n")
  cat("ADJUSTED MODEL:", outcome, "\n")
  cat("============================================\n")
  
  model <- predictability_results[[outcome]]$models$adjusted
  
  print(summary(model))
  print(anova(model, type = "marginal"))
  print(emmeans(model, ~ Condition * group))
  print(pairs(emmeans(model, ~ Condition | group), adjust = "holm"))
  print(pairs(emmeans(model, ~ group | Condition), adjust = "holm"))
}

# ======================================================================
# SOCIAL BIAS: HEA VERSUS PAT
# ======================================================================

respTask_bias <- dataset_respTask %>%
  filter(
    Condition %in% c("Resp2_Hea", "Resp2_Pat"),
    group %in% c("Controls", "Patients")
  ) %>%
  mutate(
    ID = factor(ID),
    Condition = factor(
      Condition,
      levels = c("Resp2_Hea", "Resp2_Pat")
    ),
    group = factor(
      group,
      levels = c("Controls", "Patients")
    )
  )


# Confirm that HEA and PAT used the same stimulus within each participant.
bias_stimulus_check <- respTask_bias %>%
  group_by(ID) %>%
  summarise(
    n_frequency = n_distinct(
      stimulus_frequency_bpm,
      na.rm = TRUE
    ),
    n_variability = n_distinct(
      stimulus_frequency_variability_bpm,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

if (any(
  bias_stimulus_check$n_frequency > 1 |
  bias_stimulus_check$n_variability > 1
)) {
  stop("Stimulus properties differ between HEA and PAT within ID.")
}


# Retain one shared HEA/PAT stimulus profile per participant.
bias_stimulus <- respTask_bias %>%
  select(
    ID,
    group,
    stimulus_frequency_bpm,
    stimulus_frequency_variability_bpm
  ) %>%
  filter(complete.cases(
    stimulus_frequency_bpm,
    stimulus_frequency_variability_bpm
  )) %>%
  distinct()

if (anyDuplicated(bias_stimulus$ID)) {
  stop("More than one bias stimulus profile was found within ID.")
}


# Add one reporting level so the same summary/test functions can be reused.
bias_stimulus_reporting <- bias_stimulus %>%
  mutate(Condition = "Resp2_Hea_Pat")

bias_stimulus_summary <-
  summarise_stimulus_features(bias_stimulus_reporting)

bias_stimulus_tests <-
  test_stimulus_features(bias_stimulus_reporting)

bias_stimulus_correlation <- cor(
  bias_stimulus$stimulus_frequency_bpm,
  bias_stimulus$stimulus_frequency_variability_bpm,
  use = "complete.obs"
)


# Standardise once across participants and assign identical values to HEA/PAT.
bias_stimulus <- bias_stimulus %>%
  mutate(
    stimulus_frequency_z = as.numeric(
      scale(stimulus_frequency_bpm)
    ),
    stimulus_variability_z = as.numeric(
      scale(stimulus_frequency_variability_bpm)
    )
  )

respTask_bias <- respTask_bias %>%
  left_join(
    bias_stimulus %>%
      select(
        ID,
        stimulus_frequency_z,
        stimulus_variability_z
      ),
    by = "ID"
  )


# Behavioural sensitivity models.
bias_results <- setNames(
  lapply(
    behaviour_vars,
    fit_stimulus_models,
    data = respTask_bias
  ),
  behaviour_vars
)

bias_tables <- summarise_stimulus_models(
  bias_results,
  behaviour_vars
)


# Full results for all stimulus-adjusted bias models
for (outcome in behaviour_vars) {
  
  cat("\n\n============================================\n")
  cat("ADJUSTED MODEL:", outcome, "\n")
  cat("============================================\n")
  
  model <- bias_results[[outcome]]$models$adjusted
  
  print(summary(model))
  print(anova(model, type = "marginal"))
  print(emmeans(model, ~ Condition * group))
  print(pairs(emmeans(model, ~ Condition | group), adjust = "holm"))
  print(pairs(emmeans(model, ~ group | Condition), adjust = "holm"))
}


# ======================================================================
# TABLE S2: STIMULUS DESCRIPTIVES AND GROUP COMPARISONS
# ======================================================================

stimulus_descriptives <- bind_rows(
  predictability_stimulus_summary %>%
    mutate(manipulation = "Predictability", .before = 1),
  bias_stimulus_summary %>%
    mutate(manipulation = "Social bias", .before = 1)
) %>%
  mutate(Condition = as.character(Condition))

stimulus_group_tests <- bind_rows(
  predictability_stimulus_tests %>%
    mutate(manipulation = "Predictability", .before = 1),
  bias_stimulus_tests %>%
    mutate(manipulation = "Social bias", .before = 1)
) %>%
  mutate(Condition = as.character(Condition))


# Numeric reporting table
table_s2_numeric <- stimulus_descriptives %>%
  pivot_wider(
    names_from = group,
    values_from = c(
      n,
      frequency_mean,
      frequency_sd,
      variability_mean,
      variability_sd
    ),
    names_glue = "{.value}_{group}"
  ) %>%
  left_join(
    stimulus_group_tests %>%
      select(manipulation, Condition, property, p) %>%
      pivot_wider(
        names_from = property,
        values_from = p,
        names_prefix = "p_"
      ),
    by = c("manipulation", "Condition")
  ) %>%
  mutate(
    manipulation = factor(
      manipulation,
      levels = c("Predictability", "Social bias")
    ),
    Condition = factor(
      Condition,
      levels = c(
        "Resp1_HP",
        "Resp1_LP",
        "Resp2_Hea_Pat"
      ),
      labels = c(
        "High predictability",
        "Low predictability",
        "Shared HEA/PAT stimulus"
      )
    )
  ) %>%
  arrange(manipulation, Condition)


# Manuscript-formatted version 
format_p <- function(p) {
  ifelse(
    p < .001,
    "<.001",
    sub("^0", "", sprintf("%.3f", p))
  )
}

table_s2 <- table_s2_numeric %>%
  transmute(
    Manipulation = as.character(manipulation),
    Condition = as.character(Condition),
    `n, C/P` = paste0(n_Controls, "/", n_Patients),
    `Frequency, controls M (SD)` = sprintf(
      "%.2f (%.2f)",
      frequency_mean_Controls,
      frequency_sd_Controls
    ),
    `Frequency, patients M (SD)` = sprintf(
      "%.2f (%.2f)",
      frequency_mean_Patients,
      frequency_sd_Patients
    ),
    `Frequency p` = format_p(p_Frequency),
    `Variability, controls M (SD)` = sprintf(
      "%.2f (%.2f)",
      variability_mean_Controls,
      variability_sd_Controls
    ),
    `Variability, patients M (SD)` = sprintf(
      "%.2f (%.2f)",
      variability_mean_Patients,
      variability_sd_Patients
    ),
    `Variability p` = format_p(p_Variability)
  )


# ======================================================================
# COMMON-SLOPE CHECKS
# ======================================================================

# Test whether stimulus-property slopes vary by condition or group.
# ML is used because these are fixed-effect model comparisons.
check_common_slopes <- function(outcome, data) {
  d <- data %>%
    filter(complete.cases(
      .data[[outcome]],
      stimulus_frequency_z,
      stimulus_variability_z
    ))
  
  f_common <- as.formula(paste(
    outcome,
    "~ Condition * group +",
    "stimulus_frequency_z + stimulus_variability_z"
  ))
  
  f_condition <- as.formula(paste(
    outcome,
    "~ Condition * group +",
    "Condition * stimulus_frequency_z +",
    "Condition * stimulus_variability_z"
  ))
  
  f_group <- as.formula(paste(
    outcome,
    "~ Condition * group +",
    "stimulus_frequency_z + stimulus_variability_z +",
    "group:stimulus_frequency_z +",
    "group:stimulus_variability_z"
  ))
  
  m_common <- lme(
    f_common,
    random = ~ 1 | ID,
    data = d,
    method = "ML",
    na.action = na.exclude
  )
  
  m_condition <- lme(
    f_condition,
    random = ~ 1 | ID,
    data = d,
    method = "ML",
    na.action = na.exclude
  )
  
  m_group <- lme(
    f_group,
    random = ~ 1 | ID,
    data = d,
    method = "ML",
    na.action = na.exclude
  )
  
  tibble(
    outcome = outcome,
    condition_moderation_p =
      anova(m_common, m_condition)$`p-value`[2],
    group_moderation_p =
      anova(m_common, m_group)$`p-value`[2]
  )
}


run_slope_checks <- function(data) {
  bind_rows(
    lapply(
      behaviour_vars,
      check_common_slopes,
      data = data
    )
  ) %>%
    mutate(
      # Four outcome-level tests for each type of moderation.
      condition_moderation_p_BH = p.adjust(
        condition_moderation_p,
        method = "BH"
      ),
      group_moderation_p_BH = p.adjust(
        group_moderation_p,
        method = "BH"
      )
    )
}


predictability_slope_checks <- run_slope_checks(
  respTask_predictability
)

bias_slope_checks <- run_slope_checks(
  respTask_bias
)


# ======================================================================
# FOLLOW-UP: PREDICTABILITY WCC PEAK CORRELATION
# ======================================================================
# The common-slope check identified condition-dependent stimulus-property
# associations for WCC peak correlation. This model estimates those slopes.

pred_wcc_data <- respTask_predictability %>%
  filter(complete.cases(
    WCC_mean_maxCorr,
    stimulus_frequency_z,
    stimulus_variability_z
  ))

m_pred_wcccorr_condition <- lme(
  WCC_mean_maxCorr ~
    Condition * group +
    Condition * stimulus_frequency_z +
    Condition * stimulus_variability_z,
  random = ~ 1 | ID,
  data = pred_wcc_data,
  method = "REML",
  na.action = na.exclude
)

pred_wcc_frequency_slopes <- emtrends(
  m_pred_wcccorr_condition,
  ~ Condition,
  var = "stimulus_frequency_z"
)

pred_wcc_variability_slopes <- emtrends(
  m_pred_wcccorr_condition,
  ~ Condition,
  var = "stimulus_variability_z"
)


# Four condition-specific slopes, Holm-corrected.
pred_wcc_simple_slopes <- bind_rows(
  as.data.frame(test(pred_wcc_frequency_slopes)) %>%
    transmute(
      Condition,
      property = "Frequency",
      estimate = stimulus_frequency_z.trend,
      SE,
      df,
      t = t.ratio,
      p = p.value
    ),
  as.data.frame(test(pred_wcc_variability_slopes)) %>%
    transmute(
      Condition,
      property = "Variability",
      estimate = stimulus_variability_z.trend,
      SE,
      df,
      t = t.ratio,
      p = p.value
    )
) %>%
  mutate(p_Holm = p.adjust(p, method = "holm"))


# Tests of whether frequency and variability slopes differ between HP/LP.
pred_wcc_slope_differences <- bind_rows(
  as.data.frame(pairs(pred_wcc_frequency_slopes)) %>%
    mutate(property = "Frequency"),
  as.data.frame(pairs(pred_wcc_variability_slopes)) %>%
    mutate(property = "Variability")
) %>%
  transmute(
    property,
    contrast,
    estimate,
    SE,
    df,
    t = t.ratio,
    p = p.value
  ) %>%
  mutate(p_Holm = p.adjust(p, method = "holm"))


pred_wcc_group_adjusted <- pairs(
  emmeans(m_pred_wcccorr_condition, ~ group),
  adjust = "none"
)


# ======================================================================
# REPORTING OUTPUTS
# ======================================================================

# Stimulus features and Table S2
print(predictability_stimulus_summary)
print(predictability_stimulus_tests)
print(bias_stimulus_summary)
print(bias_stimulus_tests)
print(table_s2)

# Stimulus-property correlations
print(predictability_stimulus_correlations)
print(bias_stimulus_correlation)

# Behavioural sensitivity analyses
print(predictability_tables)
print(bias_tables)

# Common-slope checks and required follow-up
print(predictability_slope_checks)
print(bias_slope_checks)
print(anova(m_pred_wcccorr_condition, type = "marginal"))
print(pred_wcc_simple_slopes)
print(pred_wcc_slope_differences)
print(pred_wcc_group_adjusted)

# Full model output remains available, for example:
# predictability_results$PLV$anova$original
# predictability_results$PLV$anova$adjusted
# predictability_results$PLV$contrasts$group_by_condition_adjusted
# bias_results$PLV$anova$original
# bias_results$PLV$anova$adjusted
# bias_results$PLV$contrasts$group_by_condition_adjusted




# =============================================================
# ANTIPSYCHOTIC MEDICATION SENSITIVITY ANALYSIS
# Behavioural respiratory synchronization
# =============================================================

# Patient-only sensitivity analysis of antipsychotic dosage
# CPZE main effect: association with the outcome averaged across conditions
# Condition x CPZE: association between dosage and the experimental condition effect

data_path <- "C:/Users/Francesco/Desktop/Open Data/Data"
path_cpz <- file.path(data_path, "chlorpromazine.xlsx")
path_behaviour <- file.path(data_path, "Final datasets", "RespSync_FinalDataset.xlsx")
path_output <- file.path(data_path, "Final datasets", "CPZE_behavioural_sensitivity.xlsx")

# Load and clean chlorpromazine-equivalent doses
cpz_raw <- read_excel(path_cpz)

cpz_data <- cpz_raw %>%
  transmute(
    ID = as.numeric(ID),
    cpze_mg_day = suppressWarnings(as.numeric(gsub(",", ".", trimws(`CPZ (mg/day)`), fixed = TRUE)))
  )

# Stop if CPZE values could not be converted or IDs are duplicated
if (any(is.na(cpz_data$ID))) stop("Missing or invalid IDs in the CPZE dataset.")
if (any(is.na(cpz_data$cpze_mg_day))) stop("Some CPZE values could not be converted to numeric.")
if (anyDuplicated(cpz_data$ID)) stop("Duplicated patient IDs found in the CPZE dataset.")

# Load the final behavioural dataset
dataset_respTask <- read_excel(path_behaviour) %>%
  mutate(ID = as.numeric(ID), Condition = as.character(Condition), group = as.character(group))

# Check that every behavioural patient has a corresponding CPZE value
behaviour_patient_ids <- dataset_respTask %>% filter(group == "Patients") %>% distinct(ID)
patients_without_cpze <- anti_join(behaviour_patient_ids, cpz_data, by = "ID")
cpze_without_behaviour <- anti_join(cpz_data, behaviour_patient_ids, by = "ID")

if (nrow(patients_without_cpze) > 0) {
  print(patients_without_cpze)
  stop("Some behavioural patients do not have CPZE information.")
}

# Merge CPZE data with the patient group only and standardize dosage
dataset_medication <- dataset_respTask %>%
  filter(group == "Patients") %>%
  left_join(cpz_data, by = "ID") %>%
  mutate(cpze_z = as.numeric(scale(cpze_mg_day)))

# Summarize antipsychotic dosage at the participant level
cpze_summary <- cpz_data %>%
  summarise(
    n = sum(!is.na(cpze_mg_day)),
    mean = mean(cpze_mg_day),
    sd = sd(cpze_mg_day),
    median = median(cpze_mg_day),
    q1 = unname(quantile(cpze_mg_day, 0.25)),
    q3 = unname(quantile(cpze_mg_day, 0.75)),
    min = min(cpze_mg_day),
    max = max(cpze_mg_day)
  )

print(cpze_summary, digits = 7)

# Effect-code the conditions:
# Predictability: -0.5 = HP, +0.5 = LP, so the contrast is LP - HP
# Social bias: -0.5 = Healthy bias, +0.5 = Patient bias, so the contrast is Patient - Healthy
dataset_medication <- dataset_medication %>%
  mutate(
    manipulation = case_when(
      Condition %in% c("Resp1_HP", "Resp1_LP") ~ "Predictability",
      Condition %in% c("Resp2_Hea", "Resp2_Pat") ~ "Social bias",
      TRUE ~ NA_character_
    ),
    condition_c = case_when(
      Condition == "Resp1_HP" ~ -0.5,
      Condition == "Resp1_LP" ~  0.5,
      Condition == "Resp2_Hea" ~ -0.5,
      Condition == "Resp2_Pat" ~  0.5,
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(manipulation), !is.na(condition_c))

behavioural_outcomes <- c(
  "PLV",
  "mean_relative_phase_deg",
  "WCC_mean_maxCorr",
  "WCC_mean_maxLag_sec"
)

# Fit one patient-only model for each manipulation and outcome
run_cpze_model <- function(data, outcome_name, manipulation_name) {
  
  data_model <- data %>%
    dplyr::filter(manipulation == manipulation_name) %>%
    tidyr::drop_na(dplyr::all_of(c(outcome_name, "cpze_z", "condition_c")))
  
  # CPZE association averaged across conditions
  model_formula <- stats::as.formula(
    paste0(outcome_name, " ~ condition_c + cpze_z")
  )
  
  model <- nlme::lme(
    fixed = model_formula,
    random = ~ 1 | ID,
    data = data_model,
    method = "REML",
    na.action = na.omit,
    control = nlme::lmeControl(opt = "optim")
  )
  
  coefficient_table <- as.data.frame(summary(model)$tTable) %>%
    tibble::rownames_to_column("term")
  
  anova_table <- as.data.frame(anova(model, type = "marginal")) %>%
    tibble::rownames_to_column("term")
  
  results <- coefficient_table %>%
    dplyr::filter(term == "cpze_z") %>%
    dplyr::transmute(
      manipulation = manipulation_name,
      outcome = outcome_name,
      n_subjects = dplyr::n_distinct(data_model$ID),
      n_observations = nrow(data_model),
      estimate = Value,
      standard_error = Std.Error,
      t_value = `t-value`
    ) %>%
    dplyr::bind_cols(
      anova_table %>%
        dplyr::filter(term == "cpze_z") %>%
        dplyr::transmute(
          numerator_df = numDF,
          denominator_df = denDF,
          F_value = `F-value`,
          p_value = `p-value`
        )
    )
  
  list(model = model, results = results, data = data_model)
}


# Run models for both manipulations and all four outcomes
analysis_grid <- expand.grid(
  manipulation = c("Predictability", "Social bias"),
  outcome = behavioural_outcomes,
  stringsAsFactors = FALSE
)

medication_models <- vector("list", nrow(analysis_grid))

for (i in seq_len(nrow(analysis_grid))) {
  medication_models[[i]] <- run_cpze_model(
    data = dataset_medication,
    outcome_name = analysis_grid$outcome[i],
    manipulation_name = analysis_grid$manipulation[i]
  )
}

names(medication_models) <- paste(
  analysis_grid$manipulation,
  analysis_grid$outcome,
  sep = "__"
)


# Combine results and correct the eight CPZE tests
cpze_final_results <- dplyr::bind_rows(
  lapply(medication_models, function(x) x$results)
) %>%
  dplyr::mutate(
    outcome_label = dplyr::recode(
      outcome,
      "PLV" = "PLV",
      "mean_relative_phase_deg" = "Mean relative phase",
      "WCC_mean_maxCorr" = "WCC peak correlation",
      "WCC_mean_maxLag_sec" = "WCC peak lag"
    ),
    n_tests = dplyr::n(),
    p_fdr = stats::p.adjust(p_value, method = "BH")
  ) %>%
  dplyr::select(
    manipulation, outcome, outcome_label,
    estimate, standard_error,
    numerator_df, denominator_df,
    t_value, F_value, p_value, p_fdr,
    n_tests, n_subjects, n_observations
  ) %>%
  dplyr::arrange(p_fdr)


cpze_final_results %>%
  tibble::as_tibble() %>%
  print(n = Inf, width = Inf)