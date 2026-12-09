######################################################
#                                                    #
#            BODY-BRAIN-BEHAVIOUR ANALYSIS           #
#                                                    #
######################################################

# Written by Francesco Bubbico 
# Last updated: June 2026

library(readxl)
library(readr)
library(dplyr)
library(nlme)
library(emmeans)
library(ggplot2)
library(tidyr)
library(ggrain)
library(tibble)


############################################################
# Stimulus-property sensitivity analysis functions
############################################################

# Load custom analysis functions
source("C:/Users/Francesco/Desktop/Open Data/Code/BodyBrain_Analysis_Functions.R")

# Load respiratory synchronization dataset
data_respSync <- read_excel(
  "C:/Users/Francesco/Desktop/Open Data/Data/Final datasets/RespSync_FinalDataset.xlsx"
)

# Prepare variables
data_respSync <- data_respSync %>%
  rename(
    subjectID = ID,
    condition = Condition
  ) %>%
  mutate(
    group = dplyr::recode(
      group,
      "Controls" = "controls",
      "Patients" = "patients"
    ),
    condition = dplyr::recode(
      condition,
      "Resp1_LP"  = "lp",
      "Resp1_HP"  = "hp",
      "Resp2_Pat" = "pat",
      "Resp2_Hea" = "hea"
    ),
    subjectID = factor(subjectID),
    condition = factor(condition),
    group = factor(group)
  )

# Set contrast
options(contrasts = c("contr.sum", "contr.poly"))

############################################################
# FUNCTION: GLOBAL TE–BEHAVIOUR STIMULUS SENSITIVITY ANALYSIS
############################################################

# Z-standardisation that preserves missing values
z_score <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

run_global_te_behaviour_stimulus_sensitivity <- function(
    data,
    cond_setup,
    performance_vars_global) {
  
  required_stimulus_vars <- c(
    "stimulus_frequency_z",
    "stimulus_variability_z"
  )
  
  missing_vars <- setdiff(
    required_stimulus_vars,
    names(data)
  )
  
  if (length(missing_vars) > 0) {
    stop(
      "Missing stimulus variables: ",
      paste(missing_vars, collapse = ", ")
    )
  }
  
  data_global_all <- data %>%
    dplyr::filter(
      electrode == "GLOBAL",
      condition %in% cond_setup$levels
    ) %>%
    dplyr::mutate(
      TE = as.numeric(metricValue),
      
      stimulus_frequency_z =
        as.numeric(stimulus_frequency_z),
      
      stimulus_variability_z =
        as.numeric(stimulus_variability_z),
      
      subjectID = factor(subjectID),
      
      group = relevel(
        factor(group),
        ref = "controls"
      ),
      
      condition = relevel(
        factor(
          condition,
          levels = cond_setup$levels
        ),
        ref = cond_setup$ref
      ),
      
      interaction = factor(interaction),
      metricVar = factor(metricVar)
    ) %>%
    add_interaction_type() %>%
    droplevels()
  
  global_results <- tibble::tibble()
  
  for (performance_var in performance_vars_global) {
    
    tmp_data <- data_global_all %>%
      dplyr::mutate(
        performance =
          as.numeric(.data[[performance_var]])
      )
    
    combos <- tmp_data %>%
      dplyr::distinct(
        interaction,
        metricVar,
        interaction_type
      )
    
    for (i in seq_len(nrow(combos))) {
      
      b  <- combos$interaction[i]
      mv <- combos$metricVar[i]
      it <- combos$interaction_type[i]
      
      # Complete cases are selected before standardisation.
      # Original and adjusted models therefore use identical data.
      dat_tmp <- tmp_data %>%
        dplyr::filter(
          interaction == b,
          metricVar == mv
        ) %>%
        tidyr::drop_na(
          TE,
          performance,
          stimulus_frequency_z,
          stimulus_variability_z,
          subjectID,
          group,
          condition
        ) %>%
        dplyr::mutate(
          TE_z = as.numeric(scale(TE)),
          performance_z =
            as.numeric(scale(performance))
        ) %>%
        droplevels()
      
      if (
        dplyr::n_distinct(dat_tmp$subjectID) < 5 ||
        dplyr::n_distinct(dat_tmp$group) < 2 ||
        dplyr::n_distinct(dat_tmp$condition) < 2 ||
        is.na(stats::sd(dat_tmp$TE, na.rm = TRUE)) ||
        stats::sd(dat_tmp$TE, na.rm = TRUE) == 0 ||
        is.na(stats::sd(
          dat_tmp$performance,
          na.rm = TRUE
        )) ||
        stats::sd(
          dat_tmp$performance,
          na.rm = TRUE
        ) == 0
      ) {
        next
      }
      
      original_general <- tryCatch(
        nlme::lme(
          performance_z ~
            TE_z +
            group +
            condition,
          
          random = ~ 1 | subjectID,
          data = dat_tmp,
          method = "REML",
          na.action = na.exclude
        ),
        error = function(e) NULL
      )
      
      original_group <- tryCatch(
        nlme::lme(
          performance_z ~
            TE_z * group +
            condition,
          
          random = ~ 1 | subjectID,
          data = dat_tmp,
          method = "REML",
          na.action = na.exclude
        ),
        error = function(e) NULL
      )
      
      original_condition <- tryCatch(
        nlme::lme(
          performance_z ~
            TE_z * condition +
            group,
          
          random = ~ 1 | subjectID,
          data = dat_tmp,
          method = "REML",
          na.action = na.exclude
        ),
        error = function(e) NULL
      )
      
      adjusted_general <- tryCatch(
        nlme::lme(
          performance_z ~
            TE_z +
            group +
            condition +
            stimulus_frequency_z +
            stimulus_variability_z,
          
          random = ~ 1 | subjectID,
          data = dat_tmp,
          method = "REML",
          na.action = na.exclude
        ),
        error = function(e) NULL
      )
      
      adjusted_group <- tryCatch(
        nlme::lme(
          performance_z ~
            TE_z * group +
            condition +
            stimulus_frequency_z +
            stimulus_variability_z,
          
          random = ~ 1 | subjectID,
          data = dat_tmp,
          method = "REML",
          na.action = na.exclude
        ),
        error = function(e) NULL
      )
      
      adjusted_condition <- tryCatch(
        nlme::lme(
          performance_z ~
            TE_z * condition +
            group +
            stimulus_frequency_z +
            stimulus_variability_z,
          
          random = ~ 1 | subjectID,
          data = dat_tmp,
          method = "REML",
          na.action = na.exclude
        ),
        error = function(e) NULL
      )
      
      extract_lme_term <- function(
    model,
    target_pattern,
    question_label,
    model_label) {
        
        if (is.null(model)) return(NULL)
        
        tab <- summary(model)$tTable
        
        target_row <- grep(
          target_pattern,
          rownames(tab),
          value = TRUE
        )
        
        if (length(target_row) == 0) {
          return(NULL)
        }
        
        target_row <- target_row[1]
        
        data.frame(
          model = model_label,
          question = question_label,
          interaction = as.character(b),
          interaction_type = as.character(it),
          metricVar = as.character(mv),
          performance_var = performance_var,
          term = target_row,
          n_observations = nrow(dat_tmp),
          n_subjects =
            dplyr::n_distinct(dat_tmp$subjectID),
          beta = tab[target_row, "Value"],
          se = tab[target_row, "Std.Error"],
          t = tab[target_row, "t-value"],
          p = tab[target_row, "p-value"],
          stringsAsFactors = FALSE
        )
      }
      
      global_results <- dplyr::bind_rows(
        global_results,
        
        extract_lme_term(
          original_general,
          "^TE_z$",
          "global_general_TE_performance_association",
          "Original_complete_case"
        ),
        
        extract_lme_term(
          original_group,
          "TE_z:group",
          "global_group_interaction",
          "Original_complete_case"
        ),
        
        extract_lme_term(
          original_condition,
          "TE_z:condition",
          "global_condition_interaction",
          "Original_complete_case"
        ),
        
        extract_lme_term(
          adjusted_general,
          "^TE_z$",
          "global_general_TE_performance_association",
          "Stimulus_adjusted"
        ),
        
        extract_lme_term(
          adjusted_group,
          "TE_z:group",
          "global_group_interaction",
          "Stimulus_adjusted"
        ),
        
        extract_lme_term(
          adjusted_condition,
          "TE_z:condition",
          "global_condition_interaction",
          "Stimulus_adjusted"
        )
      )
    }
  }
  
  global_results <- global_results %>%
    dplyr::group_by(
      model,
      question,
      performance_var,
      metricVar
    ) %>%
    dplyr::mutate(
      p_fdr = p.adjust(p, method = "fdr")
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(
      model,
      question,
      performance_var,
      metricVar,
      p
    )
  
  global_results
}

############################################################
# FUNCTION: STIMULUS-ADJUSTED GLOBAL LMMs
############################################################

run_global_lmms_stimulus_adjusted <- function(
    data,
    cond_setup,
    output_dir = NULL,
    prefix = "GLOBAL_adjusted") {
  
  required_vars <- c(
    "stimulus_frequency_z",
    "stimulus_variability_z"
  )
  
  missing_vars <- setdiff(required_vars, names(data))
  
  if (length(missing_vars) > 0) {
    stop(
      "Missing stimulus variables: ",
      paste(missing_vars, collapse = ", ")
    )
  }
  
  dat_g <- data %>%
    dplyr::filter(
      electrode == "GLOBAL",
      condition %in% cond_setup$levels
    ) %>%
    dplyr::mutate(
      metricValue = as.numeric(metricValue),
      
      stimulus_frequency_z =
        as.numeric(stimulus_frequency_z),
      
      stimulus_variability_z =
        as.numeric(stimulus_variability_z),
      
      subjectID = factor(subjectID),
      
      condition = relevel(
        factor(
          condition,
          levels = cond_setup$levels
        ),
        ref = cond_setup$ref
      ),
      
      group = relevel(
        factor(group),
        ref = "controls"
      ),
      
      interaction = factor(interaction),
      metricVar = factor(metricVar),
      
      age = as.numeric(age),
      gender = factor(gender)
    ) %>%
    add_interaction_type() %>%
    droplevels()
  
  combos <- dat_g %>%
    dplyr::distinct(
      interaction,
      metricVar,
      interaction_type
    )
  
  results_global <- tibble::tibble()
  posthoc_global <- tibble::tibble()
  
  for (i in seq_len(nrow(combos))) {
    
    b  <- combos$interaction[i]
    mv <- combos$metricVar[i]
    it <- combos$interaction_type[i]
    
    df <- dat_g %>%
      dplyr::filter(
        interaction == b,
        metricVar == mv
      ) %>%
      tidyr::drop_na(
        metricValue,
        condition,
        group,
        subjectID,
        stimulus_frequency_z,
        stimulus_variability_z
      ) %>%
      droplevels()
    
    if (
      dplyr::n_distinct(df$condition) < 2 ||
      dplyr::n_distinct(df$group) < 2 ||
      dplyr::n_distinct(df$subjectID) < 5
    ) {
      next
    }
    
    model <- tryCatch(
      nlme::lme(
        metricValue ~
          condition * group +
          stimulus_frequency_z +
          stimulus_variability_z,
        
        random = ~ 1 | subjectID,
        data = df,
        method = "REML",
        na.action = na.exclude
      ),
      
      error = function(e) {
        warning(
          "Model failed for ",
          as.character(b),
          " / ",
          as.character(mv),
          ": ",
          conditionMessage(e)
        )
        
        NULL
      }
    )
    
    if (is.null(model)) next
    
    aov_tab <- anova(
      model,
      type = "marginal"
    )
    
    target_terms <- c(
      "condition",
      "group",
      "condition:group"
    )
    
    target_terms <- target_terms[
      target_terms %in% rownames(aov_tab)
    ]
    
    tmp_results <- tibble::tibble(
      electrode = "GLOBAL",
      interaction = as.character(b),
      interaction_type = as.character(it),
      metricVar = as.character(mv),
      effect = target_terms,
      
      n_observations = nrow(df),
      
      n_subjects =
        dplyr::n_distinct(df$subjectID),
      
      numDF =
        aov_tab[target_terms, "numDF"],
      
      denDF =
        aov_tab[target_terms, "denDF"],
      
      F_value =
        aov_tab[target_terms, "F-value"],
      
      p =
        aov_tab[target_terms, "p-value"]
    )
    
    results_global <- dplyr::bind_rows(
      results_global,
      tmp_results
    )
    
    sig_terms_unc <- target_terms[
      aov_tab[target_terms, "p-value"] < 0.05
    ]
    
    if ("condition" %in% sig_terms_unc) {
      
      tmp_cond <- as.data.frame(
        emmeans::contrast(
          emmeans::emmeans(
            model,
            ~ condition
          ),
          method = "pairwise",
          adjust = "holm"
        )
      ) %>%
        tibble::as_tibble() %>%
        dplyr::mutate(
          electrode = "GLOBAL",
          interaction = as.character(b),
          interaction_type = as.character(it),
          metricVar = as.character(mv),
          effect = "condition"
        )
      
      posthoc_global <- dplyr::bind_rows(
        posthoc_global,
        tmp_cond
      )
    }
    
    if ("group" %in% sig_terms_unc) {
      
      tmp_group <- as.data.frame(
        emmeans::contrast(
          emmeans::emmeans(
            model,
            ~ group
          ),
          method = "pairwise",
          adjust = "holm"
        )
      ) %>%
        tibble::as_tibble() %>%
        dplyr::mutate(
          electrode = "GLOBAL",
          interaction = as.character(b),
          interaction_type = as.character(it),
          metricVar = as.character(mv),
          effect = "group"
        )
      
      posthoc_global <- dplyr::bind_rows(
        posthoc_global,
        tmp_group
      )
    }
    
    if ("condition:group" %in% sig_terms_unc) {
      
      tmp_inter <- as.data.frame(
        emmeans::contrast(
          emmeans::emmeans(
            model,
            ~ condition | group
          ),
          method = "pairwise",
          adjust = "holm"
        )
      ) %>%
        tibble::as_tibble() %>%
        dplyr::mutate(
          electrode = "GLOBAL",
          interaction = as.character(b),
          interaction_type = as.character(it),
          metricVar = as.character(mv),
          effect = "condition:group"
        )
      
      posthoc_global <- dplyr::bind_rows(
        posthoc_global,
        tmp_inter
      )
    }
  }
  
  # FDR correction
  #
  # Same correction structure as original analysis:
  # separately for each fixed effect and TE estimator
  results_global <- results_global %>%
    dplyr::group_by(
      effect,
      metricVar
    ) %>%
    dplyr::mutate(
      p_fdr = p.adjust(
        p,
        method = "fdr"
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(
      effect,
      metricVar,
      p
    )
  
  sig_fdr <- results_global %>%
    dplyr::filter(p_fdr < 0.05)
  
  sig_fdr_keys <- sig_fdr %>%
    dplyr::select(
      interaction,
      interaction_type,
      metricVar,
      effect
    )
  
  if (
    nrow(posthoc_global) > 0 &&
    nrow(sig_fdr_keys) > 0
  ) {
    
    posthoc_global_fdr <- posthoc_global %>%
      dplyr::semi_join(
        sig_fdr_keys,
        by = c(
          "interaction",
          "interaction_type",
          "metricVar",
          "effect"
        )
      ) %>%
      dplyr::arrange(
        effect,
        metricVar,
        interaction_type,
        interaction,
        p.value
      )
    
  } else {
    
    posthoc_global_fdr <- tibble::tibble(
      contrast = character(),
      estimate = numeric(),
      SE = numeric(),
      df = numeric(),
      t.ratio = numeric(),
      p.value = numeric(),
      electrode = character(),
      interaction = character(),
      interaction_type = character(),
      metricVar = character(),
      effect = character()
    )
  }
  
  sig_fdr_clean <- sig_fdr %>%
    dplyr::mutate(
      F_value = round(F_value, 3),
      p = round(p, 4),
      p_fdr = round(p_fdr, 4)
    )
  
  posthoc_global_fdr_clean <-
    posthoc_global_fdr %>%
    dplyr::mutate(
      estimate = round(estimate, 5),
      SE = round(SE, 5),
      df = round(df, 2),
      t.ratio = round(t.ratio, 3),
      p.value = round(p.value, 4)
    )
  
  if (!is.null(output_dir)) {
    
    write.csv2(
      results_global,
      file.path(
        output_dir,
        paste0(
          prefix,
          "_all_omnibus.csv"
        )
      ),
      row.names = FALSE
    )
    
    write.csv2(
      sig_fdr_clean,
      file.path(
        output_dir,
        paste0(
          prefix,
          "_sig_FDR.csv"
        )
      ),
      row.names = FALSE
    )
    
    write.csv2(
      posthoc_global_fdr_clean,
      file.path(
        output_dir,
        paste0(
          prefix,
          "_posthoc_FDR.csv"
        )
      ),
      row.names = FALSE
    )
  }
  
  list(
    all_results = results_global,
    sig_fdr = sig_fdr_clean,
    posthoc_fdr = posthoc_global_fdr_clean
  )
}


# ============================================================
# Predictability experiment
# Standardise within condition, pooling groups
# ============================================================

data_respSync_hplp <- data_respSync %>%
  dplyr::filter(condition %in% c("hp", "lp")) %>%
  dplyr::group_by(condition) %>%
  dplyr::mutate(
    stimulus_frequency_z = z_score(stimulus_frequency_bpm),
    stimulus_variability_z = z_score(stimulus_frequency_variability_bpm)
  ) %>%
  dplyr::ungroup()

# Define condition setup
cond_setup_pred <- make_condition_setup(
  cond_levels = c("hp", "lp"),
  cond_labels = c("High predictability", "Low predictability")
)

# Define TE input file
te_file_pred <-
  "C:/Users/Francesco/Desktop/Open Data/Data/Final datasets/TE_electrode_hp_lp.csv"

# Prepare TE–behaviour dataset
data_pred <- prepare_te_electrode_data(
  te_file = te_file_pred,
  data_respSync = data_respSync_hplp,
  cond_setup = cond_setup_pred
)

# Behavioural and survey outcome variables
performance_vars_global <- c(
  "WCC_mean_maxCorr",
  "WCC_mean_maxLag_sec",
  "PLV",
  "mean_relative_phase_deg",
  "Survey1.RESP",
  "Survey2.RESP",
  "Survey3.RESP",
  "Survey4.RESP",
  "Survey5.RESP"
)

# Run sensitivity analysis
global_sensitivity_pred <-
  run_global_te_behaviour_stimulus_sensitivity(
    data = data_pred,
    cond_setup = cond_setup_pred,
    performance_vars_global =
      performance_vars_global
  )

# Inspect all adjusted results surviving the original FDR structure:
global_sensitivity_pred %>%
  dplyr::filter(
    model == "Stimulus_adjusted",
    p_fdr < 0.05
  ) %>%
  dplyr::mutate(
    beta = round(beta, 3),
    se = round(se, 3),
    t = round(t, 3),
    p = round(p, 4),
    p_fdr = round(p_fdr, 4)
  ) %>%
  print(n = Inf)

# Compare the original and adjusted results
global_sensitivity_comparison_pred <-
  global_sensitivity_pred %>%
  dplyr::select(
    model,
    question,
    interaction,
    interaction_type,
    metricVar,
    performance_var,
    n_observations,
    n_subjects,
    beta,
    se,
    t,
    p,
    p_fdr
  ) %>%
  tidyr::pivot_wider(
    names_from = model,
    values_from = c(
      n_observations,
      n_subjects,
      beta,
      se,
      t,
      p,
      p_fdr
    )
  )


# Print a direct comparison
pred_reported_sensitivity <-
  global_sensitivity_pred %>%
  dplyr::group_by(
    question,
    interaction,
    interaction_type,
    metricVar,
    performance_var
  ) %>%
  dplyr::filter(
    any(
      model == "Original_complete_case" &
        p_fdr < 0.05
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    model,
    question,
    interaction,
    interaction_type,
    metricVar,
    performance_var,
    n_subjects,
    beta,
    se,
    t,
    p,
    p_fdr
  ) %>%
  tidyr::pivot_wider(
    names_from = model,
    values_from = c(
      n_subjects,
      beta,
      se,
      t,
      p,
      p_fdr
    )
  ) %>%
  dplyr::mutate(
    retained =
      p_fdr_Stimulus_adjusted < 0.05
  )

pred_reported_sensitivity %>%
  dplyr::transmute(
    question,
    interaction,
    metricVar,
    performance_var,
    
    beta_original =
      round(beta_Original_complete_case, 3),
    
    p_fdr_original =
      round(p_fdr_Original_complete_case, 4),
    
    beta_adjusted =
      round(beta_Stimulus_adjusted, 3),
    
    p_fdr_adjusted =
      round(p_fdr_Stimulus_adjusted, 4),
    
    retained
  ) %>%
  print(
    n = Inf,
    width = Inf
  )


############################################################
# STIMULUS-ADJUSTED FOLLOW-UP GLOBAL TE ANALYSIS
############################################################

# TE features selected by the original association analysis

sig_predictors_pred <-
  global_sensitivity_pred %>%
  dplyr::filter(
    model == "Original_complete_case",
    p_fdr < 0.05
  ) %>%
  dplyr::distinct(
    interaction,
    metricVar
  )

cat(
  "\n===== ORIGINALLY SELECTED TE FEATURES: PREDICTABILITY =====\n"
)

print(
  sig_predictors_pred,
  n = Inf
)

data_pred_selected <- data_pred %>%
  dplyr::semi_join(
    sig_predictors_pred,
    by = c(
      "interaction",
      "metricVar"
    )
  )

# Rerun the original follow-up analysis
global_out_selected_pred <-
  run_global_lmms(
    data = data_pred_selected,
    cond_setup = cond_setup_pred,
    output_dir = NULL,
    prefix = "GLOBAL_Predictability_selected"
  )

results_global_selected_pred <-
  global_out_selected_pred$all_results

sig_fdr_selected_pred <-
  global_out_selected_pred$sig_fdr

posthoc_selected_pred <-
  global_out_selected_pred$posthoc_fdr

cat(
  "\n===== ORIGINAL FOLLOW-UP GLOBAL EFFECTS =====\n"
)

sig_fdr_selected_pred %>%
  print(
    n = Inf,
    width = Inf
  )

# Run the stimulus-adjusted follow-up analysis
global_out_selected_pred_adjusted <-
  run_global_lmms_stimulus_adjusted(
    data = data_pred_selected,
    cond_setup = cond_setup_pred,
    output_dir = NULL,
    prefix =
      "GLOBAL_Predictability_selected_adjusted"
  )

results_global_selected_pred_adjusted <-
  global_out_selected_pred_adjusted$all_results

sig_fdr_selected_pred_adjusted <-
  global_out_selected_pred_adjusted$sig_fdr

posthoc_selected_pred_adjusted <-
  global_out_selected_pred_adjusted$posthoc_fdr

cat(
  "\n===== STIMULUS-ADJUSTED FOLLOW-UP GLOBAL EFFECTS =====\n"
)

sig_fdr_selected_pred_adjusted %>%
  print(
    n = Inf,
    width = Inf
  )

# Compare original and adjusted effects
followup_comparison_pred <-
  results_global_selected_pred %>%
  dplyr::select(
    interaction,
    interaction_type,
    metricVar,
    effect,
    F_original = F_value,
    p_original = p,
    p_fdr_original = p_fdr
  ) %>%
  dplyr::left_join(
    results_global_selected_pred_adjusted %>%
      dplyr::select(
        interaction,
        interaction_type,
        metricVar,
        effect,
        n_observations,
        n_subjects,
        F_adjusted = F_value,
        p_adjusted = p,
        p_fdr_adjusted = p_fdr
      ),
    by = c(
      "interaction",
      "interaction_type",
      "metricVar",
      "effect"
    )
  ) %>%
  dplyr::mutate(
    originally_significant =
      p_fdr_original < 0.05,
    
    retained_after_adjustment =
      p_fdr_adjusted < 0.05,
    
    sensitivity_result =
      dplyr::case_when(
        originally_significant &
          retained_after_adjustment ~
          "Retained",
        
        originally_significant &
          !retained_after_adjustment ~
          "No longer FDR-significant",
        
        !originally_significant &
          retained_after_adjustment ~
          "Newly FDR-significant",
        
        TRUE ~
          "Not FDR-significant"
      )
  ) %>%
  dplyr::arrange(
    effect,
    metricVar,
    p_fdr_original
  )

# Show only the effects that were originally significant:
followup_comparison_pred %>%
  dplyr::filter(
    originally_significant
  ) %>%
  dplyr::mutate(
    F_original = round(F_original, 3),
    p_original = round(p_original, 4),
    p_fdr_original = round(p_fdr_original, 4),
    F_adjusted = round(F_adjusted, 3),
    p_adjusted = round(p_adjusted, 4),
    p_fdr_adjusted = round(p_fdr_adjusted, 4)
  ) %>%
  print(
    n = Inf,
    width = Inf
  )

# Post-hoc
posthoc_selected_pred_adjusted %>%
  dplyr::filter(
    interaction %in% c(
      "resp_gamma",
      "resp_alpha1"
    )
  ) %>%
  print(
    n = Inf,
    width = Inf
  )

# ============================================================
# Social-bias experiment
# Each participant received the same stimulus in both conditions.
# Therefore, standardise once at the participant level.
# ============================================================

bias_stimulus_features <- data_respSync %>%
  dplyr::filter(condition == "hea") %>%
  dplyr::transmute(
    subjectID,
    group,
    stimulus_frequency_z = z_score(stimulus_frequency_bpm),
    stimulus_variability_z = z_score(stimulus_frequency_variability_bpm)
  )


data_respSync_heapat <- data_respSync %>%
  dplyr::filter(
    condition %in% c("hea", "pat")
  ) %>%
  dplyr::select(
    -dplyr::any_of(
      c(
        "stimulus_frequency_z",
        "stimulus_variability_z"
      )
    )
  ) %>%
  dplyr::left_join(
    bias_stimulus_features %>%
      dplyr::select(
        subjectID,
        group,
        stimulus_frequency_z,
        stimulus_variability_z
      ),
    by = c(
      "subjectID",
      "group"
    )
  )

# Define condition setup
cond_setup_bias <- make_condition_setup(
  cond_levels = c("hea", "pat"),
  cond_labels = c("Healthy bias", "Patient bias")
)

# Define TE input file
te_file_bias <- "C:/Users/Francesco/Desktop/Open Data/Data/Final datasets/TE_electrode_hea_pat.csv"

# Prepare TE-behaviour dataset
data_bias <- prepare_te_electrode_data(
  te_file = te_file_bias,
  data_respSync = data_respSync_heapat,
  cond_setup = cond_setup_bias
)

# Behavioural and survey outcome variables
performance_vars_global <- c(
  "WCC_mean_maxCorr",
  "WCC_mean_maxLag_sec",
  "PLV",
  "mean_relative_phase_deg",
  "Survey1.RESP",
  "Survey2.RESP",
  "Survey3.RESP",
  "Survey4.RESP",
  "Survey5.RESP"
)

# Run global TE–outcome sensitivity analysis
global_sensitivity_bias <-
  run_global_te_behaviour_stimulus_sensitivity(
    data = data_bias,
    cond_setup = cond_setup_bias,
    performance_vars_global =
      performance_vars_global
  )

# Inspect adjusted results surviving FDR correction
global_sensitivity_bias %>%
  dplyr::filter(
    model == "Stimulus_adjusted",
    p_fdr < 0.05
  ) %>%
  dplyr::mutate(
    beta = round(beta, 3),
    se = round(se, 3),
    t = round(t, 3),
    p = round(p, 4),
    p_fdr = round(p_fdr, 4)
  ) %>%
  print(
    n = Inf,
    width = Inf
  )

# Compare original and adjusted results
global_sensitivity_comparison_bias <-
  global_sensitivity_bias %>%
  dplyr::select(
    model,
    question,
    interaction,
    interaction_type,
    metricVar,
    performance_var,
    n_observations,
    n_subjects,
    beta,
    se,
    t,
    p,
    p_fdr
  ) %>%
  tidyr::pivot_wider(
    names_from = model,
    values_from = c(
      n_observations,
      n_subjects,
      beta,
      se,
      t,
      p,
      p_fdr
    )
  )


# Print a direct comparison
bias_reported_sensitivity <-
  global_sensitivity_bias %>%
  dplyr::group_by(
    question,
    interaction,
    interaction_type,
    metricVar,
    performance_var
  ) %>%
  dplyr::filter(
    any(
      model == "Original_complete_case" &
        p_fdr < 0.05
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    model,
    question,
    interaction,
    interaction_type,
    metricVar,
    performance_var,
    n_subjects,
    beta,
    se,
    t,
    p,
    p_fdr
  ) %>%
  tidyr::pivot_wider(
    names_from = model,
    values_from = c(
      n_subjects,
      beta,
      se,
      t,
      p,
      p_fdr
    )
  ) %>%
  dplyr::mutate(
    retained =
      p_fdr_Stimulus_adjusted < 0.05
  )

bias_reported_sensitivity %>%
  dplyr::transmute(
    question,
    interaction,
    metricVar,
    performance_var,
    
    beta_original =
      round(beta_Original_complete_case, 3),
    
    p_fdr_original =
      round(p_fdr_Original_complete_case, 4),
    
    beta_adjusted =
      round(beta_Stimulus_adjusted, 3),
    
    p_fdr_adjusted =
      round(p_fdr_Stimulus_adjusted, 4),
    
    retained
  ) %>%
  print(
    n = Inf,
    width = Inf
  )


############################################################
# STIMULUS-ADJUSTED FOLLOW-UP GLOBAL TE ANALYSIS
############################################################

# TE features selected by the original association analysis
sig_predictors_bias <-
  global_sensitivity_bias %>%
  dplyr::filter(
    model == "Original_complete_case",
    p_fdr < 0.05
  ) %>%
  dplyr::distinct(
    interaction,
    metricVar
  )

cat(
  "\n===== ORIGINALLY SELECTED TE FEATURES: SOCIAL BIAS =====\n"
)

print(
  sig_predictors_bias,
  n = Inf
)

# Keep originally selected TE features
data_bias_selected <- data_bias %>%
  dplyr::semi_join(
    sig_predictors_bias,
    by = c(
      "interaction",
      "metricVar"
    )
  )


# Rerun the original follow-up analysis
global_out_selected_bias <-
  run_global_lmms(
    data = data_bias_selected,
    cond_setup = cond_setup_bias,
    output_dir = NULL,
    prefix = "GLOBAL_SocialBias_selected"
  )

results_global_selected_bias <-
  global_out_selected_bias$all_results

sig_fdr_selected_bias <-
  global_out_selected_bias$sig_fdr

posthoc_selected_bias <-
  global_out_selected_bias$posthoc_fdr

cat(
  "\n===== ORIGINAL FOLLOW-UP GLOBAL EFFECTS: SOCIAL BIAS =====\n"
)

sig_fdr_selected_bias %>%
  print(
    n = Inf,
    width = Inf
  )


# Run the stimulus-adjusted follow-up analysis
global_out_selected_bias_adjusted <-
  run_global_lmms_stimulus_adjusted(
    data = data_bias_selected,
    cond_setup = cond_setup_bias,
    output_dir = NULL,
    prefix =
      "GLOBAL_SocialBias_selected_adjusted"
  )

results_global_selected_bias_adjusted <-
  global_out_selected_bias_adjusted$all_results

sig_fdr_selected_bias_adjusted <-
  global_out_selected_bias_adjusted$sig_fdr

posthoc_selected_bias_adjusted <-
  global_out_selected_bias_adjusted$posthoc_fdr

cat(
  "\n===== STIMULUS-ADJUSTED FOLLOW-UP GLOBAL EFFECTS: SOCIAL BIAS =====\n"
)

sig_fdr_selected_bias_adjusted %>%
  print(
    n = Inf,
    width = Inf
  )


# Compare original and adjusted results
followup_comparison_bias <-
  results_global_selected_bias %>%
  dplyr::select(
    interaction,
    interaction_type,
    metricVar,
    effect,
    F_original = F_value,
    p_original = p,
    p_fdr_original = p_fdr
  ) %>%
  dplyr::left_join(
    results_global_selected_bias_adjusted %>%
      dplyr::select(
        interaction,
        interaction_type,
        metricVar,
        effect,
        n_observations,
        n_subjects,
        F_adjusted = F_value,
        p_adjusted = p,
        p_fdr_adjusted = p_fdr
      ),
    by = c(
      "interaction",
      "interaction_type",
      "metricVar",
      "effect"
    )
  ) %>%
  dplyr::mutate(
    originally_significant =
      p_fdr_original < 0.05,
    
    retained_after_adjustment =
      p_fdr_adjusted < 0.05,
    
    sensitivity_result =
      dplyr::case_when(
        originally_significant &
          retained_after_adjustment ~
          "Retained",
        
        originally_significant &
          !retained_after_adjustment ~
          "No longer FDR-significant",
        
        !originally_significant &
          retained_after_adjustment ~
          "Newly FDR-significant",
        
        TRUE ~
          "Not FDR-significant"
      )
  ) %>%
  dplyr::arrange(
    effect,
    metricVar,
    p_fdr_original
  )

# Show effects that were originally significant
cat(
  "\n===== ORIGINALLY SIGNIFICANT FOLLOW-UP EFFECTS: SOCIAL BIAS =====\n"
)

followup_comparison_bias %>%
  dplyr::filter(
    originally_significant
  ) %>%
  dplyr::mutate(
    F_original = round(F_original, 3),
    p_original = round(p_original, 4),
    p_fdr_original =
      round(p_fdr_original, 4),
    
    F_adjusted = round(F_adjusted, 3),
    p_adjusted = round(p_adjusted, 4),
    p_fdr_adjusted =
      round(p_fdr_adjusted, 4)
  ) %>%
  print(
    n = Inf,
    width = Inf
  )

# Show effects significant only after adjustment
cat(
  "\n===== NEWLY SIGNIFICANT FOLLOW-UP EFFECTS: SOCIAL BIAS =====\n"
)

followup_comparison_bias %>%
  dplyr::filter(
    sensitivity_result ==
      "Newly FDR-significant"
  ) %>%
  print(
    n = Inf,
    width = Inf
  )

# Print any adjusted post-hoc results
cat(
  "\n===== ADJUSTED POST-HOC RESULTS: SOCIAL BIAS =====\n"
)

posthoc_selected_bias_adjusted %>%
  print(
    n = Inf,
    width = Inf
  )


# =============================================================
# ANTIPSYCHOTIC MEDICATION SENSITIVITY ANALYSIS
# Selected global body–brain TE features
# =============================================================

# Patient-only analyses testing whether CPZE is associated with global TE,
# averaged across conditions while accounting for Condition.

cpze_file <- "C:/Users/Francesco/Desktop/Open Data/Data/chlorpromazine.xlsx"

cpze_data <- readxl::read_excel(cpze_file) %>%
  dplyr::transmute(
    subjectID = as.character(as.numeric(ID)),
    cpze_mg_day = suppressWarnings(
      as.numeric(gsub(",", ".", trimws(`CPZ (mg/day)`), fixed = TRUE))
    )
  ) %>%
  dplyr::mutate(cpze_z = as.numeric(scale(cpze_mg_day)))


run_cpze_global_te <- function(data, manipulation_label,
                               negative_condition, positive_condition) {
  
  dat <- data %>%
    dplyr::filter(
      electrode == "GLOBAL",
      group == "patients",
      condition %in% c(negative_condition, positive_condition)
    ) %>%
    dplyr::mutate(
      subjectID = as.character(subjectID),
      TE = as.numeric(metricValue),
      condition_c = dplyr::case_when(
        as.character(condition) == negative_condition ~ -0.5,
        as.character(condition) == positive_condition ~ 0.5
      )
    ) %>%
    dplyr::left_join(cpze_data, by = "subjectID")
  
  if (anyNA(dat$cpze_mg_day)) {
    print(dat %>% dplyr::filter(is.na(cpze_mg_day)) %>%
            dplyr::distinct(subjectID))
    stop("Some patients do not have CPZE information.")
  }
  
  if (!"interaction_type" %in% names(dat)) {
    dat <- add_interaction_type(dat)
  }
  
  combos <- dat %>%
    dplyr::distinct(interaction, metricVar, interaction_type)
  
  models <- list()
  results <- tibble::tibble()
  
  for (i in seq_len(nrow(combos))) {
    
    interaction_i <- as.character(combos$interaction[i])
    metric_i <- as.character(combos$metricVar[i])
    interaction_type_i <- as.character(combos$interaction_type[i])
    
    df <- dat %>%
      dplyr::filter(
        as.character(interaction) == interaction_i,
        as.character(metricVar) == metric_i
      ) %>%
      tidyr::drop_na(TE, condition_c, cpze_z, subjectID) %>%
      dplyr::group_by(subjectID) %>%
      dplyr::filter(dplyr::n_distinct(condition_c) == 2) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(subjectID = factor(subjectID)) %>%
      droplevels()
    
    if (dplyr::n_distinct(df$subjectID) < 5) next
    
    model <- tryCatch(
      nlme::lme(
        TE ~ condition_c + cpze_z,
        random = ~ 1 | subjectID,
        data = df,
        method = "REML",
        na.action = na.exclude,
        control = nlme::lmeControl(opt = "optim")
      ),
      error = function(e) {
        warning(
          manipulation_label, ": model failed for ",
          interaction_i, " / ", metric_i, ": ", conditionMessage(e)
        )
        NULL
      }
    )
    
    if (is.null(model)) next
    
    model_name <- paste(
      manipulation_label, interaction_i, metric_i, sep = "__"
    )
    models[[model_name]] <- model
    
    coefficient_table <- summary(model)$tTable
    anova_table <- anova(model, type = "marginal")
    
    results <- dplyr::bind_rows(
      results,
      tibble::tibble(
        manipulation = manipulation_label,
        interaction = interaction_i,
        interaction_type = interaction_type_i,
        metricVar = metric_i,
        term = "cpze_z",
        effect = "CPZE",
        n_observations = nrow(df),
        n_subjects = dplyr::n_distinct(df$subjectID),
        estimate = coefficient_table["cpze_z", "Value"],
        se = coefficient_table["cpze_z", "Std.Error"],
        t_value = coefficient_table["cpze_z", "t-value"],
        numDF = anova_table["cpze_z", "numDF"],
        denDF = anova_table["cpze_z", "denDF"],
        F_value = anova_table["cpze_z", "F-value"],
        p = anova_table["cpze_z", "p-value"]
      )
    )
  }
  
  # FDR correction separately for linear and nonlinear TE estimators
  results <- results %>%
    dplyr::group_by(metricVar) %>%
    dplyr::mutate(
      n_tests = dplyr::n(),
      p_fdr = stats::p.adjust(p, method = "BH")
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(metricVar, p_fdr)
  
  list(models = models, results = results)
}


# Predictability
cpze_global_pred <- run_cpze_global_te(
  data = data_pred_selected,
  manipulation_label = "Predictability",
  negative_condition = "hp",
  positive_condition = "lp"
)

# Social bias
cpze_global_bias <- run_cpze_global_te(
  data = data_bias_selected,
  manipulation_label = "Social bias",
  negative_condition = "hea",
  positive_condition = "pat"
)

# Combine results
cpze_global_results <- dplyr::bind_rows(
  cpze_global_pred$results,
  cpze_global_bias$results
) %>%
  dplyr::arrange(manipulation, metricVar, p_fdr)

cat("\n===== CPZE ASSOCIATIONS WITH SELECTED GLOBAL TE FEATURES =====\n")

cpze_global_results %>%
  dplyr::mutate(
    estimate = round(estimate, 6),
    se = round(se, 6),
    t_value = round(t_value, 3),
    F_value = round(F_value, 3),
    p = round(p, 4),
    p_fdr = round(p_fdr, 4)
  ) %>%
  print(n = Inf, width = Inf)