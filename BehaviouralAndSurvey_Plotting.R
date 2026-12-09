######################################################
#                                                    #
#           BEHAVIOURAL AND SURVEY PLOTTING          #
#                                                    #
######################################################

# Written by Francesco Bubbico 
# Last updated: June 2026

library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(ggrain)
library(patchwork)

# Load final dataset
dataset_respTask <- read_excel("C:/Users/Francesco/Desktop/Open Data/Data/Final datasets/RespSync_FinalDataset.xlsx")

# Create subsets
respTask_predictability <- dataset_respTask %>%
  filter(Condition %in% c("Resp1_HP", "Resp1_LP"))

respTask_bias <- dataset_respTask %>%
  filter(Condition %in% c("Resp2_Hea", "Resp2_Pat"))

# Output directory
plot_dir <- "C:/Users/Francesco/Desktop/Open Data/Plots/behavioural"
if (!dir.exists(plot_dir)) dir.create(plot_dir)

# Colours
group_colors <- c(
  "Controls" = "#0072B2",
  "Patients" = "#D55E00"
)

group_labels <- c(
  "Controls" = "Controls",
  "Patients" = "Patients"
)



############################################################
# Behavioural plotting function
############################################################

plot_behaviour_distribution <- function(data, outcome, ylab, title,
                                        condition_labels, condition_levels,
                                        colors = group_colors,
                                        legend_labels = group_labels,
                                        base_size = 15) {
  
  df <- data %>%
    dplyr::select(ID, Condition, group, value = all_of(outcome)) %>%
    dplyr::filter(!is.na(value)) %>%
    dplyr::mutate(
      ID = factor(ID),
      group = dplyr::case_when(
        group %in% c("CONTROLLI", "Controls", "controls") ~ "Controls",
        group %in% c("PAZIENTI", "Patients", "patients") ~ "Patients",
        TRUE ~ as.character(group)
      ),
      group = factor(group, levels = c("Controls", "Patients")),
      Condition = factor(Condition, levels = condition_levels),
      xpos = dplyr::case_when(
        Condition == condition_levels[1] & group == "Controls" ~ 0.82,
        Condition == condition_levels[1] & group == "Patients" ~ 1.18,
        Condition == condition_levels[2] & group == "Controls" ~ 1.82,
        Condition == condition_levels[2] & group == "Patients" ~ 2.18
      ),
      xsummary = xpos,
      xpoint = xpos - 0.10
    )
  
  # Kernel density for closed right-sided half violins
  density_df <- df %>%
    dplyr::group_by(Condition, group, xpos) %>%
    dplyr::group_modify(~{
      
      d <- density(
        .x$value,
        from = min(.x$value, na.rm = TRUE),
        to = max(.x$value, na.rm = TRUE),
        na.rm = TRUE
      )
      
      x0 <- .y$xpos[[1]]
      violin_width <- 0.14
      scaled <- d$y / max(d$y) * violin_width
      
      tibble::tibble(
        y = c(d$x, rev(d$x), d$x[1]),
        x = c(
          rep(x0, length(d$x)),
          rev(x0 + scaled),
          x0
        )
      )
    }) %>%
    dplyr::ungroup()
  
  # Descriptive summary
  summary_df <- df %>%
    dplyr::group_by(Condition, group, xsummary) %>%
    dplyr::summarise(
      mean_value = mean(value, na.rm = TRUE),
      sd_value = sd(value, na.rm = TRUE),
      .groups = "drop"
    )
  
  ggplot() +
    
    # Half violin
    geom_polygon(
      data = density_df,
      aes(
        x = x,
        y = y,
        group = interaction(Condition, group),
        fill = group,
        color = group
      ),
      alpha = 0.35,
      linewidth = 0.65,
      show.legend = c(fill = TRUE, color = FALSE)
    ) +
    
    # Mean ± SD
    geom_pointrange(
      data = summary_df,
      aes(
        x = xsummary,
        y = mean_value,
        ymin = mean_value - sd_value,
        ymax = mean_value + sd_value,
        shape = "Mean ± SD"
      ),
      inherit.aes = FALSE,
      color = "black",
      linewidth = 0.75,
      size = 0.65,
      fatten = 2,
      show.legend = TRUE
    ) +
    
    # Individual participants
    geom_point(
      data = df,
      aes(
        x = xpoint,
        y = value,
        color = group
      ),
      position = position_jitter(
        width = 0.018,
        height = 0,
        seed = 42
      ),
      shape = 16,
      size = 1.4,
      alpha = 0.40,
      show.legend = FALSE
    ) +
    
    scale_x_continuous(
      breaks = c(1, 2),
      labels = c(
        condition_labels[condition_levels[1]],
        condition_labels[condition_levels[2]]
      ),
      limits = c(0.55, 2.45),
      expand = expansion(mult = c(0, 0))
    ) +
    
    scale_y_continuous(
      expand = expansion(mult = c(0.03, 0.04))
    ) +
    
    scale_fill_manual(
      values = colors,
      breaks = names(legend_labels),
      labels = legend_labels,
      name = "Group"
    ) +
    
    scale_color_manual(
      values = colors,
      guide = "none"
    ) +
    
    scale_shape_manual(
      values = c("Mean ± SD" = 16),
      name = "Summary"
    ) +
    
    guides(
      fill = guide_legend(
        order = 1,
        override.aes = list(
          shape = NA,
          linetype = 0,
          linewidth = 0,
          color = NA,
          alpha = 0.35
        )
      ),
      shape = guide_legend(
        order = 2,
        override.aes = list(
          color = "black",
          fill = NA,
          alpha = 1,
          linewidth = 0.75,
          linetype = 1
        )
      )
    ) +
    
    labs(
      title = title,
      x = NULL,
      y = ylab
    ) +
    
    theme_classic(base_size = base_size) +
    
    theme(
      panel.grid = element_blank(),
      
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = base_size
      ),
      
      axis.title.y = element_text(
        face = "plain",
        size = base_size - 2
      ),
      
      axis.text.x = element_text(
        color = "black",
        size = base_size - 1,
        margin = margin(t = 5)
      ),
      
      axis.text.y = element_text(
        color = "black",
        size = base_size - 1
      ),
      
      axis.line = element_line(linewidth = 0.7),
      axis.ticks = element_line(linewidth = 0.7),
      
      legend.title = element_blank(),
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.justification = "center",
      legend.box.just = "center",
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.text = element_text(size = base_size - 2),
      legend.key.width = unit(0.8, "cm"),
      legend.spacing.x = unit(0.20, "cm"),
      
      plot.margin = margin(8, 8, 8, 8)
    )
}

############################################################
# BUILD 4-PANEL FIGURE
############################################################

make_behaviour_figure <- function(data, condition_levels, condition_labels) {
  
  p_plv <- plot_behaviour_distribution(
    data = data,
    outcome = "PLV",
    ylab = "PLV",
    title = "PLV",
    condition_labels = condition_labels,
    condition_levels = condition_levels
  )
  
  p_relphase <- plot_behaviour_distribution(
    data = data,
    outcome = "mean_relative_phase_deg",
    ylab = "Degrees",
    title = "Relative phase",
    condition_labels = condition_labels,
    condition_levels = condition_levels
  )
  
  p_wcc_corr <- plot_behaviour_distribution(
    data = data,
    outcome = "WCC_mean_maxCorr",
    ylab = "Correlation",
    title = "WCC peak correlation",
    condition_labels = condition_labels,
    condition_levels = condition_levels
  )
  
  p_wcc_lag <- plot_behaviour_distribution(
    data = data,
    outcome = "WCC_mean_maxLag_sec",
    ylab = "Seconds",
    title = "WCC peak lag",
    condition_labels = condition_labels,
    condition_levels = condition_levels
  )
  
  (p_plv | p_relphase) /
    (p_wcc_corr | p_wcc_lag) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(tag_levels = "A") &
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.box.just = "center",
      legend.title = element_blank(),
      legend.key = element_blank(),
      legend.background = element_blank()
    )
}

############################################################
# PREDICTABILITY
############################################################

condition_levels_pred <- c(
  "Resp1_HP",
  "Resp1_LP"
)

condition_labels_pred <- c(
  "Resp1_HP" = "High pred.",
  "Resp1_LP" = "Low pred."
)

fig_behaviour_predictability <- make_behaviour_figure(
  data = respTask_predictability,
  condition_levels = condition_levels_pred,
  condition_labels = condition_labels_pred
)

fig_behaviour_predictability

ggsave(
  file.path(plot_dir, "Behaviour_Predictability_Violin.png"),
  fig_behaviour_predictability,
  width = 11,
  height = 8,
  dpi = 600,
  bg = "white"
)

############################################################
# SOCIAL BIAS
############################################################

condition_levels_bias <- c(
  "Resp2_Hea",
  "Resp2_Pat"
)

condition_labels_bias <- c(
  "Resp2_Hea" = "Healthy bias",
  "Resp2_Pat" = "Patient bias"
)

fig_behaviour_bias <- make_behaviour_figure(
  data = respTask_bias,
  condition_levels = condition_levels_bias,
  condition_labels = condition_labels_bias
)

fig_behaviour_bias

ggsave(
  file.path(plot_dir, "Behaviour_Bias_Violin.png"),
  fig_behaviour_bias,
  width = 11,
  height = 8,
  dpi = 600,
  bg = "white"
)


############################################################
# SURVEY PLOTS
############################################################

plot_survey_bars <- function(data,
                             conditions,
                             condition_labels,
                             plot_title,
                             out_file,
                             plot_dir,
                             base_size = 14) {
  
  survey_labels <- c(
    "Survey1.RESP" = "Survey 1",
    "Survey2.RESP" = "Survey 2",
    "Survey3.RESP" = "Survey 3",
    "Survey4.RESP" = "Survey 4",
    "Survey5.RESP" = "Survey 5"
  )
  
  
  fill_colors <- c(
    "Controls_Light" = "#9ECAE1",
    "Controls_Dark"  = "#0072B2",
    "Patients_Light" = "#FDBB84",
    "Patients_Dark"  = "#D55E00"
  )

  df_long <- data %>%
    pivot_longer(
      cols = matches("^Survey[1-5]\\.RESP$"),
      names_to = "Survey",
      values_to = "Response"
    ) %>%
    filter(Condition %in% conditions) %>%
    mutate(
      Condition = factor(Condition, levels = conditions),
      
      group = case_when(
        group %in% c("CONTROLLI", "Controls", "controls") ~ "Controls",
        group %in% c("PAZIENTI", "Patients", "patients") ~ "Patients",
        TRUE ~ as.character(group)
      ),
      
      group = factor(group, levels = c("Controls", "Patients")),
      
      Survey = factor(
        Survey,
        levels = names(survey_labels)
      ),
      
      fill_group = case_when(
        group == "Controls" & Condition == conditions[1] ~ "Controls_Dark",
        group == "Patients" & Condition == conditions[1] ~ "Patients_Dark",
        group == "Controls" & Condition == conditions[2] ~ "Controls_Light",
        group == "Patients" & Condition == conditions[2] ~ "Patients_Light"
      )
    )

  df_summary <- df_long %>%
    group_by(Survey, Condition, group, fill_group) %>%
    summarise(
      mean_response = mean(Response, na.rm = TRUE),
      se_response = sd(Response, na.rm = TRUE) /
        sqrt(sum(!is.na(Response))),
      .groups = "drop"
    )
  
  pd <- position_dodge(width = 0.70)
  
  p <- ggplot(
    df_summary,
    aes(
      x = Condition,
      y = mean_response,
      fill = fill_group
    )
  ) +
    
    geom_col(
      aes(group = group),
      width = 0.60,
      color = "black",
      linewidth = 0.25,
      position = pd
    ) +
    
    geom_errorbar(
      aes(
        ymin = mean_response - se_response,
        ymax = mean_response + se_response,
        group = group
      ),
      width = 0.16,
      linewidth = 0.55,
      position = pd
    ) +
    
    facet_wrap(
      ~ Survey,
      ncol = 5,
      labeller = labeller(
        Survey = as_labeller(survey_labels)
      )
    ) +
    
    scale_x_discrete(
      labels = condition_labels
    ) +
    
    scale_fill_manual(
      values = fill_colors,
      breaks = c(
        "Controls_Dark",
        "Patients_Dark"
      ),
      labels = c(
        "Controls",
        "Patients"
      ),
      name = NULL
    ) +
    
    scale_y_continuous(
      limits = c(0, 7),
      breaks = 1:7,
      expand = expansion(mult = c(0, 0.05))
    ) +
    
    labs(
      title = plot_title,
      x = NULL,
      y = "Mean response (1–7)"
    ) +
    
    theme_classic(base_size = base_size) +
    
    theme(
      panel.grid = element_blank(),
      
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      
      strip.background = element_rect(
        fill = "white",
        color = "black"
      ),
      
      strip.text = element_text(
        face = "bold"
      ),
      
      axis.text.x = element_text(
        color = "black",
        size = base_size - 2
      ),
      
      axis.text.y = element_text(
        color = "black"
      ),
      
      axis.title.y = element_text(
        face = "bold"
      ),
      
      legend.position = "bottom",
      legend.title = element_blank(),
      
      legend.text = element_text(
        size = base_size - 2
      )
    )
  
  ggsave(
    file.path(plot_dir, out_file),
    p,
    width = 14,
    height = 5,
    dpi = 600,
    bg = "white"
  )
  
  return(p)
}


# PREDICTABILITY SURVEY FIGURE

p_survey_predictability <- plot_survey_bars(
  data = dataset_respTask,
  conditions = c("Resp1_HP", "Resp1_LP"),
  condition_labels = c(
    "Resp1_HP" = "High\npred.",
    "Resp1_LP" = "Low\npred."
  ),
  plot_title = "Subjective ratings: predictability",
  out_file = "Survey_Predictability.png",
  plot_dir = plot_dir
)


# BIAS SURVEY FIGURE

p_survey_bias <- plot_survey_bars(
  data = dataset_respTask,
  conditions = c("Resp2_Hea", "Resp2_Pat"),
  condition_labels = c(
    "Resp2_Hea" = "Healthy\nbias",
    "Resp2_Pat" = "Patient\nbias"
  ),
  plot_title = "Subjective ratings: social bias",
  out_file = "Survey_Bias.png",
  plot_dir = plot_dir
)