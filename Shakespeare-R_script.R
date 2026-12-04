# -----------------------------------------------------------------------------------------------------------------------------------------#

# R script used in the Education Corner: “Using restricted mean survival time and Cox regression to teach survival analysis and epidemiological bias: a Shakespearean worked example” by Rozza et al., International Journal of Epidemiology
# Contact information: Prof. Pietro Ferrara, University of Milan-Bicocca, Milan, Italy - pietro.ferrara@unimib.it
# Dataset: Shakespeare_Dataset.xlsx
# Note: The main denominator for incidence rates is character-acts, analogous to person-time in epidemiology

# -----------------------------------------------------------------------------------------------------------------------------------------#

# Data, packages and parameters ----
# Set the working directory to the folder containing the script and the Excel dataset before running the analysis
data_file_name <- file.choose()          # Select Shakespeare_Dataset.xlsx
out_dir <- dirname(data_file_name)       # Save outputs in the dataset folder under R_outputs
install_missing_packages <- TRUE # Set to FALSE to skip automatic package installation
set.seed(20260601) # Set the initial random seed for reproducibility
required_packages <- c(
  "xlsx", "showtext", "readxl", "dplyr", "tidyr", "stringr",
  "survminer", "car", "forcats", "janitor", "ggplot2", "broom",
  "sandwich", "lmtest", "survival", "MASS", "purrr", "survRM2",
  "patchwork", "tibble"
)

if (install_missing_packages) { 
  # Identify packages whose namespaces cannot be loaded
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  # Install any missing packages and their dependencies
  if (length(missing_packages) > 0) {
    install.packages(missing_packages, dependencies = TRUE)
  }
}
invisible(lapply(required_packages, library, character.only = TRUE))
# Set the plot font and background colour
showtext_auto()
font2 <- "calibri"
bg_color <- "#fbf8f4"; par(bg = bg_color, family = font2)


# Paths and folders ----
# Create the output directory and any missing parent directories
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# Organise outputs into separate folders for tables, figures, models, R objects, and logs
tables_dir <- file.path(out_dir, "R_outputs", "tables")
figures_dir <- file.path(out_dir, "R_outputs", "figures")
models_dir <- file.path(out_dir, "R_outputs", "models")
objects_dir <- file.path(out_dir, "R_outputs", "r_objects")
logs_dir <- file.path(out_dir, "R_outputs", "logs")

dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(models_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(objects_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

candidate_data_paths <- c( data_file_name, file.path(out_dir, data_file_name) )
data_path <- candidate_data_paths[file.exists(candidate_data_paths)][1]

if (is.na(data_path)) {
  stop(
    "Input file not found. Please place '", data_file_name,
    "' either in the current working directory or in:\n", out_dir
  )
}

message("Using dataset: ", normalizePath(data_path, mustWork = TRUE))
message("Saving outputs to: ", normalizePath(out_dir, mustWork = TRUE))

# Helper functions to load in Global Environment ----
# Convert yes/no responses to 1/0 and assign NA to missing or unrecognised values
yn_to01 <- function(x) {
  x_chr <- str_squish(as.character(x))
  dplyr::case_when(
    is.na(x_chr) ~ NA_real_,
    str_to_lower(x_chr) %in% c("yes", "y", "true", "1", "si", "sì") ~ 1,
    str_to_lower(x_chr) %in% c("no", "n", "false", "0") ~ 0,
    TRUE ~ NA_real_
  )
}
# Convert the variable to a factor, labelling missing or blank values as "Unknown" by default
safe_factor <- function(x, unknown_label = "Unknown") {
  x_chr <- str_squish(as.character(x))
  x_chr[is.na(x_chr) | x_chr == ""] <- unknown_label
  factor(x_chr)
}
# Assign reference level to categorical variables
relevel_if_present <- function(x, ref) {
  x <- factor(x)
  if (ref %in% levels(x)) {
    stats::relevel(x, ref = ref)
  } else {
    x
  }
}
# Calculate an exact Poisson 95% confidence interval for the incidence rate
poisson_ci_rate <- function(events, exposure, multiplier = 100) {
  if (is.na(events) || is.na(exposure) || exposure <= 0) {
    return(c(NA_real_, NA_real_))
  }
  stats::poisson.test(events, T = exposure)$conf.int * multiplier
}
# Add the mortality proportion (%) and the death rate per 100 character-acts, with a 95% confidence interval for the rate
add_rate_columns <- function(df, event_col = "deaths", exposure_col = "character_acts_total") {
  df %>%
    rowwise() %>%
    mutate(
      cfr_percent = ifelse(n_characters > 0, 100 * .data[[event_col]] / n_characters, NA_real_),
      incidence_rate_per_100_character_acts =
        ifelse(.data[[exposure_col]] > 0, 100 * .data[[event_col]] / .data[[exposure_col]], NA_real_),
      incidence_rate_lower_95 =
        poisson_ci_rate(.data[[event_col]], .data[[exposure_col]], multiplier = 100)[1],
      incidence_rate_upper_95 =
        poisson_ci_rate(.data[[event_col]], .data[[exposure_col]], multiplier = 100)[2]
    ) %>%
    ungroup()
}
# Fit a Poisson regression model and use robust standard errors to estimate 95% confidence intervals for rate ratios
# By default, cluster standard errors by play when the analysis includes more than one play
fit_poisson_robust <- function(formula, data, cluster_var = "play_title") {
  response_var <- all.vars(formula)[1]
  model_vars <- unique(c(all.vars(formula), cluster_var))
  model_vars <- model_vars[model_vars %in% names(data)]

  dat <- data %>%
    dplyr::select(dplyr::all_of(model_vars)) %>%
    dplyr::filter(dplyr::if_all(dplyr::everything(), ~ !is.na(.)))

  if (nrow(dat) == 0) {
    stop("No complete cases available for model: ", deparse(formula))
  }

  model <- stats::glm(formula, family = poisson(link = "log"), data = dat)

  cluster <- dat[[cluster_var]]

  if (!is.null(cluster) && length(unique(cluster)) > 1) {
    vcov_robust <- sandwich::vcovCL(model, cluster = cluster, type = "HC0")
  } else {
    vcov_robust <- sandwich::vcovHC(model, type = "HC0")
  }

  ct <- lmtest::coeftest(model, vcov. = vcov_robust)

  results <- tibble::tibble(
    term = rownames(ct),
    estimate = as.numeric(ct[, 1]),
    robust_se = as.numeric(ct[, 2]),
    statistic = as.numeric(ct[, 3]),
    p_value = as.numeric(ct[, 4]),
    irr = exp(estimate),
    conf_low = exp(estimate - 1.96 * robust_se),
    conf_high = exp(estimate + 1.96 * robust_se),
    n_obs = nrow(dat),
    n_events = sum(dat[[response_var]], na.rm = TRUE)
  )

  dispersion <- sum(stats::residuals(model, type = "pearson")^2) / model$df.residual

  list(
    model = model,
    robust_table = results,
    model_data = dat,
    dispersion = dispersion,
    response_var = response_var
  )
}

# Import and cleaning ----
## Import data ----
raw <- readxl::read_excel(data_path) %>% janitor::clean_names()

## Prepare the character-level analysis dataset ----
analysis_data <- raw %>%
  mutate(
    # Variable format
    character_id = as.integer(character_id),
    character_name = str_squish(as.character(character_name)),
    play_title = str_squish(as.character(play_title)),
    genre = str_squish(as.character(genre)),
    profession_primary = str_squish(as.character(profession_primary)),
    social_status = str_squish(as.character(social_status)),
    gender = str_squish(as.character(gender)),
    character_status = str_squish(as.character(character_status)),
    acts_survived = as.numeric(acts_survived),
    death_type_clean = str_squish(as.character(death_type)),
    death_on_stage_clean = str_squish(as.character(death_on_stage)),
    supernatural_involvement_clean = str_squish(as.character(supernatural_involvement)),
    betrayal_exposure_clean = str_squish(as.character(betrayal_exposure)),
    # Dichotomise
    death_event = yn_to01(dies_during_play),
    suicide_event = yn_to01(suicide),
    poisoning_event = yn_to01(poisoning),
    execution_event = yn_to01(execution),
    battle_related_event = yn_to01(battle_related),
    messenger_role_event = yn_to01(messenger_role),
    supernatural_exposure = ifelse(
      is.na(supernatural_involvement_clean) | supernatural_involvement_clean == "" | str_to_lower(supernatural_involvement_clean) == "none", 0, 1)
  )
# Code missing values as 0 for the event and messenger-role indicators listed below
analysis_data <- analysis_data %>% mutate(
    death_event = ifelse(is.na(death_event), 0, death_event),
    suicide_event = ifelse(is.na(suicide_event), 0, suicide_event),
    poisoning_event = ifelse(is.na(poisoning_event), 0, poisoning_event),
    execution_event = ifelse(is.na(execution_event), 0, execution_event),
    battle_related_event = ifelse(is.na(battle_related_event), 0, battle_related_event),
    messenger_role_event = ifelse(is.na(messenger_role_event), 0, messenger_role_event)
  )
analysis_data <- analysis_data %>% mutate(
    # Character-acts are the denominator for incidence analyses.
    # Values <=0 are set to 0.5 to avoid zero exposure in offset models.
    # This mainly affects prologues/choruses/liminal figures, if present.
    character_acts = dplyr::case_when(
      is.na(acts_survived) ~ NA_real_,
      acts_survived <= 0 ~ 0.5,
      TRUE ~ acts_survived
    ),
    year_cut = cut(year, breaks = c(1500, 1600, 1608, Inf), labels = c("1588-1600", "1601-1608", "1609-1613"), right = T), # Play periods: 1588–1600, 1601–1608, and 1609–1613
    death_on_stage_category = dplyr::case_when(
      death_event == 0 ~ "No death",
      str_detect(death_on_stage_clean, regex("^yes$", ignore_case = TRUE)) ~ "On-stage",
      str_detect(death_on_stage_clean, regex("off", ignore_case = TRUE)) ~ "Off-stage",
      str_detect(death_on_stage_clean, regex("^no$", ignore_case = TRUE)) ~ "Off-stage or not shown",
      TRUE ~ "Unknown"
    ),
    onstage_death_event = ifelse(death_on_stage_category == "On-stage", 1, 0),
    offstage_death_event = ifelse( death_event == 1 & death_on_stage_category %in% c("Off-stage", "Off-stage or not shown"), 1, 0 ),
    violent_death_event = ifelse( 
      death_event == 1 & str_detect( death_type_clean, regex("violent|battle|execution|murder|killed|stab|poison|suicide", ignore_case = TRUE)), 1, 0 ),
    natural_death_event = ifelse(
      death_event == 1 & str_detect(death_type_clean, regex("^natural$", ignore_case = TRUE)), 1, 0 ),
    supernatural_death_event = ifelse(death_event == 1 & str_detect(death_type_clean, regex("supernatural", ignore_case = TRUE)), 1, 0 ),
    betrayal_exposure_cat = dplyr::case_when( str_to_lower(betrayal_exposure_clean) %in% c("low", "medium", "high") ~ betrayal_exposure_clean, TRUE ~ "Unknown")
)

# Profession classification and variable merging for modelling purposes
analysis_data <- analysis_data %>%
  mutate(
    profession_lower = str_to_lower(profession_primary),
    profession_group = dplyr::case_when(
      str_detect(profession_lower, "king|queen|prince|princess|duke|duchess|emperor|monarch|ruler|governor") ~
        "Royalty and rulers",
      str_detect(profession_lower, "noble|lord|lady|gentleman|gentlewoman|courtier|\\bcount\\b|earl|baron|knight|senator|tribune|counsellor|councillor|advisor|ambassador") ~
        "Nobility and court",
      str_detect(profession_lower, "soldier|general|captain|officer|guard|warrior|marshal|military") ~
        "Military and security",
      str_detect(profession_lower, "messenger|herald|chorus|prologue|epilogue") ~
        "Messengers",
      str_detect(profession_lower, "friar|priest|clergy|cardinal|bishop|nun|abbess|prophet|soothsayer|curate|parish") ~
        "Clergy and prophecy",
      str_detect(profession_lower, "physician|doctor|healer|apothecary|surgeon") ~
        "Medical professions",
      str_detect(profession_lower, "servant|attendant|page|steward|nurse|waiting|butler|housekeeper|jailer|gaoler|executioner") ~
        "Servants and institutional staff",
      str_detect(profession_lower, "witch|ghost|spirit|god|goddess|apparition|fairy|supernatural") ~
        "Supernatural beings",
      str_detect(profession_lower, "merchant|tradesman|artisan|fisherman|sailor|mariner|pirate|shepherd|clown|fool|jester|citizen|commoner|countryman|countrywoman|laborer|rogue|bawd|courtesan|host|innkeeper|musician|singer") ~
        "Commoners, trades, and performers",
      TRUE ~ "Other or unclassified"
    ),
    genre = safe_factor(genre),
    gender = safe_factor(gender),
    social_status = safe_factor(social_status),
    character_status = safe_factor(character_status),
    profession_group = factor(profession_group),
    supernatural_exposure = factor(supernatural_exposure),
    # Group all values other than "High" into the "Low/Medium" betrayal exposure category
    betrayal_exposure_cat = ifelse(betrayal_exposure_cat %in% "High", "High", "Low/Medium"),
    betrayal_exposure_cat = factor(betrayal_exposure_cat, levels = c("Low/Medium", "High")),
    # Group characters into three narrative roles: minor, supporting, and protagonist or antagonist
    character_status = ifelse(character_status %in% "Minor", "Minor", ifelse(character_status %in% c("Primary antagonist", "Primary protagonist", "Supporting antagonist"), "Protagonist or antagonist", "Supporting")),
    messenger_role_factor = factor( ifelse(messenger_role_event == 1, "Messenger role", "No messenger role") )
  ) %>%
  mutate(
    profession_group_model = forcats::fct_lump_min(profession_group, min = 10, other_level = "Other or rare professions"),
    profession_group_model = relevel_if_present(profession_group_model, "Commoners, trades, and performers"),
    gender = relevel_if_present(gender, "Man"),
    social_status = relevel_if_present(social_status, "Commoner"),
    character_status = relevel_if_present(character_status, "Minor"),
    supernatural_exposure = relevel_if_present(supernatural_exposure, "None"),
    messenger_role_factor = relevel_if_present(messenger_role_factor, "No messenger role")
  )


# Descriptive analyses ----
# Summarise the cohort across all plays
overall_summary <- analysis_data %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    n_genres = n_distinct(genre),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    onstage_deaths = sum(onstage_death_event, na.rm = TRUE),
    offstage_deaths = sum(offstage_death_event, na.rm = TRUE),
    violent_deaths = sum(violent_death_event, na.rm = TRUE),
    natural_deaths = sum(natural_death_event, na.rm = TRUE),
    supernatural_deaths = sum(supernatural_death_event, na.rm = TRUE),
    suicides = sum(suicide_event, na.rm = TRUE),
    poisonings = sum(poisoning_event, na.rm = TRUE),
    executions = sum(execution_event, na.rm = TRUE),
    battle_related = sum(battle_related_event, na.rm = TRUE)
  ) %>%
  add_rate_columns()
# Summarise mortality by genre, play, social status, and other cohort characteristics
by_genre <- analysis_data %>%
  group_by(genre) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts))

by_play <- analysis_data %>%
  group_by(play_title, genre) %>%
  summarise(
    n_characters = n(),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts), play_title)

by_social <- analysis_data %>%
  group_by(social_status) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts))

by_character <- analysis_data %>%
  group_by(character_status) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts))

by_battle <- analysis_data %>%
  group_by(battle_related) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts))

by_year <- analysis_data %>%
  group_by(year_cut) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts))

by_betrayal <- analysis_data %>%
  group_by(betrayal_exposure_cat) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts))

by_supernatural <- analysis_data %>%
  group_by(supernatural_exposure) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    onstage_deaths = sum(onstage_death_event, na.rm = TRUE),
    offstage_deaths = sum(offstage_death_event, na.rm = TRUE),
    violent_deaths = sum(violent_death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts))

by_profession_group <- analysis_data %>%
  group_by(profession_group) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    onstage_deaths = sum(onstage_death_event, na.rm = TRUE),
    offstage_deaths = sum(offstage_death_event, na.rm = TRUE),
    violent_deaths = sum(violent_death_event, na.rm = TRUE),
    suicides = sum(suicide_event, na.rm = TRUE),
    poisonings = sum(poisoning_event, na.rm = TRUE),
    executions = sum(execution_event, na.rm = TRUE),
    battle_related = sum(battle_related_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(incidence_rate_per_100_character_acts))

by_profession_primary <- analysis_data %>%
  group_by(profession_primary) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(deaths), desc(incidence_rate_per_100_character_acts), profession_primary)

by_country <- analysis_data %>%
  group_by(country) %>%
  summarise(
    n_characters = n(),
    n_plays = n_distinct(play_title),
    character_acts_total = sum(character_acts, na.rm = TRUE),
    deaths = sum(death_event, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  add_rate_columns() %>%
  arrange(desc(deaths), desc(incidence_rate_per_100_character_acts), country)

# Count deaths by type and whether they occur on stage, then summarise death types within each profession group
death_modes <- analysis_data %>%
  filter(death_event == 1) %>%
  count(death_type_clean, death_on_stage_clean, sort = TRUE, name = "n_deaths")
death_modes <- death_modes %>% pivot_wider(names_from = death_on_stage_clean, values_from = n_deaths, values_fill = 0)
death_type_by_profession <- analysis_data %>%
  filter(death_event == 1) %>%
  count(profession_group, death_type_clean, sort = TRUE, name = "n_deaths") %>%
  group_by(profession_group) %>%
  mutate(percent_within_profession_deaths = 100 * n_deaths / sum(n_deaths)) %>%
  ungroup()

# Among deaths with a recorded type, calculate the percentage in each category
table(analysis_data$death_type[analysis_data$death_event==1]) %>% prop.table()*100
# Calculate the rate for each death type per 100 character-acts of follow-up across the cohort
table(analysis_data$death_type[analysis_data$death_event==1])/sum(analysis_data$character_acts)*100
# Export the death-mode and profession-specific summaries to separate sheets in the same Excel workbook
write.xlsx(death_modes %>% as.data.frame(), file = file.path(tables_dir, "deaths-descriptive.xlsx"), sheetName = "Death-modes", row.names = F)
write.xlsx(death_type_by_profession %>% as.data.frame(), file = file.path(tables_dir, "deaths-descriptive.xlsx"), sheetName = "Death-type-by-profession", row.names = F, append = T)

# Modelling ----
# 1) Poisson regression estimates mortality rate ratios using character-acts as time at risk
# 2) Cox regression estimates hazard ratios. Event times are recorded in acts, so ties are common
# 3) Restricted mean survival time (RMST) summarises mean survival through five acts
# 4) Pooled logistic regression estimates the probability of death per act separately for acts 1–3 and 4–5

## Poisson regression for mortality rates per 100 character-acts ----
# The outcome is death during the play (1 = death, 0 = no recorded death)
# Use log(character_acts) as the offset to account for each character's time at risk
# Cluster robust standard errors by play_title to account for correlation among characters in the same play

# Define the covariates for the fully adjusted Poisson model
COV <- "social_status + genre + gender + character_status + supernatural_exposure + betrayal_exposure_cat + year_cut"
fom <- as.formula(paste0("death_event ~ ", COV, " + offset(log(character_acts))"))

# Fit successive Poisson models, adding covariates at each step
main_model_1 <- fit_poisson_robust( death_event ~ social_status + offset(log(character_acts)), data = analysis_data )
summary(main_model_1$model)
main_model_2 <- fit_poisson_robust( death_event ~ social_status + genre + gender + offset(log(character_acts)), data = analysis_data )
summary(main_model_2$model)
lrtest(main_model_1$model, main_model_2$model) # Test whether adding genre and gender improves model fit beyond social status alone.
main_model_3 <- fit_poisson_robust(fom, data = analysis_data)
summary(main_model_3$model)
car::vif(main_model_3$model) # Examine variance inflation in the fully adjusted Poisson model
lrtest(main_model_2$model, main_model_3$model) # Test whether adding character status, supernatural exposure, betrayal exposure, and period of composition improves model fit.

main_model_summary <- bind_rows(
  main_model_1$robust_table %>% mutate(model = "Model 1: social status only"),
  main_model_2$robust_table %>% mutate(model = "Model 2: social status, genre, and gender"),
  main_model_3$robust_table %>% mutate(model = "Model 3: fully adjusted")
) %>% dplyr::select(model, everything())

main_model_summary <- main_model_summary %>% mutate(
  IRR = sprintf("%.2f [%.2f, %.2f]", irr, conf_low, conf_high)
)

write.xlsx(main_model_summary, file.path(models_dir, "models.xlsx"))

# Check the Poisson model for overdispersion and fit a negative binomial model as a sensitivity analysis 
overdispersion_summary <- tibble::tibble(
  model = c("main_model_1", "main_model_2", "main_model_3"),
  dispersion = c(main_model_1$dispersion, main_model_2$dispersion, main_model_3$dispersion)
)
overdispersion_summary

# Negative binomial sensitivity model.
# This is mainly a robustness check; convergence may be unstable with sparse categories.
nb_data <- analysis_data %>%
  dplyr::select( death_event, profession_group_model, genre, gender, social_status, character_status, messenger_role_factor, 
                 supernatural_exposure, betrayal_exposure_cat, character_acts, play_title, year_cut) %>%
  filter(if_all(everything(), ~ !is.na(.)))

# Fit the negative binomial model using the same formula and observations as Poisson model 3.
nb_model <- MASS::glm.nb(fom, data = main_model_3$model_data)
broom::tidy(nb_model, exponentiate = TRUE, conf.int = TRUE)
summary(nb_model)

# Compare the two models using AIC. Lower values indicate a better fit after accounting for model complexity.
AIC(nb_model, main_model_3$model)

## Survival analysis ----
# Include only characters with complete data on follow-up time (character-acts) and death status.
survival_data <- analysis_data %>% filter(!is.na(character_acts), !is.na(death_event)) %>%
  mutate( surv_time = character_acts, # define survival time in character-acts
          surv_event = death_event, # define survival event = death (1) or censoring (0) at some point up to play end (time = 5)
          profession_group_surv = profession_group_model ) # just rename profession to be used later
### Simulate the timing of supernatural exposure ----
# For characters coded as exposed, draw an onset act using probabilities that depend on whether the character dies during follow-up.
set.seed(2604) # Make the simulated exposure times reproducible
survival_data <- survival_data %>% mutate(
  sup_bin = supernatural_exposure == 1, # Identify characters coded as exposed in the dataset
  # Draw two possible onset acts per character - The probabilities are illustrative
  t_early = sample(1:5, n(), replace = TRUE, prob = c(.40, .25, .20, .10, .05)), 
  t_late  = sample(1:5, n(), replace = TRUE, prob = c(.05, .20, .25, .20, .30)),
  
  # For exposed characters, use the draw favouring earlier onset for those who die
  t_sup   = ifelse(sup_bin, ifelse(surv_event == 1, t_early, t_late), NA_real_),
  # Retain the simulated onset only if it occurs before death or censoring
  timeto_supernatural_exposure = ifelse(!is.na(t_sup) & t_sup >= surv_time, NA_real_, t_sup),
  
  # Use Inf to keep characters without a valid onset unexposed throughout follow-up in the Cox model
  tv_supernatural_exposure = ifelse(is.na(timeto_supernatural_exposure), Inf, timeto_supernatural_exposure)
) %>% dplyr::select(-t_early, -t_late)

# Cross-tabulate simulated exposure onset and follow-up time.
table(survival_data$tv_supernatural_exposure, survival_data$surv_time, exclude = F)


### Kaplan–Meier curves by genre, social status, and period of composition ----
km_by_genre <- survival::survfit( survival::Surv(surv_time, surv_event) ~ genre, data = survival_data )
km_by_social_status <- survival::survfit( survival::Surv(surv_time, surv_event) ~ social_status, data = survival_data )
km_by_year <- survival::survfit( survival::Surv(surv_time, surv_event) ~ year_cut, data = survival_data )

bg_color <- "white"

col_genre <- c("#D55E00", "#363636", "#0072B2")
col_status <- c("#009E73", "#D55E00", "#0072B2", "#CC79A7")
col_year <- c("#009E73", "#D55E00", "#0072B2")

# By genre
png(file = file.path(figures_dir, "Kaplan_Meier.png"), width = 2000, height = 1000, res = 150)

par(mfrow = c(1, 3), bg = bg_color, family = font2, cex = 1.1, cex.lab = 1.2, cex.main = 1.2, cex.axis = 1.2)
plot(km_by_genre, ylim = c(.5, 1), lty = c(1, 2, 3), lwd = 2, col = col_genre, xlab = "Time (acts)", ylab = "Survival probability", 
     mark.time = TRUE, mark = 3, cex = 0.6, bty = "l", axes = FALSE, main = "Survival by genre")
axis(1, at = seq(0, 5, by = 1))
axis(2, at = seq(0, 1, by = .2), las = 2)
abline(h = seq(0, 5, by = 1), col = "gray90", lty = 3)
abline(v = seq(0, 5, by = 1), col = "gray90", lty = 3)
legend("bottomleft", legend = str_replace(names(km_by_genre$strata),"genre=", ""), lty = c(1, 2, 3),
       lwd = 2, col = col_genre, bty = "n", cex = 0.7)

# By social status 
plot(km_by_social_status, ylim = c(.5, 1), col = col_status, lty = 2, lwd = 2, xlab = "Time (acts)", ylab = "Survival probability", 
     mark.time = TRUE, mark = 3, cex = 0.6, bty = "l", axes = FALSE, main = "Survival by social status")
axis(1, at = seq(0, 5, by = 1))
axis(2, at = seq(0, 1, by = .2), las = 2)
abline(h = seq(0, 5, by = 1), col = "gray90", lty = 3)
abline(v = seq(0, 5, by = 1), col = "gray90", lty = 3)
legend("bottomleft", legend = str_replace(names(km_by_social_status$strata),"social_status=", ""), lty = 2,
       lwd = 2, col = col_status, bty = "n", cex = 0.7)

# By year 
plot(km_by_year, ylim = c(.5, 1), col = col_year, lty = 2, lwd = 2, xlab = "Time (acts)", ylab = "Survival probability", 
     mark.time = TRUE, mark = 3, cex = 0.6, bty = "l", axes = FALSE, main = "Survival by period of composition")
axis(1, at = seq(0, 5, by = 1))
axis(2, at = seq(0, 1, by = .2), las = 2)
abline(h = seq(0, 5, by = 1), col = "gray90", lty = 3)
abline(v = seq(0, 5, by = 1), col = "gray90", lty = 3)
legend("bottomleft", legend = c("Early period (1588-1600)", "Middle period (1601-1608)", "Late period (1609-1613)"), lty = 2,
       lwd = 2, col = col_year, bty = "n", cex = 0.7)
par(mfrow = c(1, 1))
dev.off()

## Cox proportional hazards models ----
taus <- c(3, 5) # Estimate cumulative mortality risk differences at three and five acts
tt_fun <- function(x, t, ...) as.numeric(t > x) # Code exposure as 1 only when time t exceeds the simulated onset time x
ties = "breslow" # Use the Breslow approximation for tied death times
n_boot = 2000 # Use 2,000 bootstrap replicates, resampling plays with replacement


### Helper functions for Cox regression ----
# Estimate standardised mortality risk differences by comparing each level of group_var
# with the reference level at the selected follow-up times.
cox_rd <- function(fit, data, group_var, taus) {
  # Compute the reference survival curve once for all comparisons in this call.
  basefit <- survival::survfit(fit)
  
  # Use the first level of the grouping variable as the reference for risk differences.
  levs <- levels(as.factor(data[[group_var]]))
  ref <- levs[1]
  
  # For each follow-up time, find the last point on the survival curve at or before that time
  time_idx <- purrr::map_int(taus, function(tau) max(which(basefit$time <= tau)))
  
  # Estimate standardised mortality risk at each follow-up time for the selected group level
  risk_at_taus <- function(lvl) {
    nd <- data
    # Assign every character to the selected level and retain their observed values for all other covariates
    nd[[group_var]] <- factor(lvl, levels = levs)
    # Predict each character's centred linear predictor under this assignment
    lp <- predict(fit, newdata = nd, type = "lp")
        # Extract reference survival at each follow-up time
    s0 <- basefit$surv[time_idx]
    # At each time, calculate each character's predicted risk of death and average it across the cohort
    purrr::map_dbl(seq_along(taus), function(k) {
      mean(1 - s0[k]^exp(lp))
    })
  }
 
  purrr::map_dfr(levs, function(lvl) {
    tibble::tibble(level = lvl, tau = taus, risk = risk_at_taus(lvl))
  }) %>%
    dplyr::group_by(tau) %>%
    dplyr::mutate(risk_difference = risk - risk[level == ref]) %>%
    dplyr::ungroup() %>% mutate(term = paste0(group_var, level))
}
# Bootstrap the Cox model by resampling whole plays with replacement.
cox_boot_ci <- function(formula, data, tt_fun = NULL, ties = "breslow", n_boot = 2000, label = "") {
  play_ids <- unique(data$play_title) # Identify the plays available for resampling.
  taus <- c(3, 5) # Estimate cumulative mortality risk differences at three and five acts.
  # Extract the terms on the right-hand side of the model formula.
  rhs_terms <- attr(stats::terms(formula), "term.labels")
  # Exclude cluster() and tt() terms when selecting variables for risk comparisons.
  groupvars <- rhs_terms[!grepl("^cluster\\(|^tt\\(", rhs_terms)]
  # Split the data once so each bootstrap draw retrieves all characters from the selected play.
  data_by_play <- base::split(data, data$play_title)
  
  set.seed(2604) # Make the sequence of bootstrap samples reproducible.
  boots <- purrr::map_dfr(seq_len(n_boot), function(i) {
    # Draw as many plays as in the original sample, with replacement.
    sampled_plays <- sample(play_ids, length(play_ids), replace = TRUE)
    
    # Include all characters from each sampled play, once for each time the play is drawn.
    d_boot <- dplyr::bind_rows(data_by_play[sampled_plays])
    
    # Set the formula environment to the current bootstrap iteration.
    formula_i <- formula
    environment(formula_i) <- environment()
    
    # Refit the Cox model, applying the time transformation when supplied.
    fit <- tryCatch(
      if (!is.null(tt_fun)) coxph(formula_i, data = d_boot, ties = ties, tt = tt_fun)
      else coxph(formula_i, data = d_boot, ties = ties),
      error = function(e) NULL
    )
    if (is.null(fit)) return(NULL) # Skip this replicate if the Cox model fit fails.
    
    # Extract hazard ratios and label them with the bootstrap iteration.
    hr_out <- broom::tidy(fit, exponentiate = TRUE) %>% dplyr::mutate(iteration = i)
    
    # For each grouping variable, estimate standardised mortality risk differences
    # at three and five acts, using the reference level for comparison.
    rd_out <- purrr::map_dfr(groupvars, function(gv) {
      tryCatch(
        cox_rd(fit, d_boot, group_var = gv, taus = taus) %>%
          dplyr::rename(level = 1) %>% # Use a common column name across grouping variables.
          dplyr::mutate(group_var = gv, iteration = i),
        error = function(e) NULL
      )
    })
    
    # Return the hazard ratios alone if no risk differences are available for this replicate.
    if (nrow(rd_out) == 0) return(hr_out)
    
    # Match each risk difference to its hazard ratio using the model term.
    rd_out %>% dplyr::mutate(term = paste0(group_var, level)) %>%
      dplyr::left_join(hr_out %>% dplyr::select(-iteration) %>% dplyr::rename(HR = estimate), by = "term")
  }, .progress = paste("Bootstrap:", label))
  boots
}

# Add percentile bootstrap confidence intervals for hazard ratios and risk differences.
add_boot_hr <- function(res, tidy_full, boots) {
  quant <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
  
  # For each term and measure, use the 2.5th and 97.5th percentiles of the
  # available bootstrap estimates as the limits of the 95% confidence interval.
  boot_ci <- boots %>% 
    dplyr::group_by(term) %>%
    dplyr::summarise(HR_boot_lo = quant(HR, .025), HR_boot_hi = quant(HR, .975), 
                     RD_at_act3_boot_lo = quant(RD_at_act3, .025), RD_at_act3_boot_hi = quant(RD_at_act3, .975), 
                     RD_at_act5_boot_lo = quant(RD_at_act5, .025), RD_at_act5_boot_hi = quant(RD_at_act5, .975), 
                     .groups = "drop")
  
  # Pair each original-sample estimate with its bootstrap interval and add it to the results table.
  tidy_full %>%
    dplyr::select(term, HR, RD_at_act3, RD_at_act5) %>%
    dplyr::left_join(boot_ci, by = "term") %>%
    dplyr::mutate(HR_boot = sprintf("%.2f [%.2f, %.2f]", HR, HR_boot_lo, HR_boot_hi),
                  RD_at_act3_boot = sprintf("%.2f [%.2f, %.2f]", RD_at_act3, RD_at_act3_boot_lo, RD_at_act3_boot_hi),
                  RD_at_act5_boot = sprintf("%.2f [%.2f, %.2f]", RD_at_act5, RD_at_act5_boot_lo, RD_at_act5_boot_hi)) %>%
    dplyr::select(term, HR_boot, RD_at_act3_boot, RD_at_act5_boot) %>%
    dplyr::right_join(res, by = "term") %>%
    dplyr::relocate(term, HR_boot, RD_at_act3_boot, RD_at_act5_boot) %>% dplyr::select(-HR)
}

### Cox model specifications ----
# Figure A1 in the Supplementary Material shows the hypothesised relationships among the variables
CRUDE <- "social_status"
COV_ENTRY <- "social_status + genre + gender + year_cut" # Adjust the social status comparison for genre, gender, and period of composition - Entry adjustment
ENTRY <- strsplit(COV_ENTRY, " \\+ ")[[1]]

COV_EXTENDED <- paste(
  COV_ENTRY,
  "character_status + supernatural_exposure + betrayal_exposure_cat",
  sep = " + "
) # Extend the entry-adjusted model by adding character status, supernatural exposure, and betrayal exposure
EXTENDED <- strsplit(COV_EXTENDED, " \\+ ")[[1]]

#### Crude Cox model for social status ----
cox_crude <- coxph(
  Surv(surv_time, surv_event) ~ social_status + cluster(play_title),
  data = survival_data,
  ties = "breslow"
)
survival::cox.zph(cox_crude) # Use scaled Schoenfeld residuals to test whether covariate effects vary over follow-up
cox.crude.tidy <- broom::tidy(cox_crude, exponentiate = TRUE, conf.int = TRUE) %>% mutate(
  HR = sprintf("%.2f [%.2f, %.2f]", estimate, conf.low, conf.high)
) 
# Estimate mortality risk differences at three and five acts for each social status category relative to the reference category
rd <- cox_rd(cox_crude, survival_data, group_var = "social_status", taus)
cox.crude.tidy <- cox.crude.tidy %>% left_join(rd, by = "term") %>% rename(fHR = HR, HR = estimate) %>% 
  dplyr::select(-risk) %>% pivot_wider(names_from = tau, names_prefix = "RD_at_act", values_from = risk_difference) # Store the three-act and five-act risk differences in separate columns
cox.crude.res <- cox.crude.tidy %>% dplyr::select(term, HR)
# Resample plays with replacement to obtain bootstrap intervals for hazard ratios and risk differences
boots.crude <- cox_boot_ci(formula = Surv(surv_time, surv_event) ~ social_status + cluster(play_title), data = survival_data, label = "Cox_crude")
boots.crude <- boots.crude %>% dplyr::select(-risk) %>% pivot_wider(names_from = tau, names_prefix = "RD_at_act", values_from = risk_difference) # Store the three-act and five-act risk differences in separate columns
cox.crude.res <- add_boot_hr(cox.crude.res, cox.crude.tidy, boots.crude)
cox.crude.res
write.xlsx(cox.crude.res %>% as.data.frame(), file.path(models_dir, "models.xlsx"), sheetName = "Cox_crude", append = T, row.names = F, showNA = F)

#### Entry-adjusted Cox model ----
cox_entry_formula <- as.formula(paste0(
  "Surv(surv_time, surv_event) ~ ", # Each character contributes a follow-up time and an indicator of death (1) or censoring (0)
  COV_ENTRY,
  " + cluster(play_title)"
))
cox_entry <- coxph(
  cox_entry_formula,
  data = survival_data, 
  ties = "breslow" # Use the Breslow approximation for tied death times
)
survival::cox.zph(cox_entry) # Test the proportional hazards assumption for the entry-adjusted model
ggcoxzph(cox.zph(cox_entry)) # Plot scaled Schoenfeld residuals to inspect how covariate effects vary over follow-up
cox.entry.tidy <- broom::tidy(cox_entry, exponentiate = TRUE, conf.int = TRUE) %>% mutate(
  HR = sprintf("%.2f [%.2f, %.2f]", estimate, conf.low, conf.high)
)
# For each model variable, estimate standardised mortality risk differences at three and five acts relative to its reference category
rd <- list()
for (x in ENTRY){ rd[[x]] <- cox_rd(cox_entry, survival_data, group_var = x, taus) }
rd <- bind_rows(rd)
cox.entry.tidy <- cox.entry.tidy %>% left_join(rd, by = "term") %>% rename(fHR = HR, HR = estimate) %>% 
  dplyr::select(-risk) %>% pivot_wider(names_from = tau, names_prefix = "RD_at_act", values_from = risk_difference) # Store the three-act and five-act risk differences in separate columns
cox.entry.res <- cox.entry.tidy %>% dplyr::select(term, HR)
# Resample plays with replacement to obtain bootstrap intervals for hazard ratios and risk differences
boots.entry <- cox_boot_ci(cox_entry_formula, survival_data, label = "Cox_entry")
boots.entry <- boots.entry %>% dplyr::select(-risk) %>% pivot_wider(names_from = tau, names_prefix = "RD_at_act", values_from = risk_difference) # Store the three-act and five-act risk differences in separate columns
cox.entry.res <- add_boot_hr(cox.entry.res, cox.entry.tidy, boots.entry)
cox.entry.res

write.xlsx(cox.entry.res %>% as.data.frame(), file.path(models_dir, "models.xlsx"), sheetName = "Cox_entry", append = T, row.names = F, showNA = F)

#### Extended descriptive Cox model ----
cox_extended_formula <- as.formula(paste0(
  "Surv(surv_time, surv_event) ~ ",
  COV_EXTENDED,
  " + cluster(play_title)"
))
cox_extended <- coxph(
  cox_extended_formula,
  data = survival_data,
  ties = "breslow"
)
survival::cox.zph(cox_extended)
cox.extended.tidy <- broom::tidy(cox_extended, exponentiate = TRUE, conf.int = TRUE) %>% mutate(
  HR = sprintf("%.2f [%.2f, %.2f]", estimate, conf.low, conf.high)
)
# For each model variable, estimate standardised mortality risk differences at three and five acts relative to its reference category
rd <- list()
for (x in EXTENDED){ rd[[x]] <- cox_rd(cox_extended, survival_data, group_var = x, taus) }
rd <- bind_rows(rd)
cox.extended.tidy <- cox.extended.tidy %>% left_join(rd, by = "term") %>% rename(fHR = HR, HR = estimate) %>% 
  dplyr::select(-risk) %>% pivot_wider(names_from = tau, names_prefix = "RD_at_act", values_from = risk_difference) # Store the three-act and five-act risk differences in separate columns
cox.extended.res <- cox.extended.tidy %>% dplyr::select(term, HR)
# Resample plays with replacement to obtain bootstrap intervals for hazard ratios and risk differences
boots.extended <- cox_boot_ci(cox_extended_formula, survival_data, label = "Cox_extended")
boots.extended <- boots.extended %>% dplyr::select(-risk) %>% pivot_wider(names_from = tau, names_prefix = "RD_at_act", values_from = risk_difference) # Store the three-act and five-act risk differences in separate columns
cox.extended.res <- add_boot_hr(cox.extended.res, cox.extended.tidy, boots.extended)
cox.extended.res

write.xlsx(cox.extended.res %>% as.data.frame(), file.path(models_dir, "models.xlsx"), sheetName = "Cox_extended", append = T, row.names = F, showNA = F)

# Export the term-specific and global tests of the proportional hazards assumption.
schoenfeld_models <- list(
  "Crude" = cox_crude,
  "Entry-adjusted" = cox_entry,
  "Extended descriptive" = cox_extended
)

schoenfeld_results <- purrr::imap_dfr(schoenfeld_models, function(fit, model_name) {
  as.data.frame(survival::cox.zph(fit)$table) %>%
    tibble::rownames_to_column("term") %>%
    dplyr::mutate(model = model_name, .before = term)
})

xlsx::write.xlsx(
  schoenfeld_results,
  file = file.path(models_dir, "models.xlsx"),
  sheetName = "Schoenfeld_tests",
  append = TRUE,
  row.names = FALSE
)

#### Extended Cox model with simulated timing of supernatural exposure ----
cox_extended_tv_formula <- as.formula(paste0(
  "Surv(surv_time, surv_event) ~ ",
  str_replace(COV_EXTENDED, "supernatural_exposure", " tt(tv_supernatural_exposure)"), # Use the simulated onset time to update each character's exposure status during follow-up
  " + cluster(play_title)"
))
cox_extended_tv <- coxph(
  cox_extended_tv_formula,
  tt = tt_fun,
  data = survival_data,
  ties = "breslow"
)
summary(cox_extended_tv)
cox.extended.tidy.tv <- broom::tidy(cox_extended_tv, exponentiate = TRUE, conf.int = TRUE) %>% mutate(
  HR = sprintf("%.2f [%.2f, %.2f]", estimate, conf.low, conf.high)
)
write.xlsx(cox.extended.tidy.tv %>% as.data.frame(), file.path(models_dir, "models.xlsx"), sheetName = "Cox_extended_TV-supernatural", append = T, row.names = F, showNA = F)



## Restricted mean survival time (RMST) ----
tau_val <- 5  # Restrict mean survival time to the first five acts of follow-up.

# Compare each level of the grouping variable with its reference level.
# Obtain percentile confidence intervals by resampling whole plays.
rmst_by_group_boot <- function(data, time_var, status_var, group_var, tau, adjust_vars = NULL, n_boot = 2000) {
  grp <- data[[group_var]]
  levs <- levels(as.factor(grp))
  if (length(levs) < 2) return(NULL)
  ref <- levs[1]; others <- levs[-1]  # Use the first factor level as the reference.
  play_ids <- unique(data$play_title)
  
  # Fit the same two-group model to the original data and to each bootstrap sample.
  fit_one <- function(d, lev) {
    arm <- as.numeric(d[[group_var]] == lev)  # Code the comparison level as 1 and the reference level as 0.
    cov_vars <- setdiff(adjust_vars, group_var)
    
    # For adjusted models, construct the covariate matrix and omit the intercept column.
    covs_df <- if (length(cov_vars) > 0)
      model.matrix(~ ., data = d[, cov_vars, drop = FALSE])[, -1, drop = FALSE] else NULL
    
    tryCatch(
      rmst2(time = d[[time_var]], status = d[[status_var]], arm = arm, tau = tau, covariates = covs_df),
      error = function(e) NULL  # Return NULL if rmst2() cannot fit this model.
    )
  }
  
  # Extract three measures through tau: the RMST difference (in acts), the RMST ratio,
  # and the ratio of restricted mean time lost (RMTL), where RMTL equals tau minus RMST.
  extract_all <- function(f, adjusted) {
    if (adjusted) {
      # Adjusted estimates are stored in a separate table for each measure, with one row per model term.
      dplyr::bind_rows(
        as.data.frame(f$RMST.difference.adjusted) %>% tibble::rownames_to_column("term") %>%
          dplyr::transmute(term, stat = "diff", value = coef),
        as.data.frame(f$RMST.ratio.adjusted) %>% tibble::rownames_to_column("term") %>%
          dplyr::transmute(term, stat = "rat", value = `exp(coef)`),
        as.data.frame(f$RMTL.ratio.adjusted) %>% tibble::rownames_to_column("term") %>%
          dplyr::transmute(term, stat = "rmtl", value = `exp(coef)`)
      )
    } else {
      # For an unadjusted model, all three measures come from the same two-group comparison table.
      u <- f$unadjusted.result
      tibble::tibble(
        term  = "arm",
        stat  = c("diff", "rat", "rmtl"),
        value = c(u["RMST (arm=1)-(arm=0)", "Est."],
                  u["RMST (arm=1)/(arm=0)", "Est."],
                  u["RMTL (arm=1)/(arm=0)", "Est."])
      )
    }
  }
  
  purrr::map_dfr(others, function(lvl) {
    # Restrict each comparison to characters in the selected level or the reference level.
    sub_data <- data[grp %in% c(ref, lvl), ]
    adjusted <- length(setdiff(adjust_vars, group_var)) > 0
    
    # Obtain point estimates from the original sample.
    point <- fit_one(sub_data, lvl)
    if (is.null(point)) return(NULL)  # Omit this comparison if the original model fit fails.
    point_est <- extract_all(point, adjusted)
    
    set.seed(2604)  # Use the same sequence of play draws for each comparison.
    boots <- purrr::map_dfr(seq_len(n_boot), function(i) {
      # Sample plays with replacement. Each draw contributes all eligible characters
      # from that play, including their records again if the play is drawn more than once.
      sampled_plays <- sample(play_ids, length(play_ids), replace = TRUE)
      d_boot <- purrr::map_dfr(sampled_plays, ~ sub_data[sub_data$play_title == .x, ])
      
      f <- fit_one(d_boot, lvl)
      if (is.null(f)) return(NULL)  # Skip this replicate if the bootstrap model fit fails.
      extract_all(f, adjusted) %>% dplyr::mutate(iteration = i)
    }, .progress = paste("Bootstrap: ", group_var, "-", lvl))
    
    # For each term and measure, use the 2.5th and 97.5th percentiles of the available
    # bootstrap estimates as the limits of the 95% confidence interval.
    quant <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
    boots_ci <- boots %>%
      dplyr::group_by(term, stat) %>%
      dplyr::summarise(lo = quant(value, .025), hi = quant(value, .975), .groups = "drop")
    
    # Report each original-sample estimate with its bootstrap interval.
    point_est %>%
      dplyr::left_join(boots_ci, by = c("term", "stat")) %>%
      dplyr::mutate(est_ci = sprintf("%.2f [%.2f, %.2f]", value, lo, hi)) %>%
      dplyr::select(term, stat, est_ci) %>%
      tidyr::pivot_wider(names_from = stat, values_from = est_ci,
                         names_glue = "RMST{toupper(substr(stat,1,1))}{substr(stat,2,nchar(stat))}") %>%
      dplyr::mutate(Variable = group_var, group_level = lvl,
                    n_boot_ok = dplyr::n_distinct(boots$iteration)) %>%  # Count replicates that returned results for this comparison.
      dplyr::relocate(Variable, group_level, term)
  })
}

# Analyse each listed variable in turn, using the remaining variables for adjustment.
rmst_all_vars_boot <- function(data, time_var, status_var, vars_to_test, tau, n_boot = 2000) {
  purrr::map_dfr(vars_to_test, function(v) {
    adj <- setdiff(vars_to_test, v)
    out <- rmst_by_group_boot(
      data = data, time_var = time_var, status_var = status_var,
      group_var = v, adjust_vars = adj, tau = tau, n_boot = n_boot
    )
    if (is.null(out)) return(NULL)
    out %>% dplyr::filter(term == "arm")  # Retain the contrast between the selected level and its reference.
  })
}

# Run each analysis with 2,000 play-level bootstrap replicates per comparison.

# Crude analysis: compare social status categories with the reference category.
rmst_results_unadj <- rmst_all_vars_boot(survival_data, time_var = "surv_time", status_var = "surv_event", tau = tau_val,
                                         vars_to_test = "social_status",
                                         n_boot = 2000)

# Entry-adjusted analysis: compare levels of each entry variable while adjusting for the other three.
rmst_results_entryadj <- rmst_all_vars_boot(survival_data, time_var = "surv_time", status_var = "surv_event", tau = tau_val,
                                            vars_to_test = c("social_status", "genre", "gender", "year_cut"),
                                            n_boot = 2000)

# Extended descriptive analysis: add character status, supernatural exposure, and betrayal exposure.
rmst_results_extendedadj <- rmst_all_vars_boot(survival_data, time_var = "surv_time", status_var = "surv_event", tau = tau_val,
                                               vars_to_test = c("social_status", "genre", "gender", "year_cut", "character_status", "supernatural_exposure", "betrayal_exposure_cat"),
                                               n_boot = 2000)

# Label each result by model before combining the three analyses.
rmst_results_unadj$model <- "Unadjusted RMST"
rmst_results_entryadj$model <- "Entry-adjusted RMST"
rmst_results_extendedadj$model <- "Extended-adjusted RMST"
rmst_results <- bind_rows(rmst_results_unadj, rmst_results_entryadj, rmst_results_extendedadj) %>% as.data.frame()

# Export the combined results to the RMST worksheet in models.xlsx.
write.xlsx(rmst_results, file = file.path(models_dir, "models.xlsx"), sheetName = "RMST", append = T, row.names = F, showNA = F)



## Pooled logistic regression for standardised cumulative mortality ----
# Use the same complete-case cohort for the crude, entry-adjusted, and extended descriptive analyses
pooled_base <- survival_data %>%
  dplyr::select(
    character_id, play_title, surv_time, surv_event,
    social_status, genre, gender, character_status,
    supernatural_exposure, betrayal_exposure_cat, year_cut
  ) %>%
  dplyr::filter(
    dplyr::if_all(dplyr::everything(), ~ !is.na(.))
  ) %>%
  dplyr::mutate(
    # Round follow-up up to the next whole act when needed and restrict the final act to the range 1–5
    followup_act = pmin(5L, pmax(1L, ceiling(as.numeric(surv_time)))),
    social_status = relevel_if_present(social_status, "Commoner")
  )
status_levels <- levels(pooled_base$social_status)
# Create one row per character per act of follow-up. For characters who die, record death in their final observed act
expand_character_acts <- function(data) {
  data %>%
    tidyr::uncount(
      weights = followup_act,
      .remove = FALSE,
      .id = "act_number"
    ) %>%
    dplyr::mutate(
      interval_event = as.integer(
        surv_event == 1 & act_number == followup_act
      ),
      act_factor = factor(act_number, levels = 1:5)
    )
}
pooled_data <- expand_character_acts(pooled_base)
pooled_early <- pooled_data %>% dplyr::filter(act_number <= 3)
pooled_late  <- pooled_data %>% dplyr::filter(act_number >= 4)

# Keep only the act levels observed in each period (acts 1–3 and 4–5)
pooled_early <- pooled_early %>% dplyr::mutate(act_factor = droplevels(act_factor))
pooled_late  <- pooled_late  %>% dplyr::mutate(act_factor = droplevels(act_factor))

#### Functions for period-specific models and standardised mortality curves ----
# Fit a logistic model for death during an act among characters still at risk, using the predictors supplied in set
fit_pooled <- function(d, set) {
  glm(
    as.formula(paste0("interval_event ~ ", paste0(set, collapse = " + "))),
    data = d, family = binomial("logit")
  )
}

# Report odds ratios with 95% confidence intervals based on standard errors clustered by play
tidy_cl <- function(fit, d) {
  vc <- sandwich::vcovCL(fit, cluster = d$play_title)
  lmtest::coeftest(fit, vcov = vc) %>%
    broom::tidy(conf.int = TRUE) %>%
    dplyr::mutate(OR = sprintf("%.2f [%.2f, %.2f]", exp(estimate), exp(conf.low), exp(conf.high)), p.value = round(p.value, 3)) %>%
    dplyr::select(term, OR, p.value)
}
fit_split <- function(long_data, set) {
  early <- long_data %>% dplyr::filter(act_number <= 3) %>%
    dplyr::mutate(act_factor = droplevels(act_factor))
  late  <- long_data %>% dplyr::filter(act_number >= 4) %>%
    dplyr::mutate(act_factor = droplevels(act_factor))
  list(early = fit_pooled(early, set), late = fit_pooled(late, set))
}

standardized_curve_split <- function(fit_e, fit_l, data) {
  s_e <- standardized_mortality(fit_e, data, acts = 1:3)
  s_l <- standardized_mortality(fit_l, data, acts = 4:5) %>%
    dplyr::left_join(
      s_e %>% dplyr::filter(act_number == 3) %>%
        dplyr::select(standardization_id, level, s3 = surv),
      by = c("standardization_id", "level")
    ) %>%
    dplyr::mutate(surv = surv * s3) %>%   # Multiply survival through act 3 by subsequent survival conditional on being alive at the end of act 3
    dplyr::select(-s3)
  dplyr::bind_rows(s_e, s_l) %>%
    dplyr::group_by(social_status = level, act_number) %>%
    dplyr::summarise(cumulative_mortality = 1 - mean(surv), .groups = "drop")
}


bootstrap_once <- function(iteration, set) {
  sampled_plays <- sample(play_ids, size = length(play_ids), replace = TRUE) 
  
  idx_list <- idx_by_play[as.character(sampled_plays)]
  bootstrap_number <- rep(seq_along(sampled_plays), lengths(idx_list))
  bootstrap_data <- pooled_base[unlist(idx_list, use.names = FALSE), ]
  # Give each draw a unique identifier so repeated draws of the same play yield distinct character records
  bootstrap_data$bootstrap_play <- bootstrap_number
  bootstrap_data$character_id <- paste0(bootstrap_number, "_", bootstrap_data$character_id)
  
  bootstrap_long <- expand_character_acts(bootstrap_data)
  
  bootstrap_curve <- tryCatch(
    suppressWarnings({
      bf <- fit_split(bootstrap_long, set)
      standardized_curve_split(bf$early, bf$late, bootstrap_data)
    }),
    error = function(e) NULL
  )
  if (is.null(bootstrap_curve)) return(NULL)
  ref <- bootstrap_curve[bootstrap_curve$social_status == "Commoner", ]
  bootstrap_curve$commoner_mortality <- ref$cumulative_mortality[match(bootstrap_curve$act_number, ref$act_number)]
  bootstrap_curve$risk_difference <- bootstrap_curve$cumulative_mortality - bootstrap_curve$commoner_mortality
  bootstrap_curve$iteration <- iteration
  bootstrap_curve
}
quantile_safe <- function(x, probability) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  stats::quantile(
    x,
    probs = probability,
    na.rm = TRUE,
    names = FALSE
  )
}

### Crude pooled logistic model for social status ---
fit_early <- fit_pooled(pooled_early, CRUDE)
fit_late  <- fit_pooled(pooled_late, CRUDE)

res_early <- tidy_cl(fit_early, pooled_early) %>% mutate(acts = "1-3")
res_late  <- tidy_cl(fit_late,  pooled_late) %>% mutate(acts = "4-5")

pooledlogit.crude.res <- bind_rows(res_early, res_late)
write.xlsx(pooledlogit.crude.res %>% as.data.frame() %>% mutate(p.value = round(p.value, 3)), file.path(models_dir, "models.xlsx"), sheetName = "Pooled_logistic_crude", append = T, row.names = F, showNA = F)

#### Standardised cumulative mortality curves ----
# Assign each social status level to every character in turn, retain the other observed covariates, and predict survival for each character
standardized_mortality <- function(model, character_data, acts, var = "social_status", levels_ = status_levels) {
  purrr::map_dfr(levels_, function(v) {
    nd <- character_data %>%
      dplyr::mutate(standardization_id = dplyr::row_number()) %>%
      tidyr::uncount(weights = length(acts), .remove = FALSE) %>%
      dplyr::group_by(standardization_id) %>%
      dplyr::mutate(act_number = acts) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        act_factor = factor(act_number, levels = acts),
        !!var := if (is.factor(character_data[[var]])) factor(v, levels = levels_) else v
      )
    nd$h <- predict(model, newdata = as.data.frame(nd), type = "response")
    nd %>%
      dplyr::arrange(standardization_id, act_number) %>%
      dplyr::group_by(standardization_id) %>%
      dplyr::mutate(surv = cumprod(1 - h)) %>%   # Multiply the act-specific survival probabilities for each character within this period
      dplyr::ungroup() %>%
      dplyr::select(standardization_id, act_number, surv) %>%
      dplyr::mutate(level = v)
  })
}

s_early <- standardized_mortality(fit_early, pooled_base, acts = 1:3)
s_late  <- standardized_mortality(fit_late,  pooled_base, acts = 4:5)

# Combine early and late survival for each character, then calculate cumulative mortality as one minus mean survival at each act
res <- dplyr::bind_rows(
  s_early,
  s_late %>% dplyr::left_join(
    s_early %>% dplyr::filter(act_number == 3) %>%
      dplyr::select(standardization_id, level, s3 = surv),
    by = c("standardization_id", "level")) %>%
    dplyr::mutate(surv = surv * s3) %>% dplyr::select(-s3)
) %>%
  dplyr::group_by(level, act_number) %>%
  dplyr::summarise(cum_mortality = 1 - mean(surv), .groups = "drop")


# Estimate cumulative mortality for each social status level and its risk difference from commoners at each act
fits <- fit_split(pooled_data, CRUDE)
standardized_curve <- standardized_curve_split(fits$early, fits$late, pooled_base) %>%
  dplyr::group_by(act_number) %>%
  dplyr::mutate(
    commoner_mortality = cumulative_mortality[social_status == "Commoner"][1],
    risk_difference    = cumulative_mortality - commoner_mortality
  ) %>%
  dplyr::ungroup()

# Resample whole plays with replacement and refit both period-specific models in each of 2,000 bootstrap replicates
set.seed(20260927)
n_bootstrap <- 2000
play_ids <- unique(pooled_base$play_title)

idx_by_play <- base::split(seq_len(nrow(pooled_base)), pooled_base$play_title)[as.character(play_ids)]
bootstrap_results <- purrr::map_dfr(seq_len(n_bootstrap), bootstrap_once, set = CRUDE, .progress = "b: ")

# Use the 2.5th and 97.5th bootstrap percentiles to obtain 95% confidence intervals for cumulative mortality and risk differences at each act
bootstrap_ci <- bootstrap_results %>%
  dplyr::group_by(social_status, act_number) %>%
  dplyr::summarise(
    mortality_lower =
      quantile_safe(cumulative_mortality, 0.025),
    mortality_upper =
      quantile_safe(cumulative_mortality, 0.975),
    difference_lower =
      quantile_safe(risk_difference, 0.025),
    
    difference_upper =
      quantile_safe(risk_difference, 0.975),
    .groups = "drop"
  )
absolute_risk_results <- standardized_curve %>%
  dplyr::left_join(
    bootstrap_ci,
    by = c("social_status", "act_number")
  )
# Report cumulative mortality (%) and risk differences (percentage points) after three and five acts of follow-up
supplementary_table_absolute_risk <- absolute_risk_results %>%
  dplyr::filter(act_number %in% c(3, 5)) %>%
  dplyr::mutate(
    `Cumulative mortality x100, % [95% CI]` = sprintf(
      "%.1f [%.1f, %.1f]",
      100 * cumulative_mortality,
      100 * mortality_lower,
      100 * mortality_upper
    ),
    `Absolute risk difference x100, percentage points [95% CI]` =
      dplyr::if_else(
        social_status == "Commoner",
        "Reference",
        sprintf(
          "%+.1f [%.1f, %.1f]",
          100 * risk_difference,
          100 * difference_lower,
          100 * difference_upper
        )
      )
  ) %>%
  dplyr::select(
    `Social status` = social_status,
    `Character-act` = act_number,
    `Cumulative mortality x100, % [95% CI]`,
    `Absolute risk difference x100, percentage points [95% CI]`
  ) %>%
  dplyr::arrange(`Character-act`, `Social status`)
supplementary_table_absolute_risk
# Export the absolute risk table to the model-specific worksheet in models.xlsx
xlsx::write.xlsx(
  as.data.frame(supplementary_table_absolute_risk), file = file.path( models_dir, "models.xlsx"),
  sheetName = "Absolute risk table_pl_crude", row.names = FALSE, append = TRUE, showNA = FALSE
)

### Entry-adjusted pooled logistic model ----
# Estimate cumulative mortality for each social status level and its risk difference from commoners at each act
fits <- fit_split(pooled_data, COV_ENTRY)
standardized_curve <- standardized_curve_split(fits$early, fits$late, pooled_base) %>%
  dplyr::group_by(act_number) %>%
  dplyr::mutate(
    commoner_mortality = cumulative_mortality[social_status == "Commoner"][1],
    risk_difference    = cumulative_mortality - commoner_mortality
  ) %>%
  dplyr::ungroup()

# Resample whole plays with replacement and refit both period-specific models in each of 2,000 bootstrap replicates
set.seed(20260927)
n_bootstrap <- 2000
play_ids <- unique(pooled_base$play_title)

idx_by_play <- base::split(seq_len(nrow(pooled_base)), pooled_base$play_title)[as.character(play_ids)]
bootstrap_results <- purrr::map_dfr(seq_len(n_bootstrap), bootstrap_once, set = COV_ENTRY, .progress = "b: ")

# Use the 2.5th and 97.5th bootstrap percentiles to obtain 95% confidence intervals for cumulative mortality and risk differences at each act
bootstrap_ci <- bootstrap_results %>%
  dplyr::group_by(social_status, act_number) %>%
  dplyr::summarise(
    mortality_lower =
      quantile_safe(cumulative_mortality, 0.025),
    mortality_upper =
      quantile_safe(cumulative_mortality, 0.975),
    difference_lower =
      quantile_safe(risk_difference, 0.025),
    
    difference_upper =
      quantile_safe(risk_difference, 0.975),
    .groups = "drop"
  )
absolute_risk_results <- standardized_curve %>%
  dplyr::left_join(
    bootstrap_ci,
    by = c("social_status", "act_number")
  )
# Report cumulative mortality (%) and risk differences (percentage points) after three and five acts of follow-up
supplementary_table_absolute_risk <- absolute_risk_results %>%
  dplyr::filter(act_number %in% c(3, 5)) %>%
  dplyr::mutate(
    `Cumulative mortality x100, % [95% CI]` = sprintf(
      "%.1f [%.1f, %.1f]",
      100 * cumulative_mortality,
      100 * mortality_lower,
      100 * mortality_upper
    ),
    `Absolute risk difference x100, percentage points [95% CI]` =
      dplyr::if_else(
        social_status == "Commoner",
        "Reference",
        sprintf(
          "%+.1f [%.1f, %.1f]",
          100 * risk_difference,
          100 * difference_lower,
          100 * difference_upper
        )
      )
  ) %>%
  dplyr::select(
    `Social status` = social_status,
    `Character-act` = act_number,
    `Cumulative mortality x100, % [95% CI]`,
    `Absolute risk difference x100, percentage points [95% CI]`
  ) %>%
  dplyr::arrange(`Character-act`, `Social status`)
supplementary_table_absolute_risk
# Export the absolute risk table to the model-specific worksheet in models.xlsx
xlsx::write.xlsx(
  as.data.frame(supplementary_table_absolute_risk), file = file.path( models_dir, "models.xlsx"),
  sheetName = "Absolute risk table_pl_entry", row.names = FALSE, append = TRUE, showNA = FALSE
)

### Extended descriptive pooled logistic model ----
fit_early <- fit_pooled(pooled_early, COV_EXTENDED)
fit_late  <- fit_pooled(pooled_late, COV_EXTENDED)

res_early <- tidy_cl(fit_early, pooled_early) %>% mutate(acts = "1-3")
res_late  <- tidy_cl(fit_late,  pooled_late) %>% mutate(acts = "4-5")

pooledlogit.ext.res <- bind_rows(res_early, res_late)
write.xlsx(pooledlogit.ext.res %>% as.data.frame() %>% mutate(p.value = round(p.value, 3)), file.path(models_dir, "models.xlsx"), sheetName = "Pooled_logistic_ext_adj", append = T, row.names = F, showNA = F)

# Estimate cumulative mortality for each social status level and its risk difference from commoners at each act
fits <- fit_split(pooled_data, COV_EXTENDED)
standardized_curve <- standardized_curve_split(fits$early, fits$late, pooled_base) %>%
  dplyr::group_by(act_number) %>%
  dplyr::mutate(
    commoner_mortality = cumulative_mortality[social_status == "Commoner"][1],
    risk_difference    = cumulative_mortality - commoner_mortality
  ) %>%
  dplyr::ungroup()

# Resample whole plays with replacement and refit both period-specific models in each of 2,000 bootstrap replicates
set.seed(20260927)
n_bootstrap <- 2000
play_ids <- unique(pooled_base$play_title)

bootstrap_results <- purrr::map_dfr(seq_len(n_bootstrap), bootstrap_once, set = COV_EXTENDED, .progress = "b: ")

# Use the 2.5th and 97.5th bootstrap percentiles to obtain 95% confidence intervals for cumulative mortality and risk differences at each act
bootstrap_ci <- bootstrap_results %>%
  dplyr::group_by(social_status, act_number) %>%
  dplyr::summarise(
    mortality_lower =
      quantile_safe(cumulative_mortality, 0.025),
    mortality_upper =
      quantile_safe(cumulative_mortality, 0.975),
    difference_lower =
      quantile_safe(risk_difference, 0.025),
    
    difference_upper =
      quantile_safe(risk_difference, 0.975),
    .groups = "drop"
  )
absolute_risk_results <- standardized_curve %>%
  dplyr::left_join(
    bootstrap_ci,
    by = c("social_status", "act_number")
  )
# Report cumulative mortality (%) and risk differences (percentage points) after three and five acts of follow-up
supplementary_table_absolute_risk <- absolute_risk_results %>%
  dplyr::filter(act_number %in% c(3, 5)) %>%
  dplyr::mutate(
    `Cumulative mortality x100, % [95% CI]` = sprintf(
      "%.1f [%.1f, %.1f]",
      100 * cumulative_mortality,
      100 * mortality_lower,
      100 * mortality_upper
    ),
    `Absolute risk difference x100, percentage points [95% CI]` =
      dplyr::if_else(
        social_status == "Commoner",
        "Reference",
        sprintf(
          "%+.1f [%.1f, %.1f]",
          100 * risk_difference,
          100 * difference_lower,
          100 * difference_upper
        )
      )
  ) %>%
  dplyr::select(
    `Social status` = social_status,
    `Character-act` = act_number,
    `Cumulative mortality x100, % [95% CI]`,
    `Absolute risk difference x100, percentage points [95% CI]`
  ) %>%
  dplyr::arrange(`Character-act`, `Social status`)
supplementary_table_absolute_risk
# Export the absolute risk table to the model-specific worksheet in models.xlsx
xlsx::write.xlsx(
  as.data.frame(supplementary_table_absolute_risk), file = file.path( models_dir, "models.xlsx"),
  sheetName = "Absolute risk table_pl_ext", row.names = FALSE, append = TRUE, showNA = FALSE
)

# Figure - Standardised cumulative mortality by social status ----
plot_data <- absolute_risk_results %>% # Use the estimates from the extended descriptive pooled logistic model
  dplyr::select(
    social_status, act_number,
    cumulative_mortality,
    mortality_lower, mortality_upper
  )
# Start each social status curve at zero cumulative mortality before the first act of follow-up
plot_data <- dplyr::bind_rows(
  tibble::tibble(
    social_status = status_levels,
    act_number = 0L,
    cumulative_mortality = 0,
    mortality_lower = 0,
    mortality_upper = 0
  ),
  plot_data
) %>%
  dplyr::mutate(
    social_status = factor(
      social_status,
      levels = status_levels
    )
  )
# Show cumulative mortality as a step curve for each social status group, with shading for the pointwise 95% bootstrap confidence intervals
supplementary_figure_absolute_risk <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(
    x = act_number,
    y = cumulative_mortality,
    colour = social_status,
    group = social_status
  )
) +
  ggplot2::geom_ribbon(
    ggplot2::aes(
      ymin = mortality_lower,
      ymax = mortality_upper,
      fill = social_status
    ),
    alpha = 0.15,
    colour = NA
  ) +
  ggplot2::geom_step(
    linewidth = 1
  ) +
  ggplot2::scale_x_continuous(
    breaks = 0:5,
    limits = c(0, 5)
  ) +
  ggplot2::scale_y_continuous(
    breaks = seq(0, .5, by = 0.1),
    limits = c(0, 1)
  ) +
  ggplot2::labs(
    x = "Character-act",
    y = "Standardized cumulative mortality",
    colour = "Social status",
    fill = "Social status"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    legend.position = "bottom",
    panel.grid.minor = ggplot2::element_blank()
  ) + facet_wrap(~ social_status)
supplementary_figure_absolute_risk
ggplot2::ggsave(
  filename = file.path(
    figures_dir,
    "Supplementary_standardized_cumulative_mortality.png"
  ),
  plot = supplementary_figure_absolute_risk,
  width = 8,
  height = 6,
  dpi = 300
)

# Figure - Mortality rates by play, profession group, and genre ----
## Mortality rates by play, with bars coloured by genre ----
fig_play_rates <- by_play %>%
  mutate(play_title = forcats::fct_reorder(play_title, incidence_rate_per_100_character_acts)) %>%
  ggplot(aes(x = play_title, y = incidence_rate_per_100_character_acts, fill = genre)) +
  geom_col() +
  scale_fill_manual(values = col_genre, name = "Genre")+
  coord_flip() +
  labs(
    title = "Mortality rate by play",
    x = NULL,
    y = "Deaths per 100 character-acts"
  ) + geom_errorbar(
    aes(ymin = incidence_rate_lower_95, ymax = incidence_rate_upper_95),
    width = 0.2
  ) +
  theme_minimal(base_size = 12) + 
  theme(plot.title = element_text(family = font2, size = 36, hjust = .5), 
        axis.text.y = element_text(family = font2, size = 30, face = "plain"),
        axis.title.x = element_text(family = font2, size = 24),
        axis.text.x = element_text(family = font2, size = 24, face = "plain"),
        legend.title    = element_text(family = font2, size = 24),
        legend.text     = element_text(family = font2, size = 20), legend.position = "none")
fig_play_rates

## Mortality rates by profession group ----
fig_profession_rates <- by_profession_group %>% filter(profession_group != "Other or unclassified") %>%
  mutate(profession_group = forcats::fct_reorder(profession_group, incidence_rate_per_100_character_acts)) %>%
  ggplot(aes(x = profession_group, y = incidence_rate_per_100_character_acts, fill = profession_group)) +
  geom_col() +
  scale_fill_manual(values = paste0("grey", rev(seq(10, 90, by = 10))), name = "Profession")+
  geom_errorbar(
    aes(ymin = incidence_rate_lower_95, ymax = incidence_rate_upper_95),
    width = 0.2
  ) +
  coord_flip() +
  labs(
    title = "Mortality rate by profession group",
    x = NULL,
    y = "Deaths per 100 character-acts"
  ) +
  theme_minimal(base_size = 12)+
  theme(plot.title = element_text(family = font2, size = 36, hjust = .5), 
        axis.text.y = element_text(family = font2, size = 30, face = "plain"),
        axis.title.x = element_text(family = font2, size = 24),
        axis.text.x = element_text(family = font2, size = 24, face = "plain"),
        legend.title    = element_text(family = font2, size = 24),
        legend.text     = element_text(family = font2, size = 20), legend.position = "none")
fig_profession_rates

## Mortality rates by genre ----
fig_genre_rates <- by_genre %>% 
  mutate(genre = forcats::fct_reorder(genre, incidence_rate_per_100_character_acts)) %>%
  ggplot(aes(x = genre, y = incidence_rate_per_100_character_acts, fill = genre)) +
  geom_col() +
  scale_fill_manual(values = col_genre, name = "Genre")+
  geom_errorbar(
    aes(ymin = incidence_rate_lower_95, ymax = incidence_rate_upper_95),
    width = 0.2
  ) +
  coord_flip() +
  labs(
    title = "Mortality rate by genre",
    x = NULL,
    y = "Deaths per 100 character-acts"
  ) +
  theme_minimal(base_size = 12)+
  theme(plot.title = element_text(family = font2, size = 36, hjust = .5), 
        axis.text.y = element_text(family = font2, size = 30, face = "plain"),
        axis.title.x = element_text(family = font2, size = 24),
        axis.text.x = element_text(family = font2, size = 24, face = "plain"),
        legend.title    = element_text(family = font2, size = 24),
        legend.text     = element_text(family = font2, size = 20), legend.position = "none")
fig_genre_rates

# Use the same colour for each genre in the play and genre panels
col_genre_rates <- c(
  "History" = "#CCFBFE",
  "Romance" = "#363636",
  "Tragedy" = "#247BA0"
)

fig_play_rates <- fig_play_rates +
  scale_fill_manual(values = col_genre_rates)

fig_genre_rates <- fig_genre_rates +
  scale_fill_manual(values = col_genre_rates)

# Define a common theme for the three mortality rate panels
rates_theme <- theme(
  plot.background = element_rect(fill = "white", colour = NA),
  panel.background = element_rect(fill = "white", colour = NA),
  legend.background = element_rect(fill = "white", colour = NA),
  legend.box.background = element_rect(fill = "white", colour = NA),
  
  plot.title = element_text(
    family = "sans", size = 11, hjust = 0.5
  ),
  axis.text.y = element_text(
    family = "sans", size = 8, face = "plain"
  ),
  axis.text.x = element_text(
    family = "sans", size = 7, face = "plain"
  ),
  axis.title.x = element_text(
    family = "sans", size = 8
  ),
  legend.position = "none",
  plot.margin = margin(6, 8, 6, 6)
)

# All three panels show deaths per 100 character-acts, with error bars for exact Poisson 95% confidence intervals
FIG1.rates <- (
  fig_play_rates /
    (fig_profession_rates + fig_genre_rates) +
    plot_layout(heights = c(2, 1)) +
    plot_annotation(
      theme = theme(
        plot.background = element_rect(
          fill = "white", colour = NA
        )
      )
    )
) & rates_theme

jpeg(
  filename = file.path(figures_dir, "Mortality_rates.jpg"),
  width = 10,
  height = 7,
  units = "in",
  res = 300,
  quality = 100,
  bg = "white"
)

print(FIG1.rates)
dev.off()

## Tables ----
# Table - Cohort characteristics and mortality overall and by subgroup ----
table_1 <- analysis_data %>% summarise(
  n_characters = n(),
  n_plays = n_distinct(play_title),
  character_acts_total = sum(character_acts, na.rm = TRUE),
  deaths = sum(death_event, na.rm = TRUE),
  .groups = "drop"
) %>% add_rate_columns() %>%
  arrange(desc(deaths), desc(incidence_rate_per_100_character_acts))
table_1 <- data.frame(group_var = "overall", group_value = "overall", table_1)
group_vars <- c("genre", "social_status", "gender", "profession_group", "year_cut",
                "betrayal_exposure_cat", "supernatural_exposure",
                "character_status", "battle_related", "play_title")

summarise_by_var <- function(var, data) {
  data %>%
    group_by(group_value = .data[[var]]) %>%
    summarise(
      n_characters          = n(),
      n_plays               = n_distinct(play_title),
      character_acts_total  = sum(character_acts, na.rm = TRUE),
      deaths                = sum(death_event, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    add_rate_columns() %>%
    mutate(group_var = var, .before = group_value) %>%
    arrange(desc(incidence_rate_per_100_character_acts))
}

by_all_groups <- map_dfr(group_vars, summarise_by_var, data = analysis_data)

# Report deaths as a count and percentage of characters in each row, and mortality rates per 100 character-acts with 95% confidence intervals
TABLE_1 <- bind_rows(table_1, by_all_groups) %>% mutate(
  MR = sprintf("%.2f [%.2f–%.2f]", incidence_rate_per_100_character_acts, incidence_rate_lower_95, incidence_rate_upper_95),
  deaths = sprintf("%.0f (%.1f%%)", deaths, cfr_percent)) %>%
  dplyr::select(-incidence_rate_per_100_character_acts, -incidence_rate_lower_95, -incidence_rate_upper_95, -cfr_percent)

write.xlsx(TABLE_1, file = paste0(tables_dir, "/TABLE_1.xlsx"), row.names = F, showNA = F)
