## CRC SCREENING PROJECTION
## BAYESIAN LOGIT-LINEAR, 47 PREFECTURES, 2013-2022

library(tidyverse)
library(janitor)
library(rjags)
library(coda)

data <- read.csv("data/data.csv") %>%
  clean_names() %>%
  mutate(percent = as.numeric(percent)) %>%
  filter(year >= 2013)

jcode_map <- c(
  "nationwide" = "0",   "Hokkaido" = "01",  "Aomori" = "02",     "Iwate" = "03",
  "Miyagi" = "04",      "Akita" = "05",     "Yamagata" = "06",   "Fukushima" = "07",
  "Ibaraki" = "08",     "Tochigi" = "09",   "Gunma" = "10",      "Saitama" = "11",
  "Chiba" = "12",       "Tokyo" = "13",     "Kanagawa" = "14",   "Niigata" = "15",
  "Toyama" = "16",      "Ishikawa" = "17",  "Fukui" = "18",      "Yamanashi" = "19",
  "Nagano" = "20",      "Gifu" = "21",      "Shizuoka" = "22",   "Aichi" = "23",
  "Mie" = "24",         "Shiga" = "25",     "Kyoto" = "26",      "Osaka" = "27",
  "Hyogo" = "28",       "Nara" = "29",      "Wakayama" = "30",   "Tottori" = "31",
  "Shimane" = "32",     "Okayama" = "33",   "Hiroshima" = "34",  "Yamaguchi" = "35",
  "Tokushima" = "36",   "Kagawa" = "37",    "Ehime" = "38",      "Kochi" = "39",
  "Fukuoka" = "40",     "Saga" = "41",      "Nagasaki" = "42",   "Kumamoto" = "43",
  "Oita" = "44",        "Miyazaki" = "45",  "Kagoshima" = "46",  "Okinawa" = "47"
)

data$jcode <- jcode_map[data$prefecture]
data$area_code <- as.numeric(data$jcode)

region_mapping <- list(
  "Hokkaido" = "Hokkaido",
  "Tohoku"   = c("Aomori", "Iwate", "Miyagi", "Akita", "Yamagata", "Fukushima"),
  "Kanto"    = c("Ibaraki", "Tochigi", "Gunma", "Saitama", "Chiba", "Tokyo", "Kanagawa"),
  "Chubu"    = c("Niigata", "Toyama", "Ishikawa", "Fukui", "Yamanashi", "Nagano", "Gifu", "Shizuoka", "Aichi"),
  "Kinki"    = c("Mie", "Shiga", "Kyoto", "Osaka", "Hyogo", "Nara", "Wakayama"),
  "Chugoku"  = c("Tottori", "Shimane", "Okayama", "Hiroshima", "Yamaguchi"),
  "Shikoku"  = c("Tokushima", "Kagawa", "Ehime", "Kochi"),
  "Kyushu"   = c("Fukuoka", "Saga", "Nagasaki", "Kumamoto", "Oita", "Miyazaki", "Kagoshima", "Okinawa")
)
prefecture_region_map <- stack(region_mapping) %>%
  setNames(c("Prefecture", "Region")) %>%
  mutate(Prefecture = as.character(Prefecture), Region = as.character(Region))

## JAGS MODEL SPEC
model_string <- "
model {
  for(i in 1:N){
    y[i] ~ dnorm(mu[i], tau)
    mu[i] <- alpha + beta * (x[i] - x_base)
  }
  for(j in 1:N_proj){
    mu_proj[j] <- alpha + beta * (x_proj[j] - x_base)
    y_proj[j] <- mu_proj[j]
  }
  alpha ~ dnorm(0, 0.001)
  beta ~ dnorm(0, 0.001)
  tau ~ dgamma(0.001, 0.001)
  sigma <- 1 / sqrt(tau)
}
"

target_coverage <- 60
max_projection_year <- 2100

safe_logit <- function(p) {
  p_prop <- pmax(pmin(p / 100, 0.999), 0.001)
  log(p_prop / (1 - p_prop))
}

inverse_logit <- function(x) {
  100 * exp(x) / (1 + exp(x))
}

## FIT MODELS
analysis_data <- data %>%
  mutate(is_nationwide = (prefecture == "nationwide"),
         area_code = ifelse(is_nationwide, 0, as.numeric(jcode)))

locations <- unique(analysis_data$prefecture)
genders   <- unique(analysis_data$gender)

results_all        <- list()
first_year_target  <- list()
results_apc        <- list()
posterior_storage   <- list()

for (loc in locations) {
  for (g in genders) {
    cat("  ", loc, "-", g, "\n")
    loc_data <- analysis_data %>% filter(prefecture == loc, gender == g) %>% arrange(year)
    if (nrow(loc_data) < 3) next

    years    <- loc_data$year
    min_year <- min(years)
    x_data   <- years - min_year
    y_data   <- safe_logit(loc_data$percent)
    future_years <- seq(min_year, max_projection_year)
    x_proj       <- future_years - min_year

    jags_data <- list(y = y_data, x = x_data, x_base = 0,
                      x_proj = x_proj, N = length(y_data), N_proj = length(x_proj))

    jags_model <- jags.model(textConnection(model_string), data = jags_data,
                             inits = list(alpha = mean(y_data), beta = 0, tau = 1),
                             n.chains = 3, quiet = TRUE)
    update(jags_model, 2000, progress.bar = "none")

    samples     <- coda.samples(jags_model,
                                variable.names = c("mu_proj", "beta", "alpha", "sigma"),
                                n.iter = 10000, progress.bar = "none")
    samples_mat <- as.matrix(samples)
    mu_cols     <- grep("^mu_proj", colnames(samples_mat))
    proj_pct    <- apply(samples_mat[, mu_cols, drop = FALSE], c(1, 2), inverse_logit)

    loc_jcode     <- ifelse(loc == "nationwide", "0", jcode_map[loc])
    loc_area_code <- as.numeric(loc_jcode)
    key           <- paste(loc, g, sep = "_")

    posterior_storage[[key]] <- list(
      location = loc, gender = g, jcode = loc_jcode, area_code = loc_area_code,
      future_years = future_years, samples_pct = proj_pct,
      beta_samples = samples_mat[, "beta"], alpha_samples = samples_mat[, "alpha"]
    )

    prob_above <- apply(proj_pct >= target_coverage, 2, mean)
    fy_idx     <- which(prob_above >= 0.8)[1]
    first_year_target[[key]] <- if (!is.na(fy_idx)) future_years[fy_idx] else NA

    results_all[[key]] <- data.frame(
      Location = loc, Gender = g, Year = future_years,
      ProbAboveTarget = round(prob_above, 4),
      jcode = loc_jcode, area_code = loc_area_code
    )

    beta_s  <- samples_mat[, "beta"]
    alpha_s <- samples_mat[, "alpha"]
    appc_s  <- sapply(alpha_s + beta_s, inverse_logit) - sapply(alpha_s, inverse_logit)

    results_apc[[key]] <- data.frame(
      Location = loc, Gender = g,
      APPC  = round(mean(appc_s), 2),
      Lower = round(quantile(appc_s, 0.025), 2),
      Upper = round(quantile(appc_s, 0.975), 2),
      jcode = loc_jcode, area_code = loc_area_code
    )
  }
}

results_df     <- bind_rows(results_all)
results_apc_df <- bind_rows(results_apc)

## EXTRACT 2028 PROJECTIONS
proj_2028_list <- list()
for (key in names(posterior_storage)) {
  ps <- posterior_storage[[key]]
  idx_2028 <- which(ps$future_years == 2028)
  if (length(idx_2028) == 0) next
  samps <- ps$samples_pct[, idx_2028]
  proj_2028_list[[key]] <- data.frame(
    Location = ps$location, Gender = ps$gender,
    Projected2028_Mean  = mean(samps),
    Projected2028_Lower = quantile(samps, 0.025),
    Projected2028_Upper = quantile(samps, 0.975),
    jcode = ps$jcode, area_code = ps$area_code
  )
}
projections_2028 <- bind_rows(proj_2028_list)

## BUILD TABLE 1
prefecture_data <- analysis_data %>% filter(prefecture != "nationwide")
first_year <- min(prefecture_data$year)
last_year  <- max(prefecture_data$year)

baseline_wide <- data %>%
  filter(year == first_year) %>%
  select(prefecture, gender, percent, jcode, area_code) %>%
  pivot_wider(names_from = gender, values_from = percent, names_prefix = "Baseline_") %>%
  rename(Prefecture = prefecture)

current_wide <- data %>%
  filter(year == last_year) %>%
  select(prefecture, gender, percent, jcode, area_code) %>%
  pivot_wider(names_from = gender, values_from = percent, names_prefix = "Current_") %>%
  rename(Prefecture = prefecture)

proj_wide <- projections_2028 %>%
  rename(Prefecture = Location) %>%
  select(Prefecture, Gender, Projected2028_Mean, Projected2028_Lower, Projected2028_Upper) %>%
  pivot_wider(names_from = Gender,
              values_from = c(Projected2028_Mean, Projected2028_Lower, Projected2028_Upper),
              names_sep = "_")

table1_data <- baseline_wide %>%
  left_join(current_wide, by = c("Prefecture", "jcode", "area_code")) %>%
  left_join(proj_wide, by = "Prefecture") %>%
  left_join(prefecture_region_map, by = "Prefecture") %>%
  mutate(Region = ifelse(Prefecture == "nationwide", "Nationwide", Region)) %>%
  arrange(area_code)

## BUILD TABLE 2
apc_wide <- results_apc_df %>%
  rename(Prefecture = Location) %>%
  mutate(APC_CI = paste0(sprintf("%.2f", APPC), " (", sprintf("%.2f", Lower),
                         "-", sprintf("%.2f", Upper), ")")) %>%
  select(Prefecture, Gender, APC_CI, jcode, area_code) %>%
  pivot_wider(names_from = Gender, values_from = APC_CI, names_prefix = "APC_")

prob_wide <- results_df %>%
  filter(Year == 2028) %>%
  rename(Prefecture = Location) %>%
  select(Prefecture, Gender, ProbAboveTarget, jcode, area_code) %>%
  pivot_wider(names_from = Gender, values_from = ProbAboveTarget, names_prefix = "Prob2028_")

achieve_wide <- data.frame(
  Prefecture = sapply(strsplit(names(first_year_target), "_"), `[`, 1),
  Gender     = sapply(strsplit(names(first_year_target), "_"), `[`, 2),
  Achievement_Year = unlist(first_year_target), stringsAsFactors = FALSE
) %>%
  filter(!is.na(Prefecture), !is.na(Gender)) %>%
  mutate(
    jcode = ifelse(Prefecture == "nationwide", "0", jcode_map[Prefecture]),
    area_code = as.numeric(jcode),
    Achieve = case_when(
      is.na(Achievement_Year) | Achievement_Year > 2100 ~ "--",
      Achievement_Year <= 2030 ~ paste0(Achievement_Year, "dag"),
      TRUE ~ as.character(Achievement_Year)
    )
  ) %>%
  select(Prefecture, Gender, Achieve, jcode, area_code) %>%
  pivot_wider(names_from = Gender, values_from = Achieve, names_prefix = "Achieve_")

table2_data <- apc_wide %>%
  left_join(prob_wide, by = c("Prefecture", "jcode", "area_code")) %>%
  left_join(achieve_wide, by = c("Prefecture", "jcode", "area_code")) %>%
  left_join(prefecture_region_map, by = "Prefecture") %>%
  mutate(Region = ifelse(Prefecture == "nationwide", "Nationwide", Region)) %>%
  arrange(area_code)

## MAP + DISPARITY DATA
map_data <- results_df %>%
  filter(Location != "nationwide", Year == 2028) %>%
  rename(Prefecture = Location) %>%
  select(Prefecture, Gender, ProbAboveTarget, jcode) %>%
  left_join(
    results_apc_df %>% filter(Location != "nationwide") %>%
      rename(Prefecture = Location) %>% select(Prefecture, Gender, APPC),
    by = c("Prefecture", "Gender")
  )

disparity_data <- results_df %>%
  filter(Location != "nationwide", Year == 2028) %>%
  rename(Prefecture = Location) %>%
  select(Prefecture, jcode, Gender, ProbAboveTarget) %>%
  pivot_wider(names_from = Gender, values_from = ProbAboveTarget, names_prefix = "Prob_") %>%
  mutate(Disparity_pp = (Prob_man - Prob_woman) * 100)

## VALIDATION (TRAIN 2013-2019, PREDICT 2022)
training_years   <- sort(unique(data$year))
training_years   <- training_years[training_years < max(training_years)]
validation_year  <- max(unique(data$year))

training_data   <- prefecture_data %>% filter(year %in% training_years)
validation_data <- prefecture_data %>% filter(year == validation_year)

validation_results <- list()
for (pref in unique(training_data$prefecture)) {
  for (g in unique(training_data$gender)) {
    train_sub <- training_data %>% filter(prefecture == pref, gender == g) %>% arrange(year)
    val_sub   <- validation_data %>% filter(prefecture == pref, gender == g)
    if (nrow(train_sub) < 3 || nrow(val_sub) == 0) next

    years_t  <- train_sub$year
    min_yr   <- min(years_t)
    x_t      <- years_t - min_yr
    y_t      <- safe_logit(train_sub$percent)
    x_val    <- validation_year - min_yr

    jags_data_v <- list(y = y_t, x = x_t, x_base = 0,
                        x_proj = c(x_t, x_val), N = length(y_t),
                        N_proj = length(x_t) + length(x_val))
    tryCatch({
      jm <- jags.model(textConnection(model_string), data = jags_data_v,
                        inits = list(alpha = mean(y_t), beta = 0, tau = 1),
                        n.chains = 3, quiet = TRUE)
      update(jm, 2000, progress.bar = "none")
      samp <- coda.samples(jm, variable.names = c("mu_proj"), n.iter = 10000, progress.bar = "none")
      samp_mat <- as.matrix(samp)

      pred_pct   <- inverse_logit(samp_mat[, ncol(samp_mat)])
      pred_mean  <- mean(pred_pct)
      pred_lower <- quantile(pred_pct, 0.025)
      pred_upper <- quantile(pred_pct, 0.975)
      obs_val    <- val_sub$percent[1]

      validation_results[[paste(pref, g, sep = "_")]] <- data.frame(
        Prefecture = pref, Gender = g,
        Observed = obs_val, Predicted = pred_mean,
        Lower = pred_lower, Upper = pred_upper,
        Error = pred_mean - obs_val,
        AbsError = abs(pred_mean - obs_val),
        PctError = abs(pred_mean - obs_val) / obs_val * 100,
        Within_CrI = obs_val >= pred_lower & obs_val <= pred_upper
      )
    }, error = function(e) cat("  ERROR:", pref, g, "\n"))
  }
}

validation_detailed <- bind_rows(validation_results)
validation_summary  <- validation_detailed %>%
  group_by(Prefecture, Gender) %>%
  summarise(Mean_MAE = mean(AbsError), Mean_ME = mean(Error),
            Mean_RMSE = sqrt(mean(Error^2)), Mean_MAPE = mean(PctError),
            Mean_Coverage = mean(Within_CrI), .groups = "drop")

## SAVE
out <- "output"
if (!dir.exists(out)) dir.create(out)

write.csv(table1_data, file.path(out, "Table_1_data.csv"), row.names = FALSE)
write.csv(table2_data, file.path(out, "Table_2_data.csv"), row.names = FALSE)
write.csv(projections_2028, file.path(out, "Projections_2028.csv"), row.names = FALSE)
write.csv(map_data, file.path(out, "Figure_1_map_data.csv"), row.names = FALSE)
write.csv(disparity_data, file.path(out, "Figure_2_disparity_data.csv"), row.names = FALSE)
write.csv(validation_summary, file.path(out, "eTable_1_validation_summary.csv"), row.names = FALSE)
write.csv(validation_detailed, file.path(out, "eTable_1_validation_detailed.csv"), row.names = FALSE)

cat("DONE\n")
