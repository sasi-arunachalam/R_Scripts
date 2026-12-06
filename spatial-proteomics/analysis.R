# Spatial proteomics analysis using synthetic patient data
# Run from the spatial-proteomics-r folder.

# 1. Read and check the data
# The clinical table has one row per fictional patient. The abundance table
# has one row per patient and phenotype. Join them by patient ID and divide
# each phenotype count by the total scored cells.
library(tidyverse)
library(glmmTMB)
library(survival)

dir.create("results", showWarnings = FALSE)

clinical <- read_csv("data/mock_clinical_master.csv", show_col_types = FALSE)
abundance <- read_csv("data/mock_immune_abundance.csv", show_col_types = FALSE)

# 2. Check that the tables can be joined safely
# Clinical data have one row per patient. Abundance data have one row
# per patient and phenotype. Repeated patients are expected there.
patient_phenotypes <- select(abundance, patient_id, phenotype)
phenotypes_per_patient <- count(abundance, patient_id)

stopifnot(
  "Clinical IDs must be unique" = anyDuplicated(clinical$patient_id) == 0,
  "Each patient-phenotype pair must be unique" = anyDuplicated(patient_phenotypes) == 0,
  "Both tables must contain the same patient IDs" =
    setequal(clinical$patient_id, abundance$patient_id),
  "Each patient must have all 12 phenotypes" =
    n_distinct(abundance$phenotype) == 12 && all(phenotypes_per_patient$n == 12),
  "Total cell counts must be positive" = all(abundance$total_cells > 0),
  "Phenotype counts must be between zero and the total" =
    all(between(abundance$cell_count, 0, abundance$total_cells))
)


clinical <- clinical |>
  mutate(
    presentation = factor(presentation, levels = c("Metastatic", "Localized")),
    sex = factor(sex, levels = c("Female", "Male"))
  )

patients <- inner_join(abundance, clinical, by = "patient_id")
patients <- patients |>
  mutate(
    other_cells = total_cells - cell_count,
    fraction = cell_count / total_cells
  )


patients <- patients |>
  mutate(label = str_remove(phenotype, " \\(.*"),
         percent = 100 * fraction,
         disease = recode(as.character(presentation), Localized = "Primary"))

# 2. Observed immune abundance
# Boxplots show the observed percentages overall and by presentation and
# sex. Each dot in the group comparisons represents a fictional patient.
# Primary is the display label for localized presentation at diagnosis in
# this dataset.
landscape <- ggplot(patients, aes(percent, reorder(label, percent))) +
  geom_boxplot(fill = "#D6EAF8") +
  labs(x = "% of scored cells", y = NULL, title = "Immune abundance across patients") +
  theme_minimal()
ggsave("results/immune_landscape.png", landscape, width = 9, height = 6)

# Put the two grouping variables into one column for the plotting loop.
plot_data <- patients |>
  select(patient_id, label, percent, disease, sex) |>
  mutate(sex = as.character(sex)) |>
  pivot_longer(c(disease, sex), names_to = "comparison", values_to = "group")

for (variable in c("disease", "sex")) {
  box <- plot_data |>
    filter(comparison == variable) |>
    ggplot(aes(group, percent, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6) +
    geom_jitter(width = 0.14, size = 0.7, alpha = 0.4) +
    facet_wrap(~ label, scales = "free_y", ncol = 4) +
    labs(x = NULL, y = "% of scored cells") +
    theme_minimal() + theme(legend.position = "none")
  ggsave(file.path("results", paste0(variable, "_abundance.png")), box,
         width = 11, height = 8)
}

mmdsc <- patients |>
  filter(label == "M-MDSC") |>
  ggplot(aes(disease, percent, fill = disease)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.14, alpha = 0.45) +
  labs(title = "Observed M-MDSC abundance", x = NULL, y = "% of scored cells") +
  theme_minimal() + theme(legend.position = "none")
ggsave("results/mmdsc_primary_metastatic.png", mmdsc, width = 6, height = 4)

# 3. Clustered abundance heatmap
# Each row is a phenotype and each column is a patient. The colors show the
# observed percentage of scored cells. The annotation strip shows
# presentation and sex.
wide <- patients |>
  select(patient_id, label, percent) |>
  pivot_wider(names_from = label, values_from = percent)
abundance_matrix <- as.matrix(select(wide, -patient_id))
rownames(abundance_matrix) <- wide$patient_id

# Put clinical annotations in the same order as the matrix rows.
patient_order <- match(wide$patient_id, clinical$patient_id)
annotation <- clinical[patient_order, ]
annotation_key <- c("Localized Female" = "#21618C", "Localized Male" = "#3B8F78",
                    "Metastatic Female" = "#B03A2E", "Metastatic Male" = "#8064A2")

annotation_group <- paste(annotation$presentation, annotation$sex)
annotation_colors <- unname(annotation_key[annotation_group])

# 8. Plot clustered abundances and Spearman correlations
# t() transposes the matrix so patients are columns and phenotypes are rows.
png("results/abundance_heatmap.png", width = 1600, height = 950, res = 130)
heatmap(t(abundance_matrix), scale = "none", labCol = NA, margins = c(3, 13),
        ColSideColors = annotation_colors,
        col = hcl.colors(80, "YlOrRd", rev = TRUE),
        main = "Clustered immune abundance (% of scored cells)",
        add.expr = legend("bottomleft", names(annotation_key), fill = annotation_key,
                          bty = "n", cex = 0.65))
dev.off()

# 4. Spearman correlation
# Spearman correlation compares how patients rank across two phenotypes.
# Broad gates can overlap their subtypes, which can contribute to
# correlation.
# cor() compares the phenotype columns across patients using ranks.
correlations <- cor(abundance_matrix, method = "spearman")
correlation_table <- as.data.frame(as.table(correlations))
names(correlation_table) <- c("phenotype_x", "phenotype_y", "rho")

cor_plot <- ggplot(correlation_table, aes(phenotype_x, phenotype_y, fill = rho)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", rho), color = abs(rho) > 0.6), size = 3) +
  scale_color_manual(values = c("black", "white"), guide = "none") +
  scale_fill_gradient2(low = "#21618C", high = "#B03A2E", limits = c(-1, 1),
                       name = "Spearman rho") +
  coord_equal() + labs(x = NULL, y = NULL, title = "Immune phenotype correlations") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("results/spearman_correlation.png", cor_plot, width = 10, height = 8)

# 5. Beta-binomial regression
# Each model compares the count for one phenotype with the count of all
# other scored cells. The model includes presentation, age, and sex. Odds
# ratios are for primary versus metastatic and male versus female, with
# Benjamini–Hochberg adjustment across the 12 phenotypes for each contrast.
phenotype_names <- unique(patients$phenotype)
abundance_results <- tibble()

for (phenotype_name in phenotype_names) {
  one_phenotype <- patients |> filter(phenotype == phenotype_name)

  # Model the number of phenotype-positive cells out of all scored cells.
  # The beta-binomial allows extra variation in abundance between patients.
  abundance_fit <- glmmTMB(
    cbind(cell_count, other_cells) ~ presentation + age_years + sex,
    family = betabinomial(link = "logit"),
    data = one_phenotype
  )
  # Extract the two comparisons. Age stays in the model as a covariate.
  model_coefficients <- summary(abundance_fit)$coefficients$cond
  presentation_effect <- model_coefficients["presentationLocalized", ]
  sex_effect <- model_coefficients["sexMale", ]

  # The model reports log odds. exp() converts them to odds ratios.
  # The Wald 95% interval is the estimate plus/minus 1.96 standard errors.
  presentation_estimate <- presentation_effect[["Estimate"]]
  presentation_se <- presentation_effect[["Std. Error"]]
  sex_estimate <- sex_effect[["Estimate"]]
  sex_se <- sex_effect[["Std. Error"]]

  # Store one row of results for this phenotype.
  phenotype_result <- tibble(
    phenotype = phenotype_name,
    odds_ratio = exp(presentation_estimate),
    lower_95 = exp(presentation_estimate - 1.96 * presentation_se),
    upper_95 = exp(presentation_estimate + 1.96 * presentation_se),
    abundance_p = presentation_effect[["Pr(>|z|)"]],
    sex_odds_ratio = exp(sex_estimate),
    sex_lower_95 = exp(sex_estimate - 1.96 * sex_se),
    sex_upper_95 = exp(sex_estimate + 1.96 * sex_se),
    sex_p = sex_effect[["Pr(>|z|)"]]
  )
  abundance_results <- bind_rows(abundance_results, phenotype_result)
}

abundance_results <- abundance_results |>
  mutate(
    abundance_fdr = p.adjust(abundance_p, method = "BH"),
    sex_fdr = p.adjust(sex_p, method = "BH")
  )

# 6. Beta-binomial forest plot
# Each dot is an adjusted odds ratio. The bar shows its 95% confidence
# interval and the dashed line marks an odds ratio of 1.
forest_data <- bind_rows(
  abundance_results |> transmute(phenotype, odds_ratio, lower_95, upper_95,
                       contrast = "Primary vs metastatic"),
  abundance_results |> transmute(phenotype, odds_ratio = sex_odds_ratio,
                       lower_95 = sex_lower_95, upper_95 = sex_upper_95,
                       contrast = "Male vs female")
) |>
  mutate(label = str_remove(phenotype, " \\(.*"))

forest <- ggplot(forest_data, aes(odds_ratio, label)) +
  geom_vline(xintercept = 1, linetype = 2, color = "gray50") +
  geom_segment(aes(x = lower_95, xend = upper_95, y = label, yend = label)) +
  geom_point(color = "#21618C", size = 2.5) +
  scale_x_log10() + facet_wrap(~ contrast, scales = "free_x") +
  labs(x = "Adjusted odds ratio (95% CI)", y = NULL) +
  theme_minimal()
ggsave("results/beta_binomial_forest.png", forest, width = 11, height = 6)

# 7. Overall and recurrence-free survival
# Both endpoints start at diagnosis. Overall survival counts death.
# Recurrence-free survival counts the first recurrence or death. Patients
# without an observed event are censored at their last follow-up. Each
# phenotype has its own median cutoff for high versus low abundance.
survival_times <- clinical |>
  transmute(
    patient_id,
    os_days = coalesce(days_to_death, days_to_last_follow_up),
    rfs_days = pmin(days_to_recurrence, days_to_death, days_to_last_follow_up,
                   na.rm = TRUE),
    rfs_event = as.integer(recurrence_status == 1 | death_status == 1)
  )

survival_data <- inner_join(patients, survival_times, by = "patient_id")
# Calculate a separate median for each phenotype. A patient can be
# high for one phenotype and low for another. Ties go in the high group.
survival_data <- survival_data |>
  group_by(phenotype) |>
  mutate(
    median_fraction = median(fraction),
    abundance_group = if_else(fraction >= median_fraction, "High", "Low"),
    abundance_group = factor(abundance_group, levels = c("Low", "High"))
  ) |>
  ungroup()

survival_results <- tibble()
colors <- c("#21618C", "#B03A2E")

for (phenotype_name in phenotype_names) {
  one_phenotype <- survival_data |> filter(phenotype == phenotype_name)

  # survfit() estimates the curves. survdiff() compares them (log-rank test).
  os_fit <- survfit(Surv(os_days, death_status) ~ abundance_group, data = one_phenotype)
  rfs_fit <- survfit(Surv(rfs_days, rfs_event) ~ abundance_group, data = one_phenotype)
  os_test <- survdiff(Surv(os_days, death_status) ~ abundance_group, data = one_phenotype)
  rfs_test <- survdiff(Surv(rfs_days, rfs_event) ~ abundance_group, data = one_phenotype)

  survival_results <- bind_rows(survival_results, tibble(
    phenotype = phenotype_name,
    os_p = pchisq(os_test$chisq, df = 1, lower.tail = FALSE),
    rfs_p = pchisq(rfs_test$chisq, df = 1, lower.tail = FALSE)
  ))

  # Save the OS and RFS curves together, with tick marks for censoring.
  filename <- str_remove(phenotype_name, " \\(.*") |>
    str_replace_all("[^A-Za-z0-9]+", "_") |>
    str_to_lower()

  png(file.path("results", paste0(filename, "_kaplan_meier.png")),
      width = 1440, height = 760, res = 144)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(0, 0, 2, 0))

  plot(os_fit, col = colors, lwd = 2, conf.int = FALSE, mark.time = TRUE,
       xlab = "Days from diagnosis", ylab = "Survival probability",
       main = "Overall survival", ylim = c(0, 1))
  legend("topright", c("Low", "High"), col = colors, lwd = 2, bty = "n")

  plot(rfs_fit, col = colors, lwd = 2, conf.int = FALSE, mark.time = TRUE,
       xlab = "Days from diagnosis", ylab = "Survival probability",
       main = "Recurrence-free survival", ylim = c(0, 1))
  legend("topright", c("Low", "High"), col = colors, lwd = 2, bty = "n")

  mtext(phenotype_name, side = 3, outer = TRUE)
  dev.off()
}

survival_results <- survival_results |>
  mutate(
    os_fdr = p.adjust(os_p, method = "BH"),
    rfs_fdr = p.adjust(rfs_p, method = "BH")
  )

# 8. Save the combined results
# Join the abundance model and survival results by phenotype and write one
# CSV.
results <- left_join(abundance_results, survival_results, by = "phenotype") |>
  select(phenotype, odds_ratio, lower_95, upper_95, abundance_p,
         sex_odds_ratio, sex_lower_95, sex_upper_95, sex_p,
         os_p, rfs_p, abundance_fdr, sex_fdr, os_fdr, rfs_fdr)
write_csv(results, "results/phenotype_results.csv")
print(results)

