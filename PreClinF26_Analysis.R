#Installing packages I might need
install.packages("performance")

library("data.table")
library("dplyr")
library("parallel")
library('stringr')
library('ggplot2')
library('performance')

#Load csv file
source = as.data.frame(fread(file = "/home/hice1/iaristegui3/scratch/VIPF26/PreClinical-Clinical 2026-27 Paper Summary(Workable data).csv", header = TRUE))

#Make sure every blank cell has N/A
source[is.na(source) | source == ""] <- "N/A"

#Delete first row
source <- source[-1, ]

#Clean all column names for easier analysis
install.packages("janitor")
library(janitor)

source <- clean_names(source)
names(source)

#Change our organism ID column name
names(source)[names(source) == "our_organism_id_ccf26_dataset_individualnumber"] <- "our_organism_id"

##Download source file
#First, remove paper we found had significantly different RT
source2 <- source %>%
  filter(!grepl("F5601T$", trimws(as.character(paper_citation)))) %>%
  mutate(paper_citation = droplevels(as.factor(paper_citation)))

#Then, keep only acute values
source2 <- source2 %>%
  mutate(time_between_tbi_and_testing_weeks =
           suppressWarnings(as.numeric(trimws(as.character(time_between_tbi_and_testing_weeks))))) %>%
  filter(!is.na(time_between_tbi_and_testing_weeks),
         time_between_tbi_and_testing_weeks <= 3)

#Delete any fully blank columns
source2 <- source2 %>% select(where(~ !all(. %in% c("N/A", "", NA))))

install.packages("writexl")
library(writexl)

write_xlsx(source2,
           "/home/hice1/iaristegui3/scratch/VIPF26/source2.xlsx")

#Also keep original source file
write_xlsx(source,
           "/home/hice1/iaristegui3/scratch/VIPF26/source.xlsx")

#Create only-sham file
sham_source <- source %>% filter(tbi_intended_severity == "Sham")

#For sham delete fully blank columns
sham_source <- sham_source %>% select(where(~ !all(. %in% c("N/A", "", NA))))

###Model differences across shams#####

#Change a few cell names for consistency
sham_source$tbi_model[sham_source$tbi_model == "Fluid percussion injury"] <- "FPI"
sham_source$tbi_model[sham_source$tbi_model == "Lateral Fluid Percussion Injury"] <- "FPI"
sham_source$tbi_model[sham_source$tbi_model == "Midline fluid percussion injury"] <- "FPI"
sham_source$tbi_model[sham_source$tbi_model == "Weight drop"] <- "CHI + Weight drop"
sham_source$tbi_model[sham_source$tbi_model == "CHI"] <- "CHI + Weight drop"
sham_source$organism_strain[sham_source$organism_strain == "Long Evans"] <- "Long-evans"

#Create only-sham acute file
sham_acute <- sham_source %>%
  mutate(time_between_tbi_and_testing_weeks =
           suppressWarnings(as.numeric(trimws(as.character(time_between_tbi_and_testing_weeks))))) %>%
  filter(!is.na(time_between_tbi_and_testing_weeks),
         time_between_tbi_and_testing_weeks <= 3)
sham_acute <- sham_acute %>% select(where(~ !all(. %in% c("N/A", "", NA))))

#Check whether any organism has more than one model (would be mistake in data collection)
sham_source %>%
  distinct(our_organism_id, tbi_model) %>%
  count(our_organism_id) %>%
  filter(n > 1)

#N of each model in a table
tbi_counts <- table(unique(sham_source[, c("our_organism_id", "tbi_model")])$tbi_model) #for all sham
tbi_counts <- tbi_counts[!names(tbi_counts) %in% c("N/A", "")]   # drop missing
tbi_counts <- sort(tbi_counts, decreasing = TRUE)

tbi_counts_acute <- table(unique(sham_acute[, c("our_organism_id", "tbi_model")])$tbi_model) #for acute sham
tbi_counts_acute <- tbi_counts_acute[!names(tbi_counts_acute) %in% c("N/A", "")]   # drop missing
tbi_counts_acute <- sort(tbi_counts_acute, decreasing = TRUE)

#Create a bar graph of Ns
par(mar = c(4, 10, 4, 2)) #for all sham
barplot(rev(tbi_counts), horiz = TRUE, las = 1,
        xlab = "Number of sham organisms (N)", col = "steelblue",
        main = "Organisms by TBI model")

par(mar = c(4, 10, 4, 2)) #for acute sham
barplot(rev(tbi_counts_acute), horiz = TRUE, las = 1,
        xlab = "Number of sham organisms (N), acute", col = "steelblue",
        main = "Organisms by TBI model")

#Ns of each strain in a table
strain_counts <- table(unique(sham_source[, c("our_organism_id", "organism_strain")])$organism_strain) #for all sham
strain_counts <- strain_counts[!names(strain_counts) %in% c("N/A", "")]   # drop missing
strain_counts <- sort(strain_counts, decreasing = TRUE)

strain_counts_acute <- table(unique(sham_acute[, c("our_organism_id", "organism_strain")])$organism_strain) #for acute sham
strain_counts_acute <- strain_counts_acute[!names(strain_counts_acute) %in% c("N/A", "")]   # drop missing
strain_counts_acute <- sort(strain_counts_acute, decreasing = TRUE)


#Create a bar graph of Ns
par(mar = c(4, 10, 4, 2)) #for all sham
barplot(rev(strain_counts), horiz = TRUE, las = 1,
        xlab = "Number of sham organisms (N)", col = "steelblue",
        main = "Organisms by strain")

par(mar = c(4, 10, 4, 2)) #for acute sham
barplot(rev(strain_counts_acute), horiz = TRUE, las = 1,
        xlab = "Number of sham organisms (N), acute", col = "steelblue",
        main = "Organisms by strain")

###Statistical differences across shams - ANOVA###

#Created a table with paper citation, organism ID, time bwn TBI and testing, severity, spatial memory z score, standardized anxiety, 
#standardized depression, standardized other behavioral, standardized RT, standardized NSS, standardized motor,
#standardized biomarkers
comparison1_table <- sham_acute %>% select(paper_citation, our_organism_id, tbi_intended_severity, time_between_tbi_and_testing_weeks, standardized_spatial_memory_z_score_within_study, standardized_anxiety_like_behavior_measure_z_score, standardized_depressive_like_behavior_measure_z_score, standardized_righting_time_z_score, standardized_nss_z_score, standardized_other_motor_measure_z_score, standardized_gfap_tissue_measure_z_score, standadized_s100b_tissue_measure_z_score, standardized_iba1_tissue_measure_z_score, standardized_cd68_tissue_measure_z_score, standardized_cd68_tissue_measure_z_score, standardized_tmem119_tissue_measure_z_score, standardized_il_10_tissue_measure_z_score, standardized_tnf_a_tissue_measure_z_score)

#Looped through table columns. Checked for normality and homoscedasticity. If both assumptions are met, ran ANOVA between paper groups. 
#If not normal, reported out. Using unadjusted alpha value initially, will adjust later if needed once all tests are completed
alpha <- 0.05

# Outcome columns = everything except the ID/grouping columns
id_cols  <- c("paper_citation", "our_organism_id")
outcomes <- setdiff(names(comparison1_table), id_cols)

# Make sure outcomes are numeric and the grouping is a factor
comparison1_table$paper_citation <- as.factor(comparison1_table$paper_citation)

na_strings <- c("N/A", "")

is_numericish <- function(x) {
  x <- trimws(as.character(x))
  v <- x[!is.na(x) & !(x %in% na_strings)]
  length(v) > 0 && !any(is.na(suppressWarnings(as.numeric(v))))
}

numeric_flag <- sapply(comparison1_table[outcomes], is_numericish)
non_numeric  <- outcomes[!numeric_flag]
outcomes     <- outcomes[numeric_flag]   

results_ANOVA <- data.frame(
  variable  = non_numeric,
  n         = NA, n_papers = NA,
  shapiro_p = NA, levene_p = NA, anova_F = NA, anova_p = NA,
  status    = rep("Non-numeric - not analyzed", length(non_numeric))
)

for (col in outcomes) {
  d <- comparison1_table[!is.na(comparison1_table$paper_citation), c("paper_citation", col)]
  names(d) <- c("paper", "y")
  d$y <- suppressWarnings(as.numeric(trimws(as.character(d$y))))   #placeholders become NA on the copy only
  d <- d[!is.na(d$y), ]                                            #now dropped
  d$paper <- droplevels(d$paper) 
  
  # Drop papers with fewer than 2 observations
  keep <- names(which(table(d$paper) >= 5))
  d <- d[d$paper %in% keep, ]
  d$paper <- droplevels(d$paper)
  
  row <- data.frame(variable = col, n = nrow(d), n_papers = nlevels(d$paper),
                    shapiro_p = NA, levene_p = NA, anova_F = NA, anova_p = NA,
                    status = NA)
  
  if (nlevels(d$paper) < 2 || nrow(d) < 5) {
    row$status <- "Not enough data (need 2+ papers with 5+ observations each)"
    results_ANOVA <- rbind(results_ANOVA, row); next
  }
  
  # Normality: Shapiro-Wilk on ANOVA residuals
  fit <- aov(y ~ paper, data = d)
  res <- residuals(fit)
  if (length(res) > 5000) res <- sample(res, 5000)   #shapiro.test limit
  row$shapiro_p <- shapiro.test(res)$p.value
  
  # Homoscedasticity: Levene/Brown-Forsythe (ANOVA on absolute deviations from group median)
  d$absdev <- abs(d$y - ave(d$y, d$paper, FUN = median))
  row$levene_p <- anova(lm(absdev ~ paper, data = d))$`Pr(>F)`[1]
  
  if (row$shapiro_p < alpha) {
    row$status <- "Not normal - ANOVA not run"
  } else if (row$levene_p < alpha) {
    row$status <- "Normal but unequal variances - ANOVA not run"
  } else {
    a <- summary(fit)[[1]]
    row$anova_F <- a$`F value`[1]
    row$anova_p <- a$`Pr(>F)`[1]
    row$status  <- "Assumptions met - ANOVA run"
  }
  results_ANOVA <- rbind(results_ANOVA, row)
}

###Statistical differences across shams - Kruskal-Wallis###

#Create a new table with variables identified as not normal within results_ANOVA. Loop like before and run Kruskal-Wallis test

not_normal <- results_ANOVA[grepl("^Not normal", results_ANOVA$status), ]
kw_vars <- not_normal$variable

results_KW <- data.frame()

for (col in kw_vars) {
  d <- comparison1_table[!is.na(comparison1_table$paper_citation), c("paper_citation", col)]
  names(d) <- c("paper", "y")
  d$y <- suppressWarnings(as.numeric(trimws(as.character(d$y))))   # conversion on the copy only
  d <- d[!is.na(d$y), ]
  d$paper <- droplevels(as.factor(d$paper))
  
  row <- data.frame(variable = col, n = nrow(d), n_papers = nlevels(d$paper),
                    KW_chisq = NA, df = NA, KW_p = NA, status = NA)
  
  if (nlevels(d$paper) < 2 || nrow(d) < 5) {
    row$status <- "Not enough data (need 2+ papers and 5+ total observations)"
    results_KW <- rbind(results_KW, row); next
  }
  
  kw <- kruskal.test(y ~ paper, data = d)
  row$KW_chisq <- unname(kw$statistic)
  row$df       <- unname(kw$parameter)
  row$KW_p     <- kw$p.value
  row$status   <- ifelse(kw$p.value < alpha, "Significant (unadjusted)", "Not significant (unadjusted)")
  
  results_KW <- rbind(results_KW, row)
}

#Adjust for repetitive testing using Bonferroni correction
#Grouping ANOVA and KW tests for these.

combined <- bind_rows(
  results_ANOVA %>%
    filter(!is.na(anova_p)) %>%
    transmute(variable, test = "ANOVA", n = as.numeric(n), n_papers = as.numeric(n_papers),
              statistic = as.numeric(anova_F), p = as.numeric(anova_p)),
  results_KW %>%
    filter(!is.na(KW_p)) %>%
    transmute(variable, test = "Kruskal-Wallis", n = as.numeric(n), n_papers = as.numeric(n_papers),
              statistic = as.numeric(KW_chisq), p = as.numeric(KW_p))
)

anyDuplicated(combined$variable)   # should be 0 if each variable is tested successfully once

m <- nrow(combined)                #number of tests in the family
combined <- combined %>%
  mutate(p_bonf = p.adjust(p, method = "bonferroni"),
         sig_unadjusted = p < alpha,
         sig_bonferroni = p_bonf < alpha) %>%
  arrange(p)

m
alpha / m                          # equivalent adjusted threshold for raw p-values
combined

###Visualize significant results - Time between tbi and testing###

d <- comparison1_table[!is.na(comparison1_table$paper_citation), c("paper_citation", "time_between_tbi_and_testing_weeks")]
names(d) <- c("paper", "y")
d$y <- suppressWarnings(as.numeric(trimws(as.character(d$y))))
d <- d[!is.na(d$y), ]
d$paper <- droplevels(as.factor(d$paper))

#Ordering papers by median so the pattern is easy to read
d$paper <- reorder(d$paper, d$y, FUN = median)

#Shortening paper names to last 5 letters
levels(d$paper) <- substr(levels(d$paper), nchar(levels(d$paper)) - 5, nchar(levels(d$paper)))

#Adding n per paper to label 
n_per_paper <- table(d$paper)[levels(d$paper)]
levels(d$paper) <- paste0(trimws(levels(d$paper)), " (n=", n_per_paper, ")")

#Using adjusted p-value from combined table
p_adj <- combined$p_bonf[combined$variable == "time_between_tbi_and_testing_weeks"]
test  <- combined$test[combined$variable == "time_between_tbi_and_testing_weeks"]
ttl   <- paste0("Time between TBI and testing by paper\n",
                test, ", Bonferroni-adjusted p = ",
                ifelse(p_adj < 0.001, "<0.001", sprintf("%.3f", p_adj)))

par(mar = c(5, 9, 4, 2))     # wide left margin for long citations
boxplot(y ~ paper, data = d, horizontal = TRUE, las = 1,
        cex.axis = 0.7,
        col = "lightsteelblue", outline = FALSE,
        ylab = "",
        xlab = "Time between TBI and testing", main = ttl)
stripchart(y ~ paper, data = d, method = "jitter", jitter = 0.15,
           pch = 16, col = rgb(0, 0, 0, 0), vertical = FALSE, add = TRUE)
title(ylab = "Paper", line = 7)

###Visualize significant results - Standardized righting time###
#Essentially repeat same graph 
d <- comparison1_table[!is.na(comparison1_table$paper_citation), c("paper_citation", "standardized_righting_time_z_score")]
names(d) <- c("paper", "y")
d$y <- suppressWarnings(as.numeric(trimws(as.character(d$y))))
d <- d[!is.na(d$y), ]
d$paper <- droplevels(as.factor(d$paper))

#Ordering papers by median so the pattern is easy to read
d$paper <- reorder(d$paper, d$y, FUN = median)

#Shortening paper names to last 5 letters
levels(d$paper) <- substr(levels(d$paper), nchar(levels(d$paper)) - 5, nchar(levels(d$paper)))

#Adding n per paper to label 
n_per_paper <- table(d$paper)[levels(d$paper)]
levels(d$paper) <- paste0(trimws(levels(d$paper)), " (n=", n_per_paper, ")")

#Using adjusted p-value from combined table
p_adj <- combined$p_bonf[combined$variable == "standardized_righting_time_z_score"]
test  <- combined$test[combined$variable == "standardized_righting_time_z_score"]
ttl   <- paste0("Standardized righting time by paper\n",
                test, ", Bonferroni-adjusted p = ",
                ifelse(p_adj < 0.001, "<0.001", sprintf("%.3f", p_adj)))

par(mar = c(5, 9, 4, 2))     # wide left margin for long citations
boxplot(y ~ paper, data = d, horizontal = TRUE, las = 1,
        cex.axis = 0.7,
        col = "lightsteelblue", outline = FALSE,
        ylab = "",
        xlab = "Standardized righting time", main = ttl)
stripchart(y ~ paper, data = d, method = "jitter", jitter = 0.15,
           pch = 16, col = rgb(0, 0, 0, 0), vertical = FALSE, add = TRUE)
title(ylab = "Paper", line = 7)

##Rerun analysis excluding F5601T##

#Make sure it actually corresponds to one paper
unique(comparison1_table$paper_citation[grepl("F5601T$", trimws(comparison1_table$paper_citation))])

#Create new comparison table without this paper
comparison2_table <- comparison1_table %>%
  filter(!grepl("F5601T$", trimws(as.character(paper_citation)))) %>%
  mutate(paper_citation = droplevels(as.factor(paper_citation)))

#Rerun analysis using comparison table 2
alpha <- 0.05

# Outcome columns = everything except the ID/grouping columns
id_cols  <- c("paper_citation", "our_organism_id")
outcomes <- setdiff(names(comparison2_table), id_cols)

# Make sure outcomes are numeric and the grouping is a factor
comparison2_table$paper_citation <- as.factor(comparison2_table$paper_citation)

na_strings <- c("N/A", "")

is_numericish <- function(x) {
  x <- trimws(as.character(x))
  v <- x[!is.na(x) & !(x %in% na_strings)]
  length(v) > 0 && !any(is.na(suppressWarnings(as.numeric(v))))
}

numeric_flag <- sapply(comparison2_table[outcomes], is_numericish)
non_numeric  <- outcomes[!numeric_flag]
outcomes     <- outcomes[numeric_flag]   

results_ANOVA <- data.frame(
  variable  = non_numeric,
  n         = NA, n_papers = NA,
  shapiro_p = NA, levene_p = NA, anova_F = NA, anova_p = NA,
  status    = rep("Non-numeric - not analyzed", length(non_numeric))
)

for (col in outcomes) {
  d <- comparison2_table[!is.na(comparison2_table$paper_citation), c("paper_citation", col)]
  names(d) <- c("paper", "y")
  d$y <- suppressWarnings(as.numeric(trimws(as.character(d$y))))   #placeholders become NA on the copy only
  d <- d[!is.na(d$y), ]                                            #now dropped
  d$paper <- droplevels(d$paper) 
  
  # Drop papers with fewer than 2 observations
  keep <- names(which(table(d$paper) >= 5))
  d <- d[d$paper %in% keep, ]
  d$paper <- droplevels(d$paper)
  
  row <- data.frame(variable = col, n = nrow(d), n_papers = nlevels(d$paper),
                    shapiro_p = NA, levene_p = NA, anova_F = NA, anova_p = NA,
                    status = NA)
  
  if (nlevels(d$paper) < 2 || nrow(d) < 5) {
    row$status <- "Not enough data (need 2+ papers with 5+ observations each)"
    results_ANOVA <- rbind(results_ANOVA, row); next
  }
  
  # Normality: Shapiro-Wilk on ANOVA residuals
  fit <- aov(y ~ paper, data = d)
  res <- residuals(fit)
  if (length(res) > 5000) res <- sample(res, 5000)   #shapiro.test limit
  row$shapiro_p <- shapiro.test(res)$p.value
  
  # Homoscedasticity: Levene/Brown-Forsythe (ANOVA on absolute deviations from group median)
  d$absdev <- abs(d$y - ave(d$y, d$paper, FUN = median))
  row$levene_p <- anova(lm(absdev ~ paper, data = d))$`Pr(>F)`[1]
  
  if (row$shapiro_p < alpha) {
    row$status <- "Not normal - ANOVA not run"
  } else if (row$levene_p < alpha) {
    row$status <- "Normal but unequal variances - ANOVA not run"
  } else {
    a <- summary(fit)[[1]]
    row$anova_F <- a$`F value`[1]
    row$anova_p <- a$`Pr(>F)`[1]
    row$status  <- "Assumptions met - ANOVA run"
  }
  results_ANOVA <- rbind(results_ANOVA, row)
}

###Statistical differences across shams - Kruskal-Wallis###

#Create a new table with variables identified as not normal within results_ANOVA. Loop like before and run Kruskal-Wallis test

not_normal <- results_ANOVA[grepl("^Not normal", results_ANOVA$status), ]
kw_vars <- not_normal$variable

results_KW <- data.frame()

for (col in kw_vars) {
  d <- comparison2_table[!is.na(comparison2_table$paper_citation), c("paper_citation", col)]
  names(d) <- c("paper", "y")
  d$y <- suppressWarnings(as.numeric(trimws(as.character(d$y))))   # conversion on the copy only
  d <- d[!is.na(d$y), ]
  d$paper <- droplevels(as.factor(d$paper))
  
  row <- data.frame(variable = col, n = nrow(d), n_papers = nlevels(d$paper),
                    KW_chisq = NA, df = NA, KW_p = NA, status = NA)
  
  if (nlevels(d$paper) < 2 || nrow(d) < 5) {
    row$status <- "Not enough data (need 2+ papers and 5+ total observations)"
    results_KW <- rbind(results_KW, row); next
  }
  
  kw <- kruskal.test(y ~ paper, data = d)
  row$KW_chisq <- unname(kw$statistic)
  row$df       <- unname(kw$parameter)
  row$KW_p     <- kw$p.value
  row$status   <- ifelse(kw$p.value < alpha, "Significant (unadjusted)", "Not significant (unadjusted)")
  
  results_KW <- rbind(results_KW, row)
}

#Adjust for repetitive testing using Bonferroni correction
#Grouping ANOVA and KW tests for these.

combined <- bind_rows(
  results_ANOVA %>%
    filter(!is.na(anova_p)) %>%
    transmute(variable, test = "ANOVA", n = as.numeric(n), n_papers = as.numeric(n_papers),
              statistic = as.numeric(anova_F), p = as.numeric(anova_p)),
  results_KW %>%
    filter(!is.na(KW_p)) %>%
    transmute(variable, test = "Kruskal-Wallis", n = as.numeric(n), n_papers = as.numeric(n_papers),
              statistic = as.numeric(KW_chisq), p = as.numeric(KW_p))
)

anyDuplicated(combined$variable)   #should be 0 if each variable is tested successfully once

m <- nrow(combined)                #number of tests in the family
combined <- combined %>%
  mutate(p_bonf = p.adjust(p, method = "bonferroni"),
         sig_unadjusted = p < alpha,
         sig_bonferroni = p_bonf < alpha) %>%
  arrange(p)

m
alpha / m                          #equivalent adjusted threshold for raw p-values
combined
