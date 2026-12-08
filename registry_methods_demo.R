# =====================================================================
# Before You Analyse: methods demo for registry data (RStudio)
# Data: registry_methods_simulated.csv (2,000 simulated patients, NOT real)
# Follows the seven stations of the online Registry Methods Lab.
# Needs only base R and the 'survival' package (installed with R).
# Simulation truths: surgery HR 0.70 for cancer death; rural residence
# HR 1.15 for cancer death at the same stage; Drug X has NO effect.
# =====================================================================

library(survival)

reg <- read.csv("registry_methods_simulated.csv", colClasses = c(comorbidity = "character"))
reg$stage       <- factor(reg$stage, levels = c("I", "II", "III", "IV"))
reg$region      <- factor(reg$region, levels = c("Urban", "Rural"))
reg$comorbidity <- factor(reg$comorbidity, levels = c("0", "1", "2+"))
reg$surgery     <- factor(reg$surgery, levels = c("No", "Yes"))
reg$cancer_death <- as.integer(reg$cause_of_death == "Cancer")
reg$age10 <- (reg$age - 68) / 10          # age per 10 years

# --- 1. Question -> method --------------------------------------------
# Binary outcome, comparison: is stage IV more common in rural patients?
reg$stage4 <- as.integer(reg$stage == "IV")
prop.table(table(reg$region, reg$stage4), 1)
fit_logit <- glm(stage4 ~ region + age10 + sex, family = binomial, data = reg)
exp(cbind(OR = coef(fit_logit), confint.default(fit_logit)))   # odds ratios

# Time-to-event outcome, description: overall 5-year survival
summary(survfit(Surv(followup_months, dead) ~ 1, data = reg), times = 60)

# --- 2. Missing data ---------------------------------------------------
# Hide 30% of stage values in a way that depends on stage itself (MNAR)
set.seed(2026)
p_miss <- plogis(-1.6 + 2.2 * (reg$stage == "IV") + 0.4 * (reg$stage == "III"))
reg$stage_obs <- reg$stage
reg$stage_obs[runif(nrow(reg)) < p_miss] <- NA
mean(is.na(reg$stage_obs))                       # share missing
mean(reg$stage == "IV")                          # truth
mean(reg$stage_obs == "IV", na.rm = TRUE)        # complete cases: too low
# Warning sign: do patients with missing stage survive differently?
survdiff(Surv(followup_months, dead) ~ is.na(stage_obs), data = reg)
# (Multiple imputation, e.g. the 'mice' package, helps when data are
#  missing at random given observed variables, but not in this MNAR case.)

# --- 3. Confounding and what to adjust for -----------------------------
# Outcome: death from colorectal cancer (other deaths censored)
coxph(Surv(followup_months, cancer_death) ~ surgery, data = reg)                       # crude
coxph(Surv(followup_months, cancer_death) ~ surgery + stage, data = reg)               # + stage
coxph(Surv(followup_months, cancer_death) ~ surgery + stage + age10 + comorbidity, data = reg)

# Rural residence: stage is a MEDIATOR, so the two models answer different questions
coxph(Surv(followup_months, cancer_death) ~ region + age10 + comorbidity, data = reg)          # total effect
coxph(Surv(followup_months, cancer_death) ~ region + stage + age10 + comorbidity, data = reg)  # same-stage effect

# --- 4. Immortal time bias: Drug X (no true effect) --------------------
elig <- subset(reg, surgery == "Yes" & stage %in% c("II", "III", "IV"))
elig$drug <- as.integer(elig$drug_x == "Yes")

# Wrong: treated vs untreated from diagnosis
coxph(Surv(followup_months, dead) ~ drug, data = elig)

# Landmark at 9 months
lm9 <- subset(elig, followup_months > 9)
lm9$drug9 <- as.integer(lm9$drug == 1 & lm9$drug_x_start_month <= 9)
coxph(Surv(followup_months - 9, dead) ~ drug9, data = lm9)

# Right: time-varying exposure (untreated until the start date)
elig$id <- seq_len(nrow(elig))
tv <- tmerge(elig[, c("id", "dead")], elig, id = id,
             death = event(followup_months, dead),
             on_drug = tdc(ifelse(elig$drug == 1, elig$drug_x_start_month, NA)))
coxph(Surv(tstart, tstop, death) ~ on_drug, data = tv)

# --- 5. Competing risks -------------------------------------------------
reg$event <- factor(ifelse(reg$cause_of_death == "Cancer", "cancer",
                    ifelse(reg$cause_of_death == "Other", "other", "censor")),
                    levels = c("censor", "cancer", "other"))
old <- subset(reg, age >= 80)
km_old  <- survfit(Surv(followup_months, cancer_death) ~ 1, data = old)
cif_old <- survfit(Surv(followup_months, event) ~ 1, data = old)       # Aalen-Johansen
1 - summary(km_old, times = 60)$surv                                    # 1 - KM: overstated
summary(cif_old, times = 60)$pstate                                     # columns: still alive, cancer death, other death
plot(cif_old, col = c("darkblue", "darkgreen"), lwd = 2, xscale = 12,
     xlab = "Years since diagnosis", ylab = "Cumulative incidence")
lines(km_old, fun = "event", col = "darkorange", lty = 2, conf.int = FALSE, lwd = 2)
legend("topleft", c("Cancer death (CIF)", "Other death (CIF)", "1 - KM, cancer death"),
       col = c("darkblue", "darkgreen", "darkorange"), lty = c(1, 1, 2), lwd = 2, bty = "n")

# --- 6. Lead-time bias ----------------------------------------------------
sym <- subset(reg, screen_detected == "No")
summary(survfit(Surv(followup_months, dead) ~ 1, data = sym), times = 60)
summary(survfit(Surv(followup_months + 24, dead) ~ 1, data = sym), times = 60)  # diagnosed 2 years earlier
# Same deaths on the same dates: survival from diagnosis "improves" anyway

# --- 7. Multiple testing ---------------------------------------------------
set.seed(1)
reg$drug_y <- rbinom(nrow(reg), 1, 0.5)            # random, no effect
groups <- list(all = TRUE, men = reg$sex == "Male", women = reg$sex == "Female",
               urban = reg$region == "Urban", rural = reg$region == "Rural",
               under65 = reg$age < 65, age65_79 = reg$age >= 65 & reg$age < 80, over80 = reg$age >= 80,
               stageI = reg$stage == "I", stageII = reg$stage == "II", stageIII = reg$stage == "III", stageIV = reg$stage == "IV")
p <- sapply(groups, function(g) {
  d <- reg[g, ]
  sd <- survdiff(Surv(followup_months, dead) ~ drug_y, data = d)
  pchisq(sd$chisq, df = 1, lower.tail = FALSE)
})
round(p, 3)
sum(p < 0.05)                                       # "findings" by chance
round(p.adjust(p, method = "bonferroni"), 3)
