# =====================================================================
# Statistics with a cancer registry: live demo in RStudio
# Data: cancer_registry_simulated.csv (1,000 simulated patients, NOT real)
# Same data and same six steps as the online Statistics Lab.
# Only base R and the 'survival' package (installed with R) are needed.
# =====================================================================

library(survival)

reg <- read.csv("cancer_registry_simulated.csv")
reg$stage  <- factor(reg$stage,  levels = c("I", "II", "III", "IV"))
reg$region <- factor(reg$region, levels = c("Urban", "Rural"))

# --- 1. Meet the data ------------------------------------------------
head(reg, 10)
str(reg)
summary(reg)                  # note the NA's in tumour_size_mm

# --- 2. Describe -----------------------------------------------------
# Numerical, roughly symmetric: mean and SD
mean(reg$age); sd(reg$age)

# Numerical, skewed: median and IQR
median(reg$tumour_size_mm, na.rm = TRUE)
quantile(reg$tumour_size_mm, c(.25, .75), na.rm = TRUE)
mean(reg$tumour_size_mm, na.rm = TRUE)          # pulled up by large tumours

hist(reg$tumour_size_mm, breaks = 30, col = "grey80",
     main = "Tumour size", xlab = "Tumour size (mm)")
abline(v = mean(reg$tumour_size_mm, na.rm = TRUE), col = "darkorange", lwd = 3)
abline(v = median(reg$tumour_size_mm, na.rm = TRUE), lwd = 3, lty = 2)

# Categorical: counts and percentages
table(reg$stage)
round(100 * prop.table(table(reg$stage)), 1)
barplot(table(reg$stage), main = "Stage at diagnosis", ylab = "Patients")

# --- 3. Uncertainty: 95% confidence interval for a proportion --------
k <- sum(reg$stage == "IV"); n <- nrow(reg)
binom.test(k, n)$conf.int                      # whole registry

set.seed(1)
s <- reg[sample(nrow(reg), 50), ]              # a sample of 50 patients
binom.test(sum(s$stage == "IV"), 50)$conf.int  # much wider

# --- 4. Compare groups -----------------------------------------------
tab <- table(reg$region, StageIV = reg$stage == "IV")
tab
round(100 * prop.table(tab, 1), 1)
chisq.test(tab)                                # categorical vs categorical

t.test(age ~ region, data = reg)               # numerical vs two groups

# --- 5. Survival -----------------------------------------------------
fit_all <- survfit(Surv(followup_months, dead) ~ 1, data = reg)
summary(fit_all, times = 60)                   # 5-year survival

fit_stage <- survfit(Surv(followup_months, dead) ~ stage, data = reg)
plot(fit_stage, col = 1:4, lwd = 2, xscale = 12, xmax = 120,
     xlab = "Years since diagnosis", ylab = "Proportion alive")
legend("bottomleft", legend = levels(reg$stage), col = 1:4, lwd = 2, bty = "n")
summary(fit_stage, times = 60)
survdiff(Surv(followup_months, dead) ~ stage, data = reg)   # log-rank test

# --- 6. Confounding --------------------------------------------------
fit_region <- survfit(Surv(followup_months, dead) ~ region, data = reg)
summary(fit_region, times = 60)                # rural looks worse

round(100 * prop.table(table(reg$region, reg$stage), 1), 1)  # rural = later stage

# Compare like with like: within each stage
summary(survfit(Surv(followup_months, dead) ~ region + stage, data = reg),
        times = 60)

# The same idea in a regression model
coxph(Surv(followup_months, dead) ~ region, data = reg)               # crude HR
coxph(Surv(followup_months, dead) ~ region + stage + age, data = reg) # adjusted HR
