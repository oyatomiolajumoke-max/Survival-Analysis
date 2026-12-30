#NAME: [redacted]
#MATRIC NO: [redacted]
#TRACK: M.SC. [redacted]

library(survival)



# QUESTION 1  Heart Failure Transition Analysis

# Read dataset into R

heart <- read.csv("Heart 2025.csv")

dim(heart) # 280 patients were found and not 299 as said in the question instruction, 13 columns. No missing values.
table(heart$sex) # 94 women , 186 men 

#The event of interest in this study is the transition from in-patient to out-patient care. 
#Patients who died before making this transition were considered censored. 
#Therefore, Event = 0 represents a transition, while Event = 1 represents death (censored observation).

table(heart$Event == 0) # 188 transitions, 92 censored

# Cleaning up variable names by fixing the typo in "Platelets" and standardize "Sex" capitalization
names(heart)[names(heart) == "Pletelets"] <- "Platelets"
names(heart)[names(heart) == "sex"] <- "Sex"



## Question 1a Kaplan-Meier curves by smoking group, then the log-rank test


# Fitting non-parametric Kaplan-Meier survival curves stratified by smoking status (0 = non-smoker, 1 = smoker).
# Here, S(t) estimates the probability of remaining an in-patient beyond day t.

km_smoke <- survfit(Surv(TIME, Event == 0) ~ Smoking, data = heart)
print(km_smoke)

# Non-parametric log-rank test comparing transition curves between smoking strata:
# H0: S_nonsmoker(t) = S_smoker(t) vs H1: transition trajectories differ by smoking status

sd    <- survdiff(Surv(TIME, Event == 0) ~ Smoking, data = heart)
p_val <- 1 - pchisq(sd$chisq, df = length(sd$n) - 1)
sd     # shows the test table, chi-square and p-value

# Plot KM curves showing proportion still in hospital over time.
# Tick marks (mark.time = TRUE) indicate censored cases (patients who died before discharge).
plot(km_smoke, col = c("blue", "red"), lty = 1:2, lwd = 2, mark.time = TRUE,
     xlab = "Days", ylab = "Proportion still in-patient, S(t)")
legend("topright", c("Non-smokers", "Smokers"),
       col = c("blue", "red"), lty = 1:2, lwd = 2, bty = "n")
legend("bottomleft", paste("Log-rank p =", format.pval(p_val, digits = 2, eps = 0.001)),
       bty = "n")



## Question 1b S(100) with 95% CI (Greenwood variance, log scale = R default)


# Extract survival probability and 95% confidence intervals at fixed milestone t = 100 days.
# R uses Greenwood's variance formula evaluated on the log-survival scale (conf.type = "log") to keep bounds in [0, 1].
s100 <- summary(km_smoke, times = 100)

# Building summary table
# S_100: estimated probability of remaining in hospital at day 100
# F_100 = 1 - S_100: cumulative probability of discharge/transition by day 100
# CI inversion for cumulative transition (Ft) lower bound = 1 - S_upper, upper bound = 1 - S_lower
Table <- data.frame(
  Group   = ifelse(grepl("=0", s100$strata), "Non-smokers", "Smokers"), 
  S_100   = round(s100$surv, 4),
  S_lower = round(s100$lower, 4),
  S_upper = round(s100$upper, 4),
  F_100   = round(1 - s100$surv, 4),
  F_lower = round(1 - s100$upper, 4),
  F_upper = round(1 - s100$lower, 4)
)
Table


## Question 1c Cox model with all eleven explanatory variables

# Fitting multivariable semi-parametric Cox proportional hazards regression model.
# Surv(TIME, Event == 0) sets transition as the event, so HR > 1 implies faster transition to out-patient care.
# (.) takes every column except TIME and Event, which are inside Surv()
cox_full <- coxph(Surv(TIME, Event == 0) ~ ., data = heart)
summary(cox_full)


## Question 1d Model with the significant variable and the PH check

#BP is the only significant variable
# In the multivariable model, only High Blood Pressure (BP) achieved statistical significance (p < 0.05).
# Refitting univariable Cox model with BP alone:

cox_bp <- coxph(Surv(TIME, Event == 0) ~ BP, data = heart)
summary(cox_bp)
zph_bp <- cox.zph(cox_bp)   # score test on the Schoenfeld residuals
zph_bp
# Plot scaled Schoenfeld residuals against time with smoothing spline to visually detect any time-varying effect.
# Horizontal red dashed line represents estimated constant log-hazard ratio under the PH assumption.
plot(zph_bp)   # scaled Schoenfeld residuals vs time
abline(h = coef(cox_bp), col = "red", lty = 3)  
# constant beta under PH



# QUESTION 2  NCCTG Advanced Lung Cancer Data (built-in 'lung' dataset)

# Data cleaning and preparation:
# Column 1 ('inst') is an administrative institution code rather than a patient clinical attribute, and contains missing values.
# Dropping column 1 and applying na.omit() ensures a uniform complete-case sample across all comparative models.
#Removing rows with missing values once means every model below uses the same patients.

lung2 <- na.omit(lung[, -1])
dim(lung2)      # 168 complete cases
table(lung2$status)   # 47 censored (1), 121 deaths (2)



## Question 2a Cox model with all explanatory variables (Efron ties = default)


# Multivariable Cox model adjusting for all available baseline demographic and clinical covariates.
# Efron approximation is used by default in R for handling tied survival times.
cox_lung <- coxph(Surv(time, status) ~ ., data = lung2)
summary(cox_lung)
cor(lung2$ph.ecog, lung2$ph.karno)  # -0.82, explains the odd ph.karno sign



## Question 2b Tied death times, the exact partial likelihood vs Efron


# Tabulate ties among failure times (status == 2):
# First table shows the frequency of distinct tie sizes.
table(table(lung$time[lung$status == 2]))    # full data: 22 pairs, 2 triples
table(table(lung2$time[lung2$status == 2]))  # model data: 8 pairs, 1 triple
cox_exact <- update(cox_lung, ties = "exact")
cox_exact
# Side-by-side comparison of estimated coefficients and standard errors i.e Efron approximation vs Exact method.
# Confirms that with relatively few ties (8 pairs, 1 triple), Efron's approximation matches the exact method closely.
round(cbind(efron = coef(cox_lung), exact = coef(cox_exact),
            se_efron = sqrt(diag(vcov(cox_lung))),
            se_exact = sqrt(diag(vcov(cox_exact)))), 6)
c(efron = 2 * diff(cox_lung$loglik), exact = 2 * diff(cox_exact$loglik))  # LR tests 



## Question 2c Weibull AFT model with all explanatory variables


# Fit multivariable Accelerated Failure Time (AFT) model assuming a baseline Weibull distribution.
# Parameterisation in survreg: log(T) = mu + beta'Z + sigma*W
# Positive coefficients indicate prolonged survival (deceleration of event time), negative indicate shorter survival
aft_full <- survreg(Surv(time, status) ~ ., data = lung2, dist = "weibull")
summary(aft_full)
# Intercept (7.00): Baseline log-survival time when all covariates = 0 



## Question 2d Choice of distribution, variable selection, confidence intervals


# Model selection was performed using Akaike’s Information Criterion (AIC),
# where a lower value indicates superior relative model fit.
aft_weibull     <- survreg(Surv(time, status) ~ ., data = lung2, dist = "weibull")
aft_loglogistic <- survreg(Surv(time, status) ~ ., data = lung2, dist = "loglogistic")
aft_lognormal   <- survreg(Surv(time, status) ~ ., data = lung2, dist = "lognormal")
aft_exponential <- survreg(Surv(time, status) ~ ., data = lung2, dist = "exponential")
#Using the AIC Criteria
AIC(aft_weibull)
AIC(aft_loglogistic)
AIC(aft_lognormal)
AIC(aft_exponential)
#Weibull is the best model

ci <- confint(aft_weibull)             # 95% Wald intervals
cbind(estimate = coef(aft_weibull), ci)
# Exponentiate regression estimates to obtain Time Ratios (TR = exp(beta)) and 95% CIs:
# TR > 1: factor extends survival time by a factor of TR; TR < 1: factor accelerates time to death.
exp(cbind(time_ratio = coef(aft_weibull), ci))
# scale sigma: interval on log(sigma), then exponentiate
se_logs <- sqrt(vcov(aft_weibull)["Log(scale)", "Log(scale)"])
exp(log(aft_weibull$scale) + c(-1, 1) * qnorm(0.975) * se_logs)




# QUESTION 3  Pension Scheme Mortality & Life Table Construction

# Read pension mortality data: contains age x, recorded deaths (D_x), and central exposed to risk (E_x)
mort <- read.csv("mortality.csv")
age  <- mort$Age..x.



## Question 3a Crude central rates m_x = deaths / central exposed to risk


# Compute Crude Central Mortality Rates: m_x = D_x / E_x (deaths per person-year lived at age x)
mx <- cbind(Male   = mort$Male.deaths   / mort$Male.exposed,
            Female = mort$Female.deaths / mort$Female.exposed)
round(cbind(age, mx), 5)

# Plot log(m_x) against age to inspect Gompertz-like exponential increase in force of mortality.
# At age 100, no female deaths were recorded (D_100 = 0), so m_100 = 0 and log(m_100) = -Inf (omitted from plot)
matplot(age, log(mx), type = "b", pch = c(16, 2), lty = 1,
        col = c("blue", "red"), xlab = "Age x (last birthday)",
        ylab = "log(m_x)")
legend("topleft", c("Males", "Females"), pch = c(16, 2), lty = 1,
       col = c("blue", "red"))


## Question 3b q_x under (i) constant force, (ii) UDD; life tables with l_60 = 100000


# Convert central rates m_x to annual initial mortality probabilities q_x:
# (i) Constant Force of Mortality (CF):
#     mu is assumed constant over [x, x+1). Hence m_x = mu and p_x = exp(-mu) = exp(-m_x), giving q_x = 1 - exp(-m_x).
# (ii) Uniform Distribution of Deaths (UDD):
#     Deaths occur uniformly over the year of age [x, x+1): l_(x+t) = l_x - t*d_x.
#     Central exposure relates via E_x = l_x - 0.5*d_x, giving m_x = q_x / (1 - 0.5*q_x) and q_x = m_x / (1 + 0.5*m_x).

q <- cbind(1 - exp(-mx), mx / (1 + mx / 2))
colnames(q) <- c("Male_CF", "Female_CF", "Male_UDD", "Female_UDD")
round(cbind(age, q), 5)
# Construct life tables starting at age 60 with standard initial radix l_60 = 100,000:
# Cumulative survival is generated repeatedly: l_(x+1) = l_x * (1 - q_x)
lx <- 100000 * rbind(1, apply(1 - q, 2, cumprod))   # l_(x+1) = l_x (1 - q_x)
rownames(lx) <- 60:103
round(lx)          # full life tables, ages 60 to 103
round(lx[as.character(seq(60, 100, by = 5)), ])     # 5-year values for the report
