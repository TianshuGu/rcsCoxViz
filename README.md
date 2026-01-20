# rcsCoxViz

Restricted cubic spline (RCS) visualization for Cox models (rms::cph):  
histogram (% of population) + hazard ratio curve + CI band + P values (overall/non-linear).
## Installation

```r
install.packages("remotes")
remotes::install_github("TianshuGu/rcsCoxViz")

## Example

This is a basic example which shows you how to solve a common problem:

``` r
library(rcsCoxViz)

set.seed(2026)

## ---- 1) Generate demo data ----
n <- 1200

demo <- data.frame(
  time  = rexp(n, rate = 0.12),          # follow-up time
  event = rbinom(n, 1, prob = 0.35),     # event indicator (0/1)

  RC = rgamma(n, shape = 2.5, rate = 3), # exposure 1
  lpa = rgamma(n, shape = 2, rate = 0.05),  # exposure 2 (mg/dL-like)
  Triglyceride = rgamma(n, shape = 2, rate = 1.5), # exposure 3
  ST_LDL = rnorm(n, mean = 2.3, sd = 0.7),         # exposure 4

  Age = rnorm(n, mean = 65, sd = 10),
  SEX_NAME = sample(c("Male", "Female"), n, replace = TRUE),
  KILLIP = sample(1:4, n, replace = TRUE, prob = c(0.6, 0.25, 0.1, 0.05)),
  STEMI = rbinom(n, 1, 0.4),
  ZY_PCI = rbinom(n, 1, 0.55),
  pcsk9i = rbinom(n, 1, 0.08),
  住院用药依折麦布 = rbinom(n, 1, 0.12),
  住院用药有Tatin = rbinom(n, 1, 0.80),
  首页诊断合并脑血管疾病 = rbinom(n, 1, 0.18),
  首页诊断合并糖尿病 = rbinom(n, 1, 0.30),
  首页诊断合并高血压 = rbinom(n, 1, 0.55),
  首页诊断合并房颤 = rbinom(n, 1, 0.15)
)

# make sure LDL-C is positive
demo$ST_LDL <- pmax(demo$ST_LDL, 0.2)

## ---- 2) Define exposures and covariates ----
xs <- c("RC", "lpa", "Triglyceride", "ST_LDL")

covars <- c(
  "Age","SEX_NAME","KILLIP","STEMI",
  "首页诊断合并脑血管疾病","首页诊断合并糖尿病","首页诊断合并高血压","首页诊断合并房颤",
  "ZY_PCI","住院用药依折麦布","住院用药有Tatin","pcsk9i"
)

## ---- 3) Plot (single exposure) ----
p1 <- rcs_plot_grid(
  data  = demo,
  time  = "time",
  event = "event",
  xs    = c("RC"),
  covars = covars,
  knots = 3,
  ylab  = "Hazard ratio",
  hr_ylim = c(0, 2),
  pct_max = 20,
  breaks = 30,
  ncol = 1,
  xlim_map = list(RC = c(0, 2.5))
)
p1

## ---- 4) Plot (multiple exposures) ----
p2 <- rcs_plot_grid(
  data  = demo,
  time  = "time",
  event = "event",
  xs    = xs,
  covars = covars,
  knots = 3,
  xlab_map = c(
    RC = "RC",
    lpa = "Lp(a) (mg/dL)",
    Triglyceride = "Triglyceride",
    ST_LDL = "LDL-C"
  ),
  ylab = "Hazard ratio",
  hr_ylim = c(0, 2),
  pct_max = 20,
  breaks = 30,
  ncol = 2
)
p2
ggplot2::ggsave("demo_rcs.png", p1, width = 6.5, height = 5, dpi = 300)
![](demo_rcs.png)
```

