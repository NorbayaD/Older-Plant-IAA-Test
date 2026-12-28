IAA dose pilot 1: one-year-old *Pinus taeda*
================
Norbaya Jameela Durr
December 28, 2026

How much indole-3-acetic acid (IAA sodium salt) does one-year-old
loblolly pine tolerate for 7 days after a single soil drench? Plants
were treated on December 17, 2026 and harvested on December 24, 2026,
with three plants per treatment.

## Solutions

Each solution is a 1:10 dilution of the one above it, and each plant
received 100 mL.

``` r
mw_iaa_na <- 197.17   # g/mol, IAA sodium salt (Sigma I5148)
dose_ml   <- 100      # mL poured on each plant

molarity    <- function(mass_g, volume_ml, mw = mw_iaa_na) mass_g / mw / (volume_ml / 1000)
dilute      <- function(stock_M, stock_ml, water_ml) stock_M * stock_ml / (stock_ml + water_ml)
mg_per_dose <- function(conc_M) conc_M * dose_ml / 1000 * mw_iaa_na * 1000

stock  <- molarity(0.197, 100)      # 0.197 g in 100 mL
high   <- dilute(stock, 40, 360)
medium <- dilute(high, 40, 360)
low    <- dilute(medium, 35, 315)

doses <- data.frame(Treatment = c("High", "Medium", "Low", "Control"),
                    M = c(high, medium, low, 0))
doses$mg <- mg_per_dose(doses$M)
kable(transform(doses, M = signif(M, 3), mg = signif(mg, 3)),
      col.names = c("Treatment", "IAA (M)", "IAA salt applied per plant (mg)"))
```

| Treatment |  IAA (M) | IAA salt applied per plant (mg) |
|:----------|---------:|--------------------------------:|
| High      | 9.99e-04 |                          19.700 |
| Medium    | 9.99e-05 |                           1.970 |
| Low       | 1.00e-05 |                           0.197 |
| Control   | 0.00e+00 |                           0.000 |

## Data

Needle readings are averaged first, because the plant is the replicate.
Lengths were read in inches and are converted to cm.

``` r
d <- read.csv("data/iaa_pilot1.csv",
              colClasses = c(fvfm_day0 = "character", fvfm_day7 = "character"))
d$treatment <- factor(d$treatment, levels = c("control", "low", "medium", "high"))

needle_mean <- function(x) sapply(strsplit(x, ";"), function(v) mean(as.numeric(v)))
d$fvfm_day0 <- needle_mean(d$fvfm_day0)
d$fvfm_day7 <- needle_mean(d$fvfm_day7)

d$shoot_day0_cm <- d$shoot_day0_in * 2.54
d$shoot_day7_cm <- d$shoot_day7_in * 2.54
d$root_day7_cm  <- d$root_day7_in * 2.54

d$fvfm_change     <- d$fvfm_day7 - d$fvfm_day0
d$shoot_change_cm <- d$shoot_day7_cm - d$shoot_day0_cm
d$curl_change     <- d$curls_day7 - d$curls_day0
```

## Group means

Mean, with standard deviation in parentheses (n = 3 plants).

``` r
mean_sd <- function(x) sprintf("%.2f (%.2f)", mean(x), sd(x))
measures <- c("fvfm_day0", "fvfm_day7", "shoot_day0_cm", "shoot_day7_cm", "root_day7_cm")
summary_table <- aggregate(d[measures], by = list(Treatment = d$treatment), FUN = mean_sd)
kable(summary_table,
      col.names = c("Treatment", "Fv/Fm day 0", "Fv/Fm day 7", "Shoot day 0 (cm)",
                    "Shoot day 7 (cm)", "Root day 7 (cm)"))
```

| Treatment | Fv/Fm day 0 | Fv/Fm day 7 | Shoot day 0 (cm) | Shoot day 7 (cm) | Root day 7 (cm) |
|:---|:---|:---|:---|:---|:---|
| control | 0.78 (0.02) | 0.74 (0.03) | 18.63 (2.64) | 17.78 (2.20) | 27.94 (2.54) |
| low | 0.77 (0.02) | 0.75 (0.03) | 16.81 (4.69) | 15.41 (4.37) | 26.08 (8.67) |
| medium | 0.77 (0.02) | 0.80 (0.03) | 18.20 (3.88) | 17.27 (2.02) | 27.52 (3.20) |
| high | 0.76 (0.04) | 0.65 (0.25) | 15.71 (2.87) | 14.82 (3.20) | 19.05 (5.32) |

## Figure

Each line is one plant, from day 0 to day 7. For root length, points are
plants and bars are group means.

``` r
cols   <- c("#666666", "#7fb3d5", "#2e86c1", "#1b4f72")
xlabs  <- expression(Control, 10^-5 ~ M, 10^-4 ~ M, 10^-3 ~ M)
g      <- as.integer(d$treatment)

paired_plot <- function(y0, y7, title) {
  plot(NA, xlim = c(0.5, 4.5), ylim = range(y0, y7), xaxt = "n", xlab = "", ylab = "",
       main = title, bty = "l", las = 1)
  axis(1, at = 1:4, labels = xlabs)
  segments(g - 0.18, y0, g + 0.18, y7, col = cols[g], lwd = 2)
  points(c(g - 0.18, g + 0.18), c(y0, y7), col = cols[c(g, g)], pch = 16)
}

par(mfrow = c(2, 2), mar = c(3, 4, 3, 1))
paired_plot(d$fvfm_day0, d$fvfm_day7, "Fv/Fm")
paired_plot(d$shoot_day0_cm, d$shoot_day7_cm, "Shoot height (cm)")
paired_plot(d$curls_day0, d$curls_day7, "Curled needles")

offset <- ave(d$plant, d$treatment, FUN = seq_along) - 2
plot(g + 0.1 * offset, d$root_day7_cm, col = cols[g], pch = 16, cex = 1.2, xaxt = "n",
     xlim = c(0.5, 4.5), ylim = c(0, max(d$root_day7_cm)), xlab = "", ylab = "",
     main = "Root length, day 7 (cm)", bty = "l", las = 1)
axis(1, at = 1:4, labels = xlabs)
root_means <- tapply(d$root_day7_cm, d$treatment, mean)
segments(1:4 - 0.25, root_means, 1:4 + 0.25, root_means, col = cols, lwd = 3)
```

![](OlderPlantsIAA2026_files/figure-gfm/figure-1.png)<!-- -->

## Tests

Fv/Fm and shoot height are tested as change from day 0. Roots could only
be measured at harvest, so they are compared on day 7. The permutation
test shuffles plants among treatments and does not assume normal data.

``` r
outcomes <- c("Fv/Fm change" = "fvfm_change",
              "Shoot height change (cm)" = "shoot_change_cm",
              "Root length, day 7 (cm)" = "root_day7_cm")

f_stat <- function(y, group) {
  n <- tabulate(group)
  between <- sum(rowsum(y, group)^2 / n) - sum(y)^2 / length(y)
  within  <- sum((y - mean(y))^2) - between
  (between / (length(n) - 1)) / (within / (length(y) - length(n)))
}

permutation_p <- function(y, group, n_perm = 20000) {
  observed <- f_stat(y, group)
  shuffled <- replicate(n_perm, f_stat(y, sample(group)))
  (sum(shuffled >= observed - 1e-9) + 1) / (n_perm + 1)
}

set.seed(1)
overall <- data.frame(
  Outcome = names(outcomes),
  anova = sapply(outcomes, function(o) anova(lm(d[[o]] ~ d$treatment))[1, "Pr(>F)"]),
  permutation = sapply(outcomes, function(o) permutation_p(d[[o]], as.integer(d$treatment)))
)
kable(overall, digits = 2, row.names = FALSE,
      col.names = c("Outcome", "ANOVA p", "Permutation p"))
```

| Outcome                  | ANOVA p | Permutation p |
|:-------------------------|--------:|--------------:|
| Fv/Fm change             |    0.52 |          0.66 |
| Shoot height change (cm) |    0.95 |          0.97 |
| Root length, day 7 (cm)  |    0.24 |          0.25 |

Each dose compared with the control (Dunnett, 95% confidence intervals):

``` r
dunnett <- do.call(rbind, lapply(names(outcomes), function(label) {
  fit <- glht(aov(reformulate("treatment", outcomes[[label]]), data = d),
              linfct = mcp(treatment = "Dunnett"))
  ci <- confint(fit)$confint
  data.frame(Outcome = label, Comparison = rownames(ci), ci,
             p = as.numeric(summary(fit)$test$pvalues), row.names = NULL)
}))
kable(dunnett, digits = 2,
      col.names = c("Outcome", "Comparison", "Difference", "CI low", "CI high", "p"))
```

| Outcome                  | Comparison       | Difference | CI low | CI high |    p |
|:-------------------------|:-----------------|-----------:|-------:|--------:|-----:|
| Fv/Fm change             | low - control    |       0.02 |  -0.24 |    0.28 | 0.99 |
| Fv/Fm change             | medium - control |       0.06 |  -0.19 |    0.32 | 0.83 |
| Fv/Fm change             | high - control   |      -0.07 |  -0.33 |    0.18 | 0.75 |
| Shoot height change (cm) | low - control    |      -0.55 |  -3.76 |    2.66 | 0.93 |
| Shoot height change (cm) | medium - control |      -0.08 |  -3.30 |    3.13 | 1.00 |
| Shoot height change (cm) | high - control   |      -0.04 |  -3.25 |    3.17 | 1.00 |
| Root length, day 7 (cm)  | low - control    |      -1.86 | -14.75 |   11.02 | 0.95 |
| Root length, day 7 (cm)  | medium - control |      -0.42 | -13.31 |   12.46 | 1.00 |
| Root length, day 7 (cm)  | high - control   |      -8.89 | -21.78 |    4.00 | 0.19 |

Did curling increase more often in treated plants?

``` r
treated   <- factor(d$treatment != "control", c(TRUE, FALSE), c("Treated", "Control"))
increased <- factor(d$curl_change > 0, c(TRUE, FALSE), c("Increased", "Did not increase"))
curl_table <- table(treated, increased)
kable(curl_table)
```

|         | Increased | Did not increase |
|:--------|----------:|-----------------:|
| Treated |         5 |                4 |
| Control |         0 |                3 |

``` r
curl_p <- fisher.test(curl_table)$p.value
```

Fisher’s exact test: p = 0.20.

## What this can and can’t show

- No measure clearly differed between treatments. With three plants per
  group, only very large effects could be detected.
- Plant 8 (high) fell from 0.72 to 0.36 in Fv/Fm, but it was already the
  weakest plant before treatment.
- On day 7, 10 of the 12 plants have an Fv/Fm reading from only one
  needle.
- Shoot height was not measured from the same point both times, so it
  should not be interpreted.
- Some solution drained through dry pots, so the dose reaching the roots
  is uncertain.

## Data notes

- One day 0 Fv/Fm reading for plant 11 was typed as 0.93 and corrected
  to 0.83.
- Day 7 curl counts left blank in the notes mean no curling was seen, so
  they are entered as 0.  

\#testing to view updates

``` r
sessionInfo()
```

    ## R version 4.5.2 (2025-10-31 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26300)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=English_United States.utf8 
    ## [2] LC_CTYPE=English_United States.utf8   
    ## [3] LC_MONETARY=English_United States.utf8
    ## [4] LC_NUMERIC=C                          
    ## [5] LC_TIME=English_United States.utf8    
    ## 
    ## time zone: America/Los_Angeles
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] multcomp_1.4-31 TH.data_1.1-5   MASS_7.3-65     survival_3.8-3 
    ## [5] mvtnorm_1.4-2   knitr_1.51     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] digest_0.6.39     codetools_0.2-20  fastmap_1.2.0     xfun_0.56        
    ##  [5] Matrix_1.7-4      lattice_0.22-7    splines_4.5.2     zoo_1.9-0        
    ##  [9] htmltools_0.5.9   rmarkdown_2.31    cli_3.6.5         sandwich_3.1-3   
    ## [13] grid_4.5.2        compiler_4.5.2    rstudioapi_0.19.0 tools_4.5.2      
    ## [17] evaluate_1.0.5    yaml_2.3.12       otel_0.2.0        rlang_1.1.7
