# Weibull Random Variate Generation in R: Inverse CDF vs. Accept-Reject

An R script comparing **Inverse CDF sampling** (`weibull_icdf`) and **Accept-Reject sampling** (`rweibull_ar`) for generating random variates from a Weibull distribution, complete with density overlays and sample vs. theoretical moment comparisons.

## Overview

For a Weibull distribution with shape parameter $k > 0$ and scale parameter $\lambda > 0$, the probability density function and cumulative distribution function are:

$$f(x; k, \lambda) = \frac{k}{\lambda}\left(\frac{x}{\lambda}\right)^{k-1}\exp\!\left(-\left(\frac{x}{\lambda}\right)^k\right), \quad x \ge 0$$

$$F(x; k, \lambda) = 1 - \exp\!\left(-\left(\frac{x}{\lambda}\right)^k\right), \quad x \ge 0$$

### 1. Inverse CDF Method (`weibull_icdf`)
Given $U \sim \mathrm{Uniform}(0, 1)$, inverting $F(x) = U$ yields:

$$x = F^{-1}(u) = \lambda \left(-\ln(1 - u)\right)^{1/k}$$

The script generates $n = 10^6$ draws (defaulting to $k = 2$, $\lambda = 1.5$), plots a density histogram against `dweibull()`, and compares sample mean and variance to theoretical moments:

$$\mathbb{E}[X] = \lambda\,\Gamma\!\left(1 + \frac{1}{k}\right), \qquad \mathrm{Var}(X) = \lambda^2 \left[\Gamma\!\left(1 + \frac{2}{k}\right) - \left(\Gamma\!\left(1 + \frac{1}{k}\right)\right)^2\right]$$

### 2. Accept-Reject Method (`rweibull_ar`)
Using a truncated uniform proposal $Y \sim \mathrm{Uniform}(0, b)$ where $b = \lambda(-\ln(1 - 0.999))^{1/k}$ and bounding envelope $f_{\max} = f(x_0; k, \lambda)$ evaluated at the mode $x_0 = \lambda\left(\frac{k-1}{k}\right)^{1/k}$ (for $k > 1$), candidate draws are accepted when $U \le f(Y) / f_{\max}$.

With `set.seed(42)`, $n = 10^6$, $k = 2$, and $\lambda = 1.5$, the script plots the resulting density histogram with `dweibull()` and prints side-by-side comparisons of the sample mean and sample variance across both methods and theory.

## Repository Structure

```text
.
├── PRNG.R      # Inverse CDF & Accept-Reject implementations, plots, and moment checks
└── README.md   # Project documentation
```

## Requirements & Usage

* **Language:** R (base R only).

Run the simulation script in R:

```r
source("weibull_simulation.R")
```

## Notes & Edge Cases
* **Input validation in `weibull_icdf`:** Invalid `n`, `k`, or `lambda` currently triggers `return` without arguments (`NULL`) rather than stopping with an informative error message.
* **Mode & proposal bound in `rweibull_ar`:** The mode formula $x_0 = \lambda((k-1)/k)^{1/k}$ assumes $k > 1$, and capping the proposal support at the 99.9th percentile ($b$) truncates the extreme upper tail slightly.
* **Printout typo:** The final `cat()` comparison block labels the second printed value in the first line as `A-R Sample Variance` while passing `sample_mean_ar`.
