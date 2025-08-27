
<!-- README.md is generated from README.Rmd. Please edit that file -->

# Bayesiantvpvars

# 1. Overview

This repository provides two complementary estimators for **time‑varying
parameter VARs with stochastic volatility (TVP‑VAR‑SV)**:

- **`obtvpvar()`** — a convenient wrapper of *Primiceri (2005)*’s TVP‑SV
  model via the CRAN package **bvarsv**.  
- **`mixtvpvar_fit()`** — a **mixture‑innovation TVP‑VAR‑SV** following
  *Koop, Leon‑González & Strachan (2009)* (KLS), which nests
  constant‑parameter VARs, homoskedastic TVP‑VARs, Primiceri‑style
  TVP‑SV, and data‑driven change‑point behavior.

A robust pre‑processor, **`prepare_from_df()`**, converts tidy data into
a regular index (weekly/monthly/quarterly/annual) and produces the
`(Y, yearlab)` inputs required by the samplers.

> Core references: Koop–Leon‑González–Strachan (2009); Primiceri (2005);
> Kim–Shephard–Chib (1998); Durbin–Koopman (2002); Cogley–Sargent
> (2005).

# 2. Installation

`r # install.packages(c("bvarsv","ggplot2","dplyr","tidyr","lubridate","zoo","xts","tibble","scales","Matrix")) # devtools::install_github("your-org/your-repo")  # after you push this package`

# 3. Econometric background

## 3.1 Model class

A K‑variable VAR(p) with time‑varying parameters is written in
state‑space form

$$\begin{aligned}
y_t &= Z_t \alpha_t + \varepsilon_t,\quad \varepsilon_t \sim \mathcal{N}(0, H_t),\\
\alpha_t &= \alpha_{t-1} + \eta_t,\quad \eta_t \sim \mathcal{N}(0, Q_t),
\end{aligned}$$

where $$\alpha_t$$ stacks the time‑varying regression coefficients.
Following *Primiceri (2005)*, the reduced‑form covariance is factorized
as

$$H_t = A_t^{-1} S_t S_t' A_t^{-1\,'},$$

with $$A_t$$ **lower‑triangular** (recursive identification) and $$S_t$$
diagonal (log‑volatilities follow random walks).

### Mixture‑innovation extension (KLS, 2009)

*Koop–Leon‑González–Strachan (2009)* allow the **evolution variances**
to switch on/off via Bernoulli indicators
$$K_{1t},K_{2t},K_{3t}\in\{0,1\}$$ governing, respectively, the drift of
coefficients, shock volatilities and contemporaneous relations. This
lets the data decide whether changes are **gradual** or **abrupt** while
keeping the parameterization tight.

## 3.2 Priors and computation

- **Priors:** diffuse Normal–Inverse‑Wishart components for state
  innovations and shock covariances; training‑sample initialization of
  hyperparameters (e.g., $$\tau\approx 40$$).  
- **SV:** log‑$$\chi^2$$ innovations are handled via the **KSC**
  7‑component normal mixture (*Kim–Shephard–Chib, 1998*).  
- **State simulation:** **Carter–Kohn** simulation smoother implemented
  following **Durbin–Koopman (2002)** ideas for efficient draws from
  $$p(\alpha_{1:T}\mid \cdot)$$.  
- **Identification:** Lower‑triangular $$A_t$$ yields a recursive
  (Cholesky‑style) contemporaneous impact matrix. Alternative
  identification schemes are possible but not implemented here.

# 4. Package functions

## 4.1 `prepare_from_df(df, y_cols, date_col, freq="auto", ...)`

Converts a tidy data frame into $$(Y, yearlab)$$ with a regular index;
supports weekly, monthly, quarterly and annual frequencies and several
within‑period aggregations.

## 4.2 `obtvpvar(Y, p=2, tau=40, ...)` (Primiceri baseline)

Fits a Primiceri‑style TVP‑SV model via **bvarsv**; returns an object
compatible with `bvarsv::impulse.responses` for **IRFs** and FEVD
helpers.

## 4.3 `mixtvpvar_fit(Y, yearlab, plag=2, tau=40, ...)` (KLS mixture‑innovation)

Runs the full KLS sampler and stores posterior draws and convenient
summaries (medians of $$B_t, a_t, h_t$$; time‑stamped **IRFs**;
**FEVDs** and SV paths).

# 5. Usage examples

## 5.1 Data preparation

`r # prep <- prepare_from_df(mydata,                         # y_cols = c("Inflation","Unemployment","Interest"),                         # date_col = "Date",                         # freq = "monthly", agg = "last", complete = TRUE) # Y <- prep$Y; yearlab <- prep$yearlab`

## 5.2 Primiceri TVP‑SV (baseline)

`r # fit_p <- obtvpvar(Y, p = 2, tau = 40, nrep = 20000, nburn = 5000, thinfac = 10) # irf_p <- bvarsv::impulse.responses(fit_p, impulse.variable = 3, response.variable = 1,                                    # t = dim(fit_p$H.postmean)[3], nhor = 20, scenario = 3)`

## 5.3 Mixture‑innovation TVP‑SV (KLS)

\`\`\`r \# fit_kls \<- mixtvpvar_fit(Y, yearlab, plag = 2, tau = 40,
nrep = 15000, nburn = 5000, nthin = 5)

# IRFs at selected dates (automatic quantiles if not supplied)

# fevd_method can be “cholesky” (recursive) or “generalized”

# See your helper wrappers run_kls()/xbtvpvar() for end-to-end workflows.\`\`\`

# 6. Interpretation: IRFs, FEVD and SV

- **IRFs:** Compute responses conditional on parameters at date $$t$$
  (time‑varying impulse responses).  
- **FEVD:** Decompose the $$h$$‑step forecast error variance of a
  response into contributions from orthogonal shocks (recursive) or
  generalized shocks.  
- **SV paths:** Plot the time path of
  $$\operatorname{sd}(u_{jt}) = \exp\{0.5\, h_{jt}\}$$ to assess
  changing volatility (policy‑shock variance is often of special
  interest).

# 7. Practical guidance

- Start with **p = 2** and a training window **$$\tau \approx 40$$** if
  you have $$T \gtrsim 150$$ observations.  
- Check stability of IRFs across priors and lag lengths.  
- For weak identification or small samples, prefer the Primiceri
  baseline before enabling mixture innovations.

# 8. References

- **Koop, G., Leon‑González, R., & Strachan, R. (2009).** *On the
  evolution of the monetary policy transmission mechanism*, JEDC 33(4),
  997–1017.
- **Primiceri, G. (2005).** *Time‑Varying Structural VARs and Monetary
  Policy*, Review of Economic Studies 72(3), 821–852.
- **Kim, S., Shephard, N., & Chib, S. (1998).** *Stochastic volatility:
  likelihood inference and comparison with ARCH models*, Review of
  Economic Studies 65, 361–393.
- **Durbin, J., & Koopman, S. (2002).** *A simple and efficient
  simulation smoother for state space time series analysis*, Biometrika
  89(3), 603–615.
- **Cogley, T., & Sargent, T. (2005).** *Drifts and Volatilities:
  Monetary Policies and Outcomes in the Post‑WWII U.S.*, Review of
  Economic Dynamics 8(2), 262–302.

# 9. Reproducibility

- Set a fixed RNG `seed` in all examples.
- Keep track of R and package versions (`sessionInfo()`).
