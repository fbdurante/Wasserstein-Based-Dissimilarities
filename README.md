# Wasserstein-Based Dissimilarities

R code and data for the article

> A. Benevento, R. Castrovilli, F. Durante, D. Gallo, G. Salvadori (2026).
> **Clustering climatological data using the Wasserstein distance: from univariate to compound events.**
> *Journal of Big Data*. https://doi.org/10.1186/s40537-026-01558-7

The framework clusters climatological time series with dissimilarities based on
the Wasserstein distance. Four notions of similarity are considered: marginal
distributions, copulas (dependence between attributes), pairwise
comonotonicity and multivariate comonotonicity. They are applied to JJA maximum
temperature and JJA mean soil moisture (ERA5, Europe, 1960–2024). Sites are
grouped by hierarchical clustering with prototypes (minimax linkage,
`protoclust`), with the dendrogram cut at the 0.99 quantile of the merge
heights.

![Overview of the four Wasserstein-based dissimilarities on two sites](img/overview.png)

*The four dissimilarities computed on two sites of the data (made by
`analysis/0_overview.Rmd`). In every panel the dissimilarity is the
2-Wasserstein distance between two distribution functions, i.e. the size of
the shaded horizontal gap between the curves.*

## Data in this repository

To keep the repository small and fast to run, it contains a **subsample of the
data used in the paper**: 362 of the 1418 sites (every site of a regular
2-degree sub-grid), each with its complete 65-season series of both
attributes, in `data/jja_europe_subset.RData` (about 180 KB). The values are the
original ones, so the marginal distributions, the dependence between the two
attributes at each site and the spatial dependence between sites are those of
the full data. The clusters and figures obtained here are therefore coarser
than, and different from, those of the article. See `data/README.md`.

## Repository structure

```
R/
  wass_functions.R   Wasserstein-based dissimilarity functions
  utils.R            data loading, clustering and plotting helpers
analysis/            0_overview.Rmd (overview figure) and one R Markdown file per method
data/                jja_europe_subset.RData: the dataset (362 sites x 65 seasons)
data-raw/            make_subset.R: builds the dataset from the original ERA5 rasters
img/                 overview figure shown above
```

The folders `results/` (dissimilarity matrices) and `figures/` (PDF figures)
are created when the scripts are run.

## Methods, scripts and figures

| Method | Paper section / equations | Script | Matrix | Figures (paper numbering) |
|---|---|---|---|---|
| 1a. Marginal distribution, temperature (GEV) | Marginal distribution dissimilarity, Eqs. (2)–(3) | `1a_marginal_temperature.Rmd` | `Delta.1a` | 1, 2 |
| 1b. Marginal distribution, soil moisture (empirical) | Eq. (2), nonparametric | `1b_marginal_soil.Rmd` | `Delta.1b` | 3, S1 |
| 2. Copula (empirical Kendall distribution) | Copula-based dissimilarity, Eqs. (4)–(6) | `2_copula.Rmd` | `Delta.2b` | 4, 5 |
| 3a. Pairwise comonotonicity, temperature | Pairwise comonotonicity, Eqs. (7), (15) | `3a_comonotonicity_temperature.Rmd` | `Delta.3a` | 6, 7 |
| 3a, nonparametric variant (not in the paper) | Eqs. (7)–(8), empirical Kendall distribution | `3a_comonotonicity_temperature.Rmd` | `Delta.3a.emp` | S4, S5 |
| 3b. Pairwise comonotonicity, soil moisture | Eqs. (7), (15) | `3b_comonotonicity_soil.Rmd` | `Delta.3b` | 8, 9 |
| 3b, nonparametric variant (not in the paper) | Eqs. (7)–(8), empirical Kendall distribution | `3b_comonotonicity_soil.Rmd` | `Delta.3b.emp` | S2, S3 |
| 4. Multivariate comonotonicity (normalized, max aggregation) | Multivariate comonotonicity, Eq. (20), corrected below | `4_multivariate_comonotonicity.Rmd` | `Delta.4` from `Delta.3a`, `Delta.3b` | 10, 11 |
| 4, nonparametric variant (not in the paper) | as above, with the empirical Kendall distributions | `4_multivariate_comonotonicity.Rmd` | `Delta.4.emp` from `Delta.3a.emp`, `Delta.3b.emp` | S6, S7 |

All distances use p = 2. Figures S1–S7 are additional figures, not in the paper.

## Methodological note: the dissimilarity of method 4 (Eqs. 20–22)

**As printed in the article.** Eqs. (20)–(22), the text of the results section
and the caption of Fig. 10 define the multivariate-comonotonicity dissimilarity
as an aggregation of **marginal** Wasserstein distances (Eq. 2):

```math
\delta_{\ell\ell'} = \max_{i=1,\dots,q} \, d_{\mathcal W_p}\big(X_i(s_\ell),\, X_i(s_{\ell'})\big).
```

This formula is not accurate. It depends only on the marginal laws of
$`X_i(s_\ell)`$ and $`X_i(s_{\ell'})`$, never on their joint law, so it cannot
detect comonotonicity. For example, two sites whose attributes have the same
distributions but evolve independently in time get $`\delta_{\ell\ell'} = 0`$.

**Correct definition.** Method 4 aggregates, over the attributes, the
pairwise-comonotonicity dissimilarities of method 3 (Eqs. 7–8). For each
attribute $`i`$, the copula $`C^{(i)}_{\ell\ell'}`$ of
$`\big(X_i(s_\ell), X_i(s_{\ell'})\big)`$ is compared with the comonotonicity
copula $`M`$ through their Kendall distribution functions, with
$`K_M(u) = u`$:

```math
\delta^{(i)}_{\ell\ell'} = d_{\mathcal W_p}\big(K_M,\, K_{C^{(i)}_{\ell\ell'}}\big)
= \Big( \int_0^1 \big| u - K_{C^{(i)}_{\ell\ell'}}(u) \big|^p \, du \Big)^{1/p}.
```

Before aggregation, each attribute's dissimilarities are **normalized** by their
largest value over all pairs of sites. Otherwise, an attribute whose
dissimilarities are larger in magnitude would dominate the maximum only because
of its scale:

```math
\delta_{\ell\ell'} = \max_{i=1,\dots,q} \frac{\delta^{(i)}_{\ell\ell'}}{c_i},
\qquad
c_i = \max_{k,k'} \delta^{(i)}_{kk'} .
```

Each normalized dissimilarity lies in $`[0,1]`$. Eqs. (21) and (22) are
corrected in the same way, with the mean and the minimum of the normalized
$`\delta^{(i)}_{\ell\ell'}/c_i`$ in place of the maximum.

**Why this is the right quantity** (continuous margins):

- $`\delta^{(i)}_{\ell\ell'} = 0`$ if and only if $`C^{(i)}_{\ell\ell'} = M`$.
  If $`K_C = K_M`$, then $`C(U,V)`$ is uniform on $`[0,1]`$. So Kendall's
  tau is $`\tau_C = 4\,\mathbb E[C(U,V)] - 1 = 1`$, which holds only for
  $`C = M`$. Dividing by $`c_i > 0`$ does not change this.
- Hence $`\delta_{\ell\ell'} = 0`$ if and only if every attribute is comonotone
  across the two sites: $`X_i(s_{\ell'}) = f_i\big(X_i(s_\ell)\big)`$ with
  $`f_i`$ strictly increasing. Copulas are invariant under strictly increasing
  transformations, so the two vectors then also share the same copula. This is
  the notion of multivariate comonotonicity stated in the Introduction of the
  article.
- With the maximum, two sites are close only if *all* their attributes are
  close to comonotone: a conservative (worst-case) similarity, as intended in
  the article.

**Extreme-Value case.** When the copulas are EV, Eq. (15) with $`p = 2`$ gives
$`\delta^{(i)}_{\ell\ell'} = \sqrt{2/27}\,\big(1 - \tau^{(i)}_{\ell\ell'}\big)`$,
where $`\tau^{(i)}_{\ell\ell'}`$ is Kendall's tau between $`X_i(s_\ell)`$ and
$`X_i(s_{\ell'})`$. The constant cancels in the normalization, so

```math
\delta_{\ell\ell'} = \max_{i} \frac{1 - \tau^{(i)}_{\ell\ell'}}{1 - \min_{k,k'} \tau^{(i)}_{kk'}} .
```

**Power $`p`$.** Eq. (7) defines $`\delta^{(i)}_{\ell\ell'}`$ as
$`d^{\,p}_{\mathcal W_p}`$, while the code uses $`d_{\mathcal W_p}`$. With the
normalization by the maximum, the first convention gives exactly the $`p`$-th
power of the second, because $`(d/c)^p = d^p / \max d^p`$. So for the max and
min aggregations both rank the pairs of sites in the same order. For the mean
(Eq. 21) they differ.

**In the code** (`R/wass_functions.R`, `analysis/4_multivariate_comonotonicity.Rmd`):

```r
# each matrix is divided by its maximum inside Wass.Multi.Cop
Delta.4     <- Wass.Multi.Cop(Delta.3a,     Delta.3b,     type = "max")  # EV copulas, Eq. (15)
Delta.4.emp <- Wass.Multi.Cop(Delta.3a.emp, Delta.3b.emp, type = "max")  # empirical Kendall distributions
```

and not `pmax(Delta.1a, Delta.1b)`, which is what Eq. (20) as printed would give.

## Requirements

R (≥ 4.1) and the packages

```r
install.packages(c("sf", "ggplot2", "dplyr", "tidyr", "viridis", "gridExtra",
                   "FNN", "rnaturalearth", "rnaturalearthdata", "protoclust",
                   "evir", "copula", "patchwork", "rmarkdown"))
```

`terra` is needed only to rebuild the dataset from the original rasters
(`data-raw/make_subset.R`), and `transport` only for the function `Wass.Emp`.

## Usage

Knit the files in `analysis/`, for example from the repository root:

```r
for (f in list.files("analysis", pattern = "\\.Rmd$", full.names = TRUE))
  rmarkdown::render(f)
```

Every script runs in well under a minute. The `setup` chunk of every script
sets the repository root as the working directory, so the paths (`data/`,
`results/`, `R/`) also work when the chunks are run one by one in RStudio.

The first time a script is knitted it computes its dissimilarity matrices and
saves them in `results/`. Later runs load them. To compute them again, knit
with `params = list(recompute = TRUE)`:

```r
rmarkdown::render("analysis/2_copula.Rmd", params = list(recompute = TRUE))
```

Script 4 uses the matrices of scripts 3a and 3b. It loads them from `results/`,
or computes them if they are missing.

**Full data.** The original data (1418 sites) are not included. With the two
original ERA5 rasters, `read_temperature("monthly_max_raster.tif")` and
`read_soil("monthly_mean_raster.tif")` (in `R/utils.R`) return the full
seasonal series in the same format as the shipped dataset. Call these in place
of `read_temperature()` and `read_soil()` in the scripts.

## Functions (`R/wass_functions.R`)

| Function | Dissimilarity |
|---|---|
| `Wass.GEV`, `Wass.GEV.precomputed`, `Wass.GEV.precomputed.sum` | Wasserstein distance between fitted GEV margins |
| `Wass.Emp` | empirical Wasserstein distance between two samples |
| `Wass.Kendall.EV`, `Wass.Kendall.EV.fast` | distance between EV copulas through Kendall's tau |
| `Kendall.inv.approx`, `Wass.Kendall.Emp` | distance between empirical Kendall distributions (method 2) |
| `Wass.M.EV`, `Wass.M.EV.tau`, `Wass.M.EV.matrix` | distance from the comonotonicity copula, EV case (one pair / all pairs) |
| `Wass.M.Emp`, `Wass.M.Emp.fast` | distance from the comonotonicity copula (empirical, on a grid) |
| `Wass.M.Emp.exact`, `Wass.M.Emp.matrix`, `Kendall.pseudo.obs` | same distance computed exactly from the Kendall pseudo-observations (one pair / all pairs) |
| `Wass.Multi.Cop` | multivariate comonotonicity: normalizes each matrix by its maximum, then max / mean / min aggregation |

## Data source

The data come from the ERA5 reanalysis of the Copernicus Climate Change Service
(https://cds.climate.copernicus.eu). See `data/README.md`.

## Citation

```bibtex
@article{Benevento2026Wasserstein,
  author  = {Benevento, Alessia and Castrovilli, Regina and Durante, Fabrizio and
             Gallo, Daniela and Salvadori, Gianfausto},
  title   = {Clustering climatological data using the {W}asserstein distance:
             from univariate to compound events},
  journal = {Journal of Big Data},
  year    = {2026},
  doi     = {10.1186/s40537-026-01558-7}
}
```

## Contact

- Alessia Benevento — alessia.benevento@unisalento.it
- Fabrizio Durante — fabrizio.durante@unisalento.it
