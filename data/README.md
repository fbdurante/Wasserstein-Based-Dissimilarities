# Data

## `jja_europe_subset.RData`

A subsample of the data used in the article, made by `data-raw/make_subset.R`.

| Object | Content |
|---|---|
| `temperature` | data.frame, 65 × (1 + 362): `Year` (1960–2024) and the JJA maximum of 2 m temperature (°C) at the sites `s1, …, s362` |
| `soil` | data.frame, 65 × (1 + 362): `Year` and the JJA mean of volumetric soil water, layer 1, 0–7 cm (m³/m³) |
| `Coord` | data.frame with `Longitude` and `Latitude` (grid-cell centres, degrees) of the 362 sites; row `k` is site `sk` |
| `site_index` | positions of the 362 sites among the 1418 sites of the full data |

**How it was obtained.** The full data are ERA5 monthly fields for June, July and
August of 1960–2024, on a regular 1° grid over Europe (longitude −31.6° to
45.4°, latitude 33.6° to 71.6°), restricted to the 1418 land cells with data
in every month. For every site and year, the JJA maximum of temperature and the
JJA mean of soil moisture were computed. The subsample keeps every site of the
regular 2-degree sub-grid (every second grid cell in longitude and in
latitude): 362 sites, with their complete series.

**Why a subsample.** Thinning the grid, instead of simulating data or sampling
sites at random, keeps the observed values. So the marginal distributions,
the dependence between temperature and soil moisture at each site and the
spatial dependence between sites are those of the full data, with an even
coverage of the whole domain. All 65 seasons are kept because the GEV fits and
the empirical Kendall distributions are estimated from the series at each
site. The dissimilarities of methods 1–3 compare sites in pairs, so their
matrices computed on the subsample are exactly the corresponding entries of
those computed on the full data. Method 4 normalizes by the largest
dissimilarity over all pairs, and the clustering depends on the whole set of
sites, so these results differ from those of the article.

## Source and licence

Generated using Copernicus Climate Change Service information (2026).
ERA5 reanalysis, Copernicus Climate Change Service (C3S) Climate Data Store
(CDS), https://cds.climate.copernicus.eu.
Neither the European Commission nor ECMWF is responsible for any use that may
be made of the Copernicus information or data it contains.
