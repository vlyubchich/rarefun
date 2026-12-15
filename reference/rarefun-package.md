# rarefun: Functions for Rare Events Analysis

Functions for detecting and analyzing rare events in environmental and
ecological data. Implements isolation forest (Liu et al., 2008,
[doi:10.1109/ICDM.2008.17](https://doi.org/10.1109/ICDM.2008.17) ) and
density-based clustering for anomaly detection in time series residuals
after removing trends with LOESS (locally estimated scatterplot
smoothing) or trends and seasonality with STL (seasonal-trend
decomposition using LOESS). Detects marine heatwaves and cold spells
following Hobday et al. (2016)
[doi:10.1016/j.pocean.2015.12.014](https://doi.org/10.1016/j.pocean.2015.12.014)
. Tests associations between rare events with the Matthews correlation
coefficient and bootstrap inference for time series. Provides
goodness-of-fit measures for quantile regression (Haupt et al., 2011,
[doi:10.1080/02664763.2011.573542](https://doi.org/10.1080/02664763.2011.573542)
) with permutation tests, partial dependence for quantile regression and
quantile random forests, knee-point detection via the Kneedle algorithm
(Satopaa et al., 2011,
[doi:10.1109/ICDCSW.2011.20](https://doi.org/10.1109/ICDCSW.2011.20) ),
and spatial point matching.

## See also

Useful links:

- <https://github.com/vlyubchich/rarefun>

- <https://vlyubchich.github.io/rarefun/>

- Report bugs at <https://github.com/vlyubchich/rarefun/issues>

## Author

**Maintainer**: Vyacheslav Lyubchich <lyubchich@umces.edu>
([ORCID](https://orcid.org/0000-0001-7936-4285))

Authors:

- Vyacheslav Lyubchich <lyubchich@umces.edu>
  ([ORCID](https://orcid.org/0000-0001-7936-4285))

- Geneviève Nesslage ([ORCID](https://orcid.org/0000-0003-1770-6803))
