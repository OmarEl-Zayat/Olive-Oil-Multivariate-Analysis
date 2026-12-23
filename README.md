# Olive Oil Multivariate Analysis

Can the region an Italian olive oil comes from be recovered from its fatty acid profile alone? Multivariate analysis of 572 oils described by eight fatty acids, using MANOVA, discriminant analysis and two clustering methods.

## Overview

Olive oil is marketed by origin and origin is checked by chemical analysis. The eight fatty acids measured are not eight independent numbers: they are parts of one profile that sums to roughly 100%, so a high value in one forces lower values in others. This project treats the eight acids as one eight-dimensional vector per oil and asks three questions: do the three Italian regions differ in chemistry, can a rule built from the acids predict the region, and can the regions be recovered from the chemistry without using the labels.

## Dataset

- **572 Italian olive oils**, 128 from Northern Italy, 95 from Sardinia, 302 from Southern Italy, spread over nine sub-areas
- **Eight fatty acids** as a percentage of total fatty acids: palmitic, palmitoleic, stearic, oleic, linoleic, linolenic, arachidic, eicosenoic
- **47 multivariate outliers** removed with the Mahalanobis distance at the 5% chi-squared cut-off, leaving **525 oils** for the analysis

## Tools & Technologies

R: MVN, psych, caret, biotools, GGally, ggcorrplot, ggplot2, dplyr, factoextra, MASS

## Methodology

- Descriptive work: per-region means, scatterplot matrix, correlation matrix, principal components
- Assumption checks: Mardia's multivariate normality, Shapiro-Wilk per acid per region, Box's M for equal covariance matrices, squared Mahalanobis distances against chi-squared quantiles, Box-Cox transformation attempted
- Pairwise Hotelling's T-squared tests between regions, with the significance level Bonferroni-corrected to 0.0167 for the three comparisons
- Discriminant analysis in both linear and quadratic form, with leave-one-out accuracy
- Clustering two ways on the standardised acids: Ward's agglomerative method and k-means, each compared against the true regions

## Results

- The three regions differ in mean fatty acid profile, and the separation between regions is larger than the variation within them
- Box's M rejects equal covariance matrices, so the quadratic form is the appropriate discriminant rule
- **Linear discriminant analysis: 518 of 525 oils correctly classified (98.7%)**
- **Quadratic discriminant analysis: 525 of 525 (100%)**
- **Ward's method: 502 of 525 recovered (95.6%)**, with all 128 Northern Italian and all 95 Sardinian oils correct and all 23 errors inside Southern Italy
- **k-means: 407 of 525 (77.5%)**, because one of its clusters mixes regions
- Two principal components explain 68.92% of the variation and already separate the regions
- No single acid carries the separation: two discriminant functions are needed, and the chemistry is a profile rather than a dominant component

## Project Structure

```
olive-oil-multivariate-analysis/
├── README.md
├── data/
│   └── olive.csv
├── scripts/
│   └── multivariate_analysis.R
├── report/
│   ├── Olive-Oil-Report.pdf
│   ├── Olive-Oil-Plots.pdf
│   └── console-output.txt
└── presentation/
    └── Olive-Oil-Presentation.pptx
```

## Notes

This was a group submission (Group 9). The report and the plots PDF are the submitted documents; the console output is the R session log the report's appendix is built from.
