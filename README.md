# BSEL
Implementation of the Bayesian sequential ensemble learning

## Bayesian Sequential Ensemble Learning (BSEL)

Bayesian Sequential Ensemble Learning (BSEL) is a method for analyzing time-to-event data in high-dimensional feature spaces. BSEL applies a Bayesian framework to quantify the influence of features. In BSEL, each survival tree is built on a subspace of features according to a semi-stochastic procedure.

### Key Concepts

- A Bayesian framework for identifying the degree of importance of each feature in each subspace based on a conjugate prior.  
- A Beta–Bernoulli bandit with Thompson sampling for selecting the influential features in each subspace.  
- Dynamic subspace sizes based on the degree of feature importance.  
- A novel importance measure based on posterior means for explainability.

## Installation

You can install the development version of BSEL directly from GitHub using `devtools`:

```r
install.packages("devtools")
devtools::install_github("nglstn/BSEL")
```
## Reference

You can read the full article presenting BSEL at the following link:  
https://link.springer.com/article/10.1007/s41060-025-00925-6
