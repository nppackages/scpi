# SCPI_PKG

The `scpi_pkg` package provides Python implementations of estimation and inference procedures for Synthetic Control methods.

## Point solvers and simultaneous intervals

Version 4.1.0 accepts a `solver` argument in `scest` and `scpi`.
Python uses OSQP for lasso and ECOS for other point fits. If a default fit
fails, Python warns and retries with Clarabel when available. An explicit
choice is always respected. See `cvxpy.installed_solvers()` for available
solvers. Inference simulations use ECOS.
Quantile regressions use statsmodels. If a fit fails to converge, the package
warns and retries with the HiGHS solver included in SciPy.

For joint intervals, the default uses complete draws within each group and
side. Check `joint_failed_sims` for the percentage of draws lost. Supply
only bounds valid for simultaneous use when requesting joint intervals.
Use `joint_legacy=True` to reproduce the earlier joint-band calculation.
For exact replication, also retain the original package and solver versions,
data, options and seed.

## Authors

Matias D. Cattaneo, Princeton University (<matias.d.cattaneo@gmail.com>)

Yingjie Feng, Tsinghua University (<fengyingjiepku@gmail.com>)

Filippo Palomba, Princeton University (<filippo.palomba19@gmail.com>)

Rocio Titiunik, Princeton University (<rocio.titiunik@gmail.com>)

## Website

https://nppackages.github.io/scpi/

## Installation

To install/update use pip

```
pip install scpi_pkg
```

# Usage

```
from scpi_pkg.scdata import scdata
from scpi_pkg.scdataMulti import scdataMulti
from scpi_pkg.scest import scest
from scpi_pkg.scpi import scpi
from scpi_pkg.scplot import scplot
from scpi_pkg.scplotMulti import scplotMulti
```

- Replication: [Germany reunification example](https://github.com/nppackages/scpi/blob/main/Python/scpi_illustration.py).

## Dependencies

- cvxpy          (>= 1.1.18)
- ecos            (>= 2.0.7)
- luddite         (>= 1.0.2)
- numpy         (>= 1.20.1)
- pandas        (>= 1.5.0)
- plotnine       (>= 0.8.0)
- scikit-learn  (>= 0.24.1)
- scipy            (>= 1.7.1)
- statsmodels (>= 0.12.2)

## References

For overviews and introductions, see [nppackages website](https://nppackages.github.io/).

### Software and Implementation

- Cattaneo, Feng, Palomba, and Titiunik (2025): [scpi: Uncertainty Quantification for Synthetic Control Methods](https://nppackages.github.io/references/Cattaneo-Feng-Palomba-Titiunik_2025_JSS.pdf).
  _Journal of Statistical Software_ 113(1): 1-38.

### Technical and Methodological

- Cattaneo, Feng, Palomba, and Titiunik (2027): [Uncertainty Quantification in Synthetic Controls with Staggered Treatment Adoption](https://nppackages.github.io/references/Cattaneo-Feng-Palomba-Titiunik_2027_RESTAT.pdf).
  _Review of Economics and Statistics_, forthcoming.
- Cattaneo, Feng, and Titiunik (2021): [Prediction Intervals for Synthetic Control Methods](https://nppackages.github.io/references/Cattaneo-Feng-Titiunik_2021_JASA.pdf).
  _Journal of the American Statistical Association_ 116(536): 1865-1880.
