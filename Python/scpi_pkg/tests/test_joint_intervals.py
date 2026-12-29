from pathlib import Path

import numpy as np
import pandas as pd

from scpi_pkg.funs import simultaneousPredGet
from scpi_pkg.scdata import scdata
from scpi_pkg.scpi import scpi
from scpi_pkg.scplot import scplot


def test_joint_bounds_take_the_extreme_over_periods_in_each_simulation():
    rng = np.random.default_rng(8894)
    sims, periods = 400, [3, 5]
    total = sum(periods)
    vsig = rng.normal(size=(sims, 2 * total))
    zero = pd.DataFrame(np.zeros((total, 1)))

    lower, upper = simultaneousPredGet(
        vsig, periods, total, 2, 0.1, 0.1, None, None, None,
        True, True, None, None, "unit-time", True,
        e_lb=zero, e_ub=zero, e_1=zero,
    )

    expected_lower, expected_upper = [], []
    start = 0
    for length in periods:
        columns = np.arange(start, start + length)
        lowest = [min(row[columns]) for row in vsig]
        highest = [max(row[total + columns]) for row in vsig]
        expected_lower += [np.quantile(lowest, 0.05)] * length
        expected_upper += [np.quantile(highest, 0.95)] * length
        start += length

    np.testing.assert_allclose(lower[0], expected_lower)
    np.testing.assert_allclose(upper[0], expected_upper)


def test_scplot_centers_joint_interval_at_the_synthetic_control(tmp_path):
    data = pd.read_csv(Path(__file__).resolve().parents[2] / "scpi_germany.csv")
    design = scdata(
        df=data,
        id_var="country",
        time_var="year",
        outcome_var="gdp",
        period_pre=np.arange(1960, 1991),
        period_post=np.arange(1991, 1998),
        unit_tr="West Germany",
        unit_co=[c for c in data["country"].unique() if c != "West Germany"],
        constant=True,
        cointegrated_data=True,
    )
    np.random.seed(8894)
    result = scpi(design, sims=20, cores=1, e_method="gaussian", verbose=False)
    scplot(result, e_method="gaussian", save_data=str(tmp_path / "plot"))

    saved = pd.read_csv(tmp_path / "plot.csv")
    saved = saved[saved["time"] >= 1991]
    fit = result.Y_post_fit.to_numpy().ravel()
    joint = result.bounds["joint"].to_numpy()
    np.testing.assert_allclose(saved["lbj"], fit + joint[:, 0])
    np.testing.assert_allclose(saved["ubj"], fit + joint[:, 1])
