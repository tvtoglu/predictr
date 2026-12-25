#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tests for the raw draws exposed by the bootstrap / Monte Carlo / chi-square
bound methods, so callers can build confidence bounds on the parameters:

- pb_bounds()  / npbb_bounds()       -> beta_bs, eta_bs
- mcp_bounds()                       -> beta_mcp, eta_mcp (pivots, beta=eta=1)
- _exact_bounds_exponential() (chi2) -> theta_lower, theta_upper
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from predictr import Analysis  # noqa: E402

DF = [3968, 2957, 5352, 4270, 5936, 3608, 5060, 4884, 6768, 4132,
      4620, 5088, 3572, 4964, 5324]
DS = [6000, 6500, 7000, 5500]
BS_SIZE = 300

NEW_ATTRS = ('beta_bs', 'eta_bs', 'beta_mcp', 'eta_mcp',
             'theta_lower', 'theta_upper')


def _fit(method, **kw):
    np.random.seed(7)
    a = Analysis(df=DF, bs_size=BS_SIZE, cl=0.9, **kw)
    getattr(a, method)()
    return a


def _assert_draws(values, centre, rtol):
    arr = np.asarray(values)
    assert arr.ndim == 1
    assert arr.dtype.kind == 'f'
    assert len(arr) == BS_SIZE
    assert np.all(np.isfinite(arr))
    assert np.median(arr) == pytest.approx(centre, rel=rtol)


def test_new_attributes_default_to_none():
    a = _fit('mle')
    for name in NEW_ATTRS:
        assert getattr(a, name) is None


@pytest.mark.parametrize('method', ['mle', 'mrr'])
def test_pbb_exposes_bootstrap_fits(method):
    a = _fit(method, bounds='pbb', bounds_type='2s')
    _assert_draws(a.beta_bs, a.beta, rtol=0.1)
    _assert_draws(a.eta_bs, a.eta, rtol=0.05)
    assert a.beta_mcp is None and a.theta_lower is None


@pytest.mark.parametrize('method', ['mle', 'mrr'])
@pytest.mark.parametrize('ds', [None, DS], ids=['complete', 'suspensions'])
def test_npbb_exposes_bootstrap_fits(method, ds):
    a = _fit(method, ds=ds, bounds='npbb', bounds_type='2s')
    _assert_draws(a.beta_bs, a.beta, rtol=0.1)
    _assert_draws(a.eta_bs, a.eta, rtol=0.05)
    assert a.beta_mcp is None and a.theta_lower is None


@pytest.mark.parametrize('ds', [None, DS], ids=['complete', 'suspensions'])
def test_mcpb_exposes_pivots(ds):
    a = _fit('mrr', ds=ds, bounds='mcpb', bounds_type='2s')
    # Pivots come from the standard Weibull, so they centre on 1, not on
    # the data's beta/eta
    _assert_draws(a.beta_mcp, 1.0, rtol=0.1)
    _assert_draws(a.eta_mcp, 1.0, rtol=0.05)
    assert a.beta_bs is None and a.eta_bs is None


@pytest.mark.parametrize('ds', [None, DS], ids=['complete', 'suspensions'])
def test_chi2_exposes_theta_bounds(ds):
    two = _fit('mle', ds=ds, dist='exponential', bounds='chi2', bounds_type='2s')
    assert two.theta_lower < two.theta < two.theta_upper
    # The time bounds are theta bounds times -ln(1 - F)
    t_unit = -np.log(1 - np.asarray(two.unrel))
    np.testing.assert_allclose(two.bounds_lower, two.theta_lower * t_unit)
    np.testing.assert_allclose(two.bounds_upper, two.theta_upper * t_unit)

    upper = _fit('mle', ds=ds, dist='exponential', bounds='chi2', bounds_type='1su')
    assert upper.theta_lower is None
    assert upper.theta < upper.theta_upper < two.theta_upper

    lower = _fit('mle', ds=ds, dist='exponential', bounds='chi2', bounds_type='1sl')
    assert lower.theta_upper is None
    assert two.theta_lower < lower.theta_lower < lower.theta
