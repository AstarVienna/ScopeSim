# -*- coding: utf-8 -*-
"""Readouts of one observation must share its root seed (also when unset)."""

import numpy as np
import numpy.testing as npt
import pytest

from scopesim.source.source_templates import star
from scopesim.tests.mocks.load_basic_instrument import load_example_optical_train


def _readout(opt, **kwargs):
    return opt.readout(dit=10, ndit=1, **kwargs)[0][1].data.copy()


@pytest.fixture(scope="module", name="source")
def basic_point_source():
    return star(flux=15)


@pytest.mark.parametrize("seed", [None, 42])
def test_same_roid_gives_identical_readouts(source, seed):
    opt = load_example_optical_train(properties={"!SIM.random.seed": seed})
    opt.observe(source)
    npt.assert_array_equal(_readout(opt), _readout(opt))


@pytest.mark.parametrize("seed", [None, 42])
def test_different_roid_gives_different_readouts(source, seed):
    opt = load_example_optical_train(properties={"!SIM.random.seed": seed})
    opt.observe(source)
    assert not np.array_equal(_readout(opt, roid=0), _readout(opt, roid=1))


def test_unset_seed_differs_between_observations(source):
    opt = load_example_optical_train()
    opt.observe(source)
    first = _readout(opt)
    opt.observe(source)
    assert not np.array_equal(first, _readout(opt))


def test_explicit_seed_reproducible_across_optical_trains(source):
    frames = []
    for _ in range(2):
        opt = load_example_optical_train(properties={"!SIM.random.seed": 42})
        opt.observe(source)
        frames.append(_readout(opt, roid=3))
    npt.assert_array_equal(*frames)
