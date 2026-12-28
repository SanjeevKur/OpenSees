"""The Python material-testing command commitState returns a value.

OPS_commitState fell off its end without a return statement. Undefined
behaviour: with MSVC the call happened to work, with gcc (Linux) it crashed the
interpreter with a segmentation fault. It now returns the material's
commitState result.

The fault shows on Linux only: there these tests end the interpreter without the
repair. On Windows they pass without it too, and only keep commitState as it is.

ElasticPP (E = 1, yield strain 1): a committed plastic strain shows in the
stress after unloading, a trial that is not committed does not.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def elastic_pp():
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.uniaxialMaterial("ElasticPP", 1, 1.0, 1.0)
    ops.testUniaxialMaterial(1)


def test_commit_state_commits_the_trial_state():
    elastic_pp()
    ops.setTrialStrain(3.0)          # plastic strain 2 in this trial
    ops.commitState()
    ops.setTrialStrain(0.0)
    assert ops.getStress() == pytest.approx(-1.0, abs=1e-14)   # E (0 - 2), capped at -fy


def test_a_trial_that_is_not_committed_leaves_no_trace():
    elastic_pp()
    ops.setTrialStrain(3.0)
    ops.setTrialStrain(0.5)
    ops.commitState()
    ops.setTrialStrain(0.0)
    assert ops.getStress() == 0.0
