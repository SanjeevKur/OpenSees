"""forceBeamColumn: the element loads' fixed-end forces are in the step's first residual.

A force-based element takes its element loads into its basic forces only in its
state determination (update). LoadControl applies new loads without updating the
domain, so the step's first tangent and residual were formed without the loads'
fixed-end forces (issue #1862):
- algorithm Linear solved that residual and returned 0 with a wrong answer;
- Newton with a displacement-increment or energy test converged at once on a zero
  increment, also with a wrong answer.

Here a two-span beam on pins (L = 6, w = -20) has the exact middle reaction
1.25 w L = 150; losing the fixed-end moments gives the simply supported 120.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


L, W, E, A, I, G, J = 6.0, -20.0, 2.0e8, 0.01, 1.0e-4, 8.0e7, 2.0e-4


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _two_spans(ndm, elements_per_span=1):
    n = 2 * elements_per_span
    if ndm == 2:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        for k in range(n + 1):
            ops.node(k + 1, k * L / elements_per_span, 0.0)
        ops.fix(1, 1, 1, 0)
        ops.fix(elements_per_span + 1, 0, 1, 0)
        ops.fix(n + 1, 0, 1, 0)
        ops.geomTransf("Linear", 1)
        ops.section("Elastic", 1, E, A, I)
        load = (W,)
    else:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        for k in range(n + 1):
            ops.node(k + 1, k * L / elements_per_span, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 0, 0)
        ops.fix(elements_per_span + 1, 0, 1, 1, 0, 0, 0)
        ops.fix(n + 1, 0, 1, 1, 0, 0, 0)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
        ops.section("Elastic", 1, E, A, I, I, G, J)
        load = (W, 0.0)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    for k in range(n):
        ops.element("forceBeamColumn", k + 1, k + 1, k + 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", *range(1, n + 1), "-type", "-beamUniform", *load)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    return elements_per_span + 1


def _middle_reaction(middle, test, algorithm):
    ops.test(test, 1.0e-6, 40)
    ops.algorithm(algorithm)
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()
    return ops.nodeReaction(middle, 2)


@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("test, algorithm", [("NormDispIncr", "Newton"), ("EnergyIncr", "Newton"),
                                             ("NormUnbalance", "Newton"), ("NormDispIncr", "Linear")])
def test_two_span_beam_keeps_its_continuity(ndm, test, algorithm):
    middle = _two_spans(ndm)
    assert _middle_reaction(middle, test, algorithm) == pytest.approx(1.25 * -W * L, rel=1e-9)


@pytest.mark.parametrize("ndm", [2, 3])
def test_two_elements_per_span_are_unchanged(ndm):
    middle = _two_spans(ndm, elements_per_span=2)
    assert _middle_reaction(middle, "NormDispIncr", "Newton") == pytest.approx(1.25 * -W * L, rel=1e-9)


def _cantilever():
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.section("Elastic", 1, E, A, I)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", W)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")


def test_linear_cantilever_tip_deflection():
    _cantilever()
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == pytest.approx(W * L**4 / (8.0 * E * I), rel=1e-9)
    ops.reactions()
    assert ops.nodeReaction(2, 3) == pytest.approx(0.0, abs=1e-8)  # no moment at the free tip


def test_removing_the_load_pattern_removes_its_forces():
    _cantilever()
    assert ops.analyze(1) == 0
    ops.remove("loadPattern", 1)
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == pytest.approx(0.0, abs=1e-12)
