"""mixedBeamColumn and forceBeamColumnCBDI: element loads reach the internal forces.

Both elements take their element loads into their internal forces only in their
state determination. LoadControl applies new loads without updating the domain, so
the step's first residual lacked the loads' fixed-end forces: Newton with a
displacement-increment or energy test converged on a zero increment, and Linear
returned the wrong answer (as for forceBeamColumn, #1862). The 2d CBDI element also
left the element loads out of its state determination entirely, so it was wrong
with every test.

A two-span beam on pins (L = 6, w = -20) has the exact middle reaction 1.25 w L = 150;
losing the fixed-end moments gives the simply supported 120.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


L, W, E, A, I, G, J = 6.0, -20.0, 2.0e8, 0.01, 1.0e-4, 8.0e7, 2.0e-4
ELEMENTS = ["mixedBeamColumn", "forceBeamColumnCBDI"]
# mixedBeamColumn is exact here; the CBDI element interpolates curvatures, which leaves a
# small discretization error under a member load (the 3d element, whose member loads are
# established, gives 150.0000068 with two elements per span: 4.5e-8)
REL = {"mixedBeamColumn": 1e-9, "forceBeamColumnCBDI": 1e-6}
# With algorithm Linear (one linear solve), CBDI is not exact even for an elastic section: its
# force interpolation depends on the member's deflection (geometric nonlinearity inside the
# basic system), so the single solve is a linearization; the 2d and 3d elements both give
# 149.99964 on the two-span beam (2.4e-6) and 1.7e-4 on the cantilever's tip. Before the
# fix the same cases were off by 25 % and 33 %.
REL_LINEAR = {"mixedBeamColumn": 1e-9, "forceBeamColumnCBDI": 1e-3}


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _two_spans(element, ndm, elements_per_span=1):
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
        ops.element(element, k + 1, k + 1, k + 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", *range(1, n + 1), "-type", "-beamUniform", *load)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    return elements_per_span + 1


def _middle_reaction(middle, test, algorithm):
    # a tight tolerance, so that a converged answer is exact to the 1e-9 check below
    ops.test(test, 1.0e-12, 40)
    ops.algorithm(algorithm)
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()
    return ops.nodeReaction(middle, 2)


@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("test, algorithm", [("NormDispIncr", "Newton"), ("EnergyIncr", "Newton"),
                                             ("NormUnbalance", "Newton"), ("NormDispIncr", "Linear")])
def test_two_span_beam_keeps_its_continuity(element, ndm, test, algorithm):
    middle = _two_spans(element, ndm)
    rel = REL_LINEAR[element] if algorithm == "Linear" else REL[element]
    assert _middle_reaction(middle, test, algorithm) == pytest.approx(1.25 * -W * L, rel=rel)


@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("ndm", [2, 3])
def test_two_elements_per_span(element, ndm):
    middle = _two_spans(element, ndm, elements_per_span=2)
    assert _middle_reaction(middle, "NormUnbalance", "Newton") == pytest.approx(1.25 * -W * L, rel=REL[element])


@pytest.mark.parametrize("element", ELEMENTS)
def test_linear_cantilever_tip_deflection_and_load_removal(element):
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.section("Elastic", 1, E, A, I)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    ops.element(element, 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", W)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == pytest.approx(W * L**4 / (8.0 * E * I), rel=REL_LINEAR[element])
    ops.remove("loadPattern", 1)
    if element == "forceBeamColumnCBDI":
        # unloading from a deflected CBDI element is not linear (see REL_LINEAR): iterate
        ops.test("NormUnbalance", 1.0e-12, 40)
        ops.algorithm("Newton")
    assert ops.analyze(1) == 0
    # back to zero, to within the element's own convergence (1e-6 of the loaded deflection)
    assert ops.nodeDisp(2, 2) == pytest.approx(0.0, abs=1e-6 * abs(W * L**4 / (8.0 * E * I)))
