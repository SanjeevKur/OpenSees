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
# small discretization error under a member load
REL = {"mixedBeamColumn": 1e-9, "forceBeamColumnCBDI": 1e-6}
# With algorithm Linear (one linear solve), CBDI is not exact even for an elastic section: its
# force interpolation depends on the member's deflection, so the single solve is a linearization.
# The two-span beam gives 150.006 in 2d and 3d (4.2e-5). Without the fixed-end forces in the
# first residual the same cases are off by 20 % and 33 %.
REL_LINEAR = {"mixedBeamColumn": 1e-9, "forceBeamColumnCBDI": 1e-4}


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


def _middle_reaction(middle, test, algorithm, tolerance=1.0e-12):
    # a tight tolerance, so that a converged answer is exact to the 1e-9 check below
    ops.test(test, tolerance, 40)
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
@pytest.mark.parametrize("ndm", [2, 3])
def test_cantilever_with_a_test_on_the_unbalance(element, ndm):
    ndf = 3 * (ndm - 1)
    ops.model("basic", "-ndm", ndm, "-ndf", ndf)
    ops.node(1, *[0.0] * ndm)
    ops.node(2, 6.0, *[0.0] * (ndm - 1))
    ops.fix(1, *[1] * ndf)
    ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
    ops.section("Elastic", 1, 2.0e4, 100.0, *([1.0] if ndm == 2 else [1.0, 1.0, 8.0e3, 1.0]))
    ops.beamIntegration("Lobatto", 1, 1, 7)
    ops.element(element, 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", -20.0, *[0.0] * (ndm - 2))
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormUnbalance", 1.0e-8, 40)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == pytest.approx(-0.162, rel=1e-3)  # w L^4 / (8 EI)


@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("yield_stresses, load, steps, moment", [
    ((1.0e5, 4.0e5), 60.0, 5, 0.0),    # the last step was accepted one iteration too early
    ((1.0e5, 4.0e5), 60.0, 5, 5.0),
    ((2.5e5, 1.0e9), 140.0, 10, 0.0),
    ((1.0e5, 4.0e5), 90.0, 1, 5.0),    # these did not converge
    ((1.1e5, 1.5e5), 140.0, 1, 0.0),
])
def test_mixed_two_spans_that_yield(ndm, yield_stresses, load, steps, moment):
    # two spans of fibre sections between fixed ends; the equilibrium that NormUnbalance
    # accepted must not move while the loads are held
    ndf = 3 * (ndm - 1)

    def rotations(name, steps):
        ops.wipe()
        ops.model("basic", "-ndm", ndm, "-ndf", ndf)
        for k in range(3):
            ops.node(k + 1, 6.0 * k, *[0.0] * (ndm - 1))
            ops.fix(k + 1, *[1] * (ndf - 1), 0 if k == 1 else 1)
        ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
        for k in (1, 2):
            ops.uniaxialMaterial("Steel01", k, yield_stresses[k - 1], 2.0e8, 0.02)
            ops.section("Fiber", k, *(["-GJ", 1.0e4] if ndm == 3 else []))
            ops.patch("rect", k, 20, 2, -0.15, -0.05, 0.15, 0.05)
            ops.beamIntegration("Lobatto", k, k, 5)
            ops.element(name, k, k, k + 1, 1, k)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-ele", 1, 2, "-type", "-beamUniform", -load, *[0.0] * (ndm - 2))
        ops.load(2, *[0.0] * (ndf - 1), moment)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.test("NormUnbalance", 1.0e-7, 60)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0 / steps)
        ops.analysis("Static")
        assert ops.analyze(steps) == 0
        accepted = ops.nodeDisp(2, ndf)
        ops.integrator("LoadControl", 0.0)
        assert ops.analyze(5) == 0
        return accepted, ops.nodeDisp(2, ndf)

    accepted, held = rotations("mixedBeamColumn", steps)
    assert accepted == pytest.approx(held, rel=0.0, abs=1e-10)
    # forceBeamColumn has the same integration points and, here, the same equations
    assert accepted == pytest.approx(rotations("forceBeamColumn", 5)[1], rel=0.0, abs=1e-10)


@pytest.mark.parametrize("element", ELEMENTS)
@pytest.mark.parametrize("ndm", [2, 3])
def test_loads_that_act_after_a_reset(element, ndm):
    # loadConst keeps the loads, so reset() finds the first state of the elements under them
    middle = _two_spans(element, ndm)
    _middle_reaction(middle, "NormDispIncr", "Newton")
    ops.loadConst("-time", 0.0)
    ops.reset()
    assert _middle_reaction(middle, "NormDispIncr", "Newton") == pytest.approx(1.25 * -W * L, rel=REL[element])


def test_cbdi_gradient_of_a_point_load_with_shear():
    # d(tip deflection)/d(load) of a cantilever, against a difference quotient
    def tip(load):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 6.0, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.geomTransf("Linear", 1)
        ops.section("Elastic", 1, 2.0e4, 100.0, 1.0, 8.0e3, 5.0e-3)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        ops.element("forceBeamColumnCBDI", 1, 1, 2, 1, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-ele", 1, "-type", "-beamPoint", load, 0.25)
        ops.parameter(1, "loadPattern", 1, "elementLoad", 1, "P")
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.test("NormUnbalance", 1.0e-11, 50)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        ops.sensitivityAlgorithm("-computeByCommand")
        assert ops.analyze(1) == 0
        return ops.nodeDisp(2, 2)

    h = 1.0e-6
    quotient = (tip(-0.02 + h) - tip(-0.02 - h)) / (2.0 * h)
    tip(-0.02)
    ops.computeGradients()
    assert ops.sensNodeDisp(2, 2, 1) == pytest.approx(quotient, rel=1e-5)


@pytest.mark.parametrize("a", [0.25, 0.5, 0.75])
def test_cbdi_point_load_on_a_section_with_shear(a):
    # fixed at the left end, on a roller at the right end; forceBeamColumn has the same
    # integration points and is linear here, so it is the reference for this small load
    reaction = []
    for element in ("forceBeamColumn", "forceBeamColumnCBDI"):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 6.0, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 0)
        ops.geomTransf("Linear", 1)
        ops.section("Elastic", 1, 2.0e4, 100.0, 1.0, 8.0e3, 5.0e-4)
        ops.beamIntegration("Lobatto", 1, 1, 10)
        ops.element(element, 1, 1, 2, 1, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-ele", 1, "-type", "-beamPoint", -0.02, a)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        reaction.append(_middle_reaction(2, "NormUnbalance", "Newton", 1.0e-7))
    assert reaction[1] == pytest.approx(reaction[0], rel=1e-5)


@pytest.mark.parametrize("ndm", [2, 3])
@pytest.mark.parametrize("options", [(), ("-geomNonlinear",)])
def test_displacement_control_does_not_depend_on_the_size_of_the_reference_load(ndm, options):
    # a reinforced concrete portal; the largest reference load is far beyond its strength
    ndf = 3 * (ndm - 1)
    loads = []
    for size in (1.0, 1.0e2, 1.0e4):
        ops.wipe()
        ops.model("basic", "-ndm", ndm, "-ndf", ndf)
        for n, x, y in ((1, 0.0, 0.0), (2, 0.0, 3.0), (3, 5.0, 3.0), (4, 5.0, 0.0)):
            ops.node(n, x, y, *[0.0] * (ndm - 2))
        for n in (1, 4):
            ops.fix(n, *[1] * ndf)
        if ndm == 3:
            for n in (2, 3):
                ops.fix(n, 0, 0, 1, 1, 1, 0)
        ops.geomTransf("Linear", 1, *([0.0, 0.0, 1.0] if ndm == 3 else []))
        ops.uniaxialMaterial("Concrete01", 1, -3.0e4, -2.0e-3, -6.0e3, -6.0e-3)
        ops.uniaxialMaterial("Steel01", 2, 4.0e5, 2.0e8, 1.0e-2)
        ops.section("Fiber", 1, *(["-GJ", 1.0e4] if ndm == 3 else []))
        ops.patch("rect", 1, 20, 2, -0.15, -0.1, 0.15, 0.1)
        for y in (0.12, -0.12):
            ops.layer("straight", 2, 2, 4.0e-4, y, -0.08, y, 0.08)
        ops.beamIntegration("Lobatto", 1, 1, 5)
        for k in (1, 2, 3):
            ops.element("mixedBeamColumn", k, k, k + 1, 1, 1, *options)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.eleLoad("-ele", 2, "-type", "-beamUniform", -size, *[0.0] * (ndm - 2))
        ops.load(2, size, *[0.0] * (ndf - 1))
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.test("NormUnbalance", 1.0e-5, 50)
        ops.algorithm("Newton")
        ops.integrator("DisplacementControl", 2, 1, 5.0e-4)
        ops.analysis("Static")
        assert ops.analyze(4) == 0
        loads.append(size * ops.getTime())
    assert loads[1:] == pytest.approx([loads[0]] * 2, rel=1e-5)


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
