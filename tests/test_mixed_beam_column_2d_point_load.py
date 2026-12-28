"""mixedBeamColumn in 2d: point loads on the element.

The element compared the type of the load with that of a 3d point load, so it refused every
point load with a warning, and the analysis went on without the load and returned 0.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


L, P, N = 6.0, -30.0, 12.0


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def _beam(element, a, roller):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 0, int(roller), 0)
    ops.geomTransf("Linear", 1)
    ops.section("Elastic", 1, 2.0e8, 0.01, 1.0e-4)
    ops.beamIntegration("Lobatto", 1, 1, 7)
    ops.element(element, 1, 1, 2, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamPoint", P, a, N)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormUnbalance", 1.0e-9, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()


@pytest.mark.parametrize("a", [0.25, 0.5, 0.8])
def test_reactions_of_a_cantilever(a):
    # statics: the support carries the load and its moment
    _beam("mixedBeamColumn", a, roller=False)
    assert ops.nodeReaction(1, 1) == pytest.approx(-N, rel=1e-9)
    assert ops.nodeReaction(1, 2) == pytest.approx(-P, rel=1e-9)
    assert ops.nodeReaction(1, 3) == pytest.approx(-P * a * L, rel=1e-9)


@pytest.mark.parametrize("a", [0.25, 0.5, 0.8])
def test_same_as_force_beam_column(a):
    # the two elements have the same section forces and integration points, so the roller
    # reaction and the displacements are the same for a linear section
    results = []
    for element in ("forceBeamColumn", "mixedBeamColumn"):
        _beam(element, a, roller=True)
        results.append([ops.nodeReaction(2, 2), ops.nodeDisp(2, 1), ops.nodeDisp(2, 3)])
    assert results[0][0] > 1.0
    assert results[1] == pytest.approx(results[0], rel=1e-8)
