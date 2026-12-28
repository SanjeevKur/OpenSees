"""ConfinedConcrete01: reset() of a model with copies of the material.

The constructor that getCopy() uses did not set the pointer to the sensitivity history. Its
value was whatever the memory held, and revertToStart() writes through it when it is not 0.
The fault is random; without the correction the program mostly ends in the second model.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


def test_reset_with_a_fiber_section():
    tip = []
    for _ in range(40):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 3000.0, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.uniaxialMaterial("ConfinedConcrete01", 1, "S1", -30.0, 26081.0, "-epscu", -0.03, "-varnoub",
                             300.0, 10.0, 100.0, 400.0, 206000.0, 0.0, 500.0, 16.0)
        ops.section("Fiber", 1)
        ops.patch("rect", 1, 10, 1, -150.0, -150.0, 150.0, 150.0)
        ops.geomTransf("Linear", 1)
        ops.beamIntegration("Lobatto", 1, 1, 3)
        ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -3.0e5, 0.0, 0.0)
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system("BandGeneral")
        ops.test("NormUnbalance", 1.0e-6, 20)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        for _ in range(2):
            ops.reset()
            assert ops.nodeDisp(2, 1) == 0.0
            assert ops.analyze(1) == 0
            tip.append(ops.nodeDisp(2, 1))
    ops.wipe()
    assert tip[0] < 0.0
    assert tip == pytest.approx([tip[0]] * len(tip), rel=1e-9)
