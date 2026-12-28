"""Removing an element removes the element loads that name it.

`remove element` deleted the element and left its loads in their patterns, each
still pointing at the deleted element: the next analyze used freed memory.

The model: two cantilevers (L = 4, fixed at x = 0), element 1 on nodes 1-2 and
element 2 on nodes 3-4. Pattern 1 loads both with a uniform load, pattern 2 loads
element 1 with a point load. Element 1 is removed and added again with the same
tag: only the uniform load of element 2 is left, so node 2 does not move and the
tip at node 4 is w L^4 / 8 E I.
"""

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E, A, I = 200.0e6, 0.02, 4.0e-4
L, W, P = 4.0, -10.0, -10.0
UNIFORM_TIP = W * L**4 / (8.0 * E * I)     # -0.004


def build():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.node(3, 0.0, 1.0)
    ops.node(4, L, 1.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(3, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.element("elasticBeamColumn", 1, 1, 2, A, E, I, 1)
    ops.element("elasticBeamColumn", 2, 3, 4, A, E, I, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, 2, "-type", "-beamUniform", W)
    ops.pattern("Plain", 2, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamPoint", P, 0.5)


def analyze():
    ops.system("BandGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    return ops.analyze(1)


def test_the_loads_go_with_the_element():
    build()
    assert len(ops.getEleLoadTags(1)) == 2 and len(ops.getEleLoadTags(2)) == 1
    ops.remove("element", 1)
    assert len(ops.getEleLoadTags(1)) == 1
    assert ops.getEleLoadTags(2) == []
    ops.wipe()


def test_only_the_other_loads_act_afterwards():
    build()
    ops.remove("element", 1)
    ops.element("elasticBeamColumn", 1, 1, 2, A, E, I, 1)
    assert analyze() == 0
    assert ops.nodeDisp(2, 2) == 0.0
    assert ops.nodeDisp(4, 2) == pytest.approx(UNIFORM_TIP, rel=1e-10)
    ops.wipe()


def test_without_the_removal():
    build()
    assert analyze() == 0
    point_tip = P * (L / 2) ** 2 * (3 * L - L / 2) / (6.0 * E * I)   # P a^2 (3L - a) / 6EI, a = L/2
    assert ops.nodeDisp(2, 2) == pytest.approx(UNIFORM_TIP + point_tip, rel=1e-10)
    assert ops.nodeDisp(4, 2) == pytest.approx(UNIFORM_TIP, rel=1e-10)
    ops.wipe()
