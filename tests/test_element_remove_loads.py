"""Removing an element removes the element loads that name it.

Before this change `remove element` deleted the element and left its element
loads in their patterns, each still pointing at the deleted element: the next
analyze used freed memory (a segmentation fault, measured on two builds without
this change), and an element added again under the same tag never got rid of them.
The command's own load removal had been commented out since the loads stopped
holding several elements. Now Domain::removeElementalLoads removes and deletes
them, printing how many each pattern lost; the remove element commands (Python
and Tcl), the OpenSeesMP partition, the failure removals and the PFEM meshes call
it before deleting an element. Domain::removeElement itself leaves them: the
partitioner moves elements that way and moves their loads after them.

The model: two cantilevers (L = 4, fixed at x = 0), element 1 on nodes 1-2 and
element 2 on nodes 3-4. Pattern 1 loads both with a uniform load, pattern 2 loads
element 1 with a point load. Element 1 is removed and added again (same class,
same tag): only element 2's uniform load is left, so node 2 does not move and
node 4's tip is w L^4 / 8 E I.
"""

import contextlib
import io

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E, A, I = 200.0e6, 0.02, 4.0e-4
L, W, P = 4.0, -10.0, -10.0
UNIFORM_TIP = W * L**4 / (8.0 * E * I)     # -0.004


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def build():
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


def remove_element_1():
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        ops.remove("element", 1)
    return err.getvalue()


def static_analysis():
    ops.system("BandGen")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def test_the_loads_go_with_the_element():
    build()
    assert len(ops.getEleLoadTags(1)) == 2 and len(ops.getEleLoadTags(2)) == 1
    message = remove_element_1()
    # pattern 1 keeps element 2's load, pattern 2 has none left
    assert len(ops.getEleLoadTags(1)) == 1
    assert ops.getEleLoadTags(2) == []
    assert "element 1: 1 element load(s) removed from load pattern 1" in message, message
    assert "element 1: 1 element load(s) removed from load pattern 2" in message, message


def test_analysis_after_the_removal_applies_only_the_other_loads():
    # before the change: a segmentation fault here
    build()
    remove_element_1()
    ops.element("elasticBeamColumn", 1, 1, 2, A, E, I, 1)   # the same tag again
    static_analysis()
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == 0.0        # nothing of element 1's old loads
    assert ops.nodeDisp(4, 2) == pytest.approx(UNIFORM_TIP, rel=1e-10, abs=0.0)


def test_the_control_without_the_removal():
    # the same model untouched: both uniform loads and the point load act
    build()
    static_analysis()
    assert ops.analyze(1) == 0
    point_tip = P * (L / 2) ** 2 * (3 * L - L / 2) / (6.0 * E * I)   # P a^2 (3L - a) / 6EI, a = L/2
    assert ops.nodeDisp(2, 2) == pytest.approx(UNIFORM_TIP + point_tip, rel=1e-10, abs=0.0)
    assert ops.nodeDisp(4, 2) == pytest.approx(UNIFORM_TIP, rel=1e-10, abs=0.0)


def test_removing_an_element_without_loads_says_nothing():
    build()
    ops.remove("loadPattern", 2)
    ops.element("elasticBeamColumn", 5, 3, 4, A, E, I, 1)
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        ops.remove("element", 5)
    assert "removed from load pattern" not in err.getvalue()
    assert len(ops.getEleLoadTags(1)) == 2
