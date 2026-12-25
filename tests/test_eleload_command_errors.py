"""eleLoad (Python / OPS parser): a command that creates no valid load is an error.

Before this change the OPS eleLoad parser returned success, having created no
load, for an unknown -type (a misspelling) and for -shellThermal with an
argument count it does not handle; -beamUniformMoment in a model that is neither
2-D nor 3-D created a load from zeros. Each must now raise. The valid forms that
used to reach the parser's final return (-beamThermal 2-D and 3-D, -shellThermal
with 4 values, -beamTemp with 2 temperatures) must still succeed.

Only the command's result is checked: no analysis is run. Since eleLoad also
asks the element whether it takes the load (Element::canTakeLoad), each form is
given to an element that takes its type (a thermal beam for -beamThermal, a
thermal shell for -shellThermal), so that "accepted" means the parser accepted
it, and a refused form must be refused by the parser, not by the element.
"""

import contextlib
import io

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


def model(kind):
    """Element 1 of kind: truss1d, beam2d, beam3d (elastic beams), thermalbeam2d,
    thermalbeam3d (displacement-based thermal beams), thermalshell (a 3-D shell)."""
    if kind == "truss1d":
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 4.0)
        ops.fix(1, 1)
        ops.uniaxialMaterial("Elastic", 1, 200.0e6)
        ops.element("truss", 1, 1, 2, 0.02, 1)
    elif kind in ("beam2d", "thermalbeam2d"):
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 4.0, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.geomTransf("Linear", 1)
        if kind == "beam2d":
            ops.element("elasticBeamColumn", 1, 1, 2, 0.02, 200.0e6, 4.0e-4, 1)
        else:
            ops.section("Elastic", 1, 200.0e6, 0.02, 4.0e-4)
            ops.beamIntegration("Lobatto", 1, 1, 5)
            ops.element("dispBeamColumnThermal", 1, 1, 2, 1, 1)
    elif kind in ("beam3d", "thermalbeam3d"):
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 4.0, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
        if kind == "beam3d":
            ops.element("elasticBeamColumn", 1, 1, 2, 0.02, 200.0e6, 8.0e7, 8.0e-4, 4.0e-4, 4.0e-4, 1)
        else:
            ops.section("Elastic", 1, 200.0e6, 0.02, 4.0e-4, 4.0e-4, 8.0e7, 8.0e-4)
            ops.beamIntegration("Lobatto", 1, 1, 5)
            ops.element("dispBeamColumnThermal", 1, 1, 2, 1, 1)
    else:   # thermalshell
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        for tag, x, y in ((1, 0.0, 0.0), (2, 1.0, 0.0), (3, 1.0, 1.0), (4, 0.0, 1.0)):
            ops.node(tag, x, y, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.fix(2, 1, 1, 1, 1, 1, 1)
        ops.section("ElasticMembranePlateSection", 1, 200.0e6, 0.3, 0.1, 0.0)
        ops.element("ShellMITC4Thermal", 1, 1, 2, 3, 4, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


# (what, the element that takes the type, the arguments after -type)
REFUSED = [
    ("unknown type 2-D (misspelt -beamUnifrom)", "beam2d", ["-beamUnifrom", -10.0]),
    ("unknown type 3-D (misspelt -beamPiont)", "beam3d", ["-beamPiont", -1.0, -1.0, 0.5]),
    ("-shellThermal, 3 values", "thermalshell", ["-shellThermal", 100.0, -0.1, 20.0]),
    ("-shellThermal, 6 values", "thermalshell", ["-shellThermal", 100.0, -0.1, 60.0, 0.0, 20.0, 0.1]),
    ("-beamUniformMoment in a 1-D model", "truss1d", ["-beamUniformMoment", 5.0]),
]

ACCEPTED = [
    ("-beamUniform 2-D", "beam2d", ["-beamUniform", -10.0]),
    ("-beamUniformMoment 2-D", "beam2d", ["-beamUniformMoment", 5.0]),
    ("-beamThermal 2-D, 4 values", "thermalbeam2d", ["-beamThermal", 100.0, -0.1, 20.0, 0.1]),
    ("-beamThermal 3-D, 4 values", "thermalbeam3d", ["-beamThermal", 100.0, -0.1, 20.0, 0.1]),
    ("-shellThermal, 4 values", "thermalshell", ["-shellThermal", 100.0, -0.1, 20.0, 0.1]),
    ("-beamTemp, 2 temperatures", "beam2d", ["-beamTemp", 10.0, 20.0]),
    ("-beamTemp, 4 temperatures", "beam2d", ["-beamTemp", 10.0, 20.0, 10.0, 20.0]),
    ("-beamTemp, 1 temperature", "beam2d", ["-beamTemp", 10.0]),
]


@pytest.mark.parametrize("what, kind, args", REFUSED, ids=[c[0] for c in REFUSED])
def test_command_that_creates_no_valid_load_raises(what, kind, args):
    model(kind)
    err = io.StringIO()
    with contextlib.redirect_stderr(err), pytest.raises(Exception):
        ops.eleLoad("-ele", 1, "-type", *args)
    # refused by the parser, not by the element (which takes this type)
    assert "cannot take the element load" not in err.getvalue(), err.getvalue()


@pytest.mark.parametrize("what, kind, args", ACCEPTED, ids=[c[0] for c in ACCEPTED])
def test_valid_forms_are_still_accepted(what, kind, args):
    model(kind)
    ops.eleLoad("-ele", 1, "-type", *args)


# The element list (the user's decision, 2026-12-07: a load that applies to no
# element is an error). Element 2 exists for the ranges below.
EMPTY_LISTS = [
    ("-ele with no tag", ["-ele"]),
    ("-range with start > end", ["-range", 2, 1]),
    ("-range with one value", ["-range", 1]),
    ("neither -ele nor -range", []),
]

NON_EMPTY_LISTS = [
    ("-ele one tag", ["-ele", 1]),
    ("-ele two tags", ["-ele", 1, 2]),
    ("-range 1 2", ["-range", 1, 2]),
    ("-range of one element", ["-range", 2, 2]),
]


def model_two_beams():
    model("beam2d")
    ops.node(3, 8.0, 0.0)
    ops.element("elasticBeamColumn", 2, 2, 3, 0.02, 200.0e6, 4.0e-4, 1)


@pytest.mark.parametrize("what, elements", EMPTY_LISTS, ids=[c[0] for c in EMPTY_LISTS])
def test_empty_element_list_raises(what, elements):
    model_two_beams()
    with pytest.raises(Exception):
        ops.eleLoad(*elements, "-type", "-beamUniform", -10.0)


@pytest.mark.parametrize("what, elements", NON_EMPTY_LISTS, ids=[c[0] for c in NON_EMPTY_LISTS])
def test_element_lists_are_accepted(what, elements):
    model_two_beams()
    ops.eleLoad(*elements, "-type", "-beamUniform", -10.0)
