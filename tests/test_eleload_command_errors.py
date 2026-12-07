"""eleLoad (Python / OPS parser): a command that creates no valid load is an error.

Before this change the OPS eleLoad parser returned success, having created no
load, for an unknown -type (a misspelling) and for -shellThermal with an
argument count it does not handle; -beamUniformMoment in a model that is neither
2-D nor 3-D created a load from zeros. Each must now raise. The valid forms that
used to reach the parser's final return (-beamThermal 2-D and 3-D, -shellThermal
with 4 values, -beamTemp with 2 temperatures) must still succeed.

Only the command's result is checked: no analysis is run.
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


def model(ndm):
    if ndm == 1:
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 4.0)
        ops.fix(1, 1)
        ops.uniaxialMaterial("Elastic", 1, 200.0e6)
        ops.element("truss", 1, 1, 2, 0.02, 1)
    elif ndm == 2:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 4.0, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.geomTransf("Linear", 1)
        ops.element("elasticBeamColumn", 1, 1, 2, 0.02, 200.0e6, 4.0e-4, 1)
    else:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, 4.0, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
        ops.element("elasticBeamColumn", 1, 1, 2, 0.02, 200.0e6, 8.0e7, 8.0e-4, 4.0e-4, 4.0e-4, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)


REFUSED = [
    ("unknown type 2-D (misspelt -beamUnifrom)", 2, ["-beamUnifrom", -10.0]),
    ("unknown type 3-D (misspelt -beamPiont)", 3, ["-beamPiont", -1.0, -1.0, 0.5]),
    ("-shellThermal, 3 values", 2, ["-shellThermal", 100.0, -0.1, 20.0]),
    ("-shellThermal, 6 values", 3, ["-shellThermal", 100.0, -0.1, 60.0, 0.0, 20.0, 0.1]),
    ("-beamUniformMoment in a 1-D model", 1, ["-beamUniformMoment", 5.0]),
]

ACCEPTED = [
    ("-beamUniform 2-D", 2, ["-beamUniform", -10.0]),
    ("-beamUniformMoment 2-D", 2, ["-beamUniformMoment", 5.0]),
    ("-beamThermal 2-D, 4 values", 2, ["-beamThermal", 100.0, -0.1, 20.0, 0.1]),
    ("-beamThermal 3-D, 4 values", 3, ["-beamThermal", 100.0, -0.1, 20.0, 0.1]),
    ("-shellThermal, 4 values", 2, ["-shellThermal", 100.0, -0.1, 20.0, 0.1]),
    ("-beamTemp, 2 temperatures", 2, ["-beamTemp", 10.0, 20.0]),
    ("-beamTemp, 4 temperatures", 2, ["-beamTemp", 10.0, 20.0, 10.0, 20.0]),
    ("-beamTemp, 1 temperature", 2, ["-beamTemp", 10.0]),
]


@pytest.mark.parametrize("what, ndm, args", REFUSED, ids=[c[0] for c in REFUSED])
def test_command_that_creates_no_valid_load_raises(what, ndm, args):
    model(ndm)
    with pytest.raises(Exception):
        ops.eleLoad("-ele", 1, "-type", *args)


@pytest.mark.parametrize("what, ndm, args", ACCEPTED, ids=[c[0] for c in ACCEPTED])
def test_valid_forms_are_still_accepted(what, ndm, args):
    model(ndm)
    ops.eleLoad("-ele", 1, "-type", *args)
