"""integrator, algorithm and analysis report an unknown type or invalid arguments as an error.

system, numberer, constraints and test already did. Before, the three commands
printed a warning and returned success, so the analysis went on with the
integrator or algorithm defined before (or the default one).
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


def _oscillator():
    # a unit mass on a spring (k = 400) under a constant unit load
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.mass(2, 1.0)
    ops.uniaxialMaterial("Elastic", 1, 400.0)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-12, 10)


def _run(steps=5, dt=0.01):
    for _ in range(steps):
        assert ops.analyze(1, dt) == 0
    return ops.nodeDisp(2, 1)


def test_system_already_reports_unknown_type():
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    with pytest.raises(Exception):
        ops.system("NoSuchSystem")


@pytest.mark.parametrize("args", [
    ("NoSuchIntegrator",),
    ("ParkLMS3",),          # not registered in this interpreter
])
def test_unknown_integrator_is_an_error(args):
    _oscillator()
    with pytest.raises(Exception):
        ops.integrator(*args)


def test_integrator_with_invalid_arguments_is_an_error():
    _oscillator()
    with pytest.raises(Exception):
        ops.integrator("Newmark", 0.5)  # beta missing


def test_unknown_algorithm_is_an_error():
    _oscillator()
    with pytest.raises(Exception):
        ops.algorithm("NoSuchAlgorithm")


def test_unknown_analysis_is_an_error():
    _oscillator()
    with pytest.raises(Exception):
        ops.analysis("NoSuchAnalysis")


def test_rejected_commands_leave_the_analysis_as_defined():
    # the reference: Newmark average acceleration, Newton
    _oscillator()
    ops.integrator("Newmark", 0.5, 0.25)
    ops.algorithm("Newton")
    ops.analysis("Transient")
    reference = _run()

    ops.wipe()
    _oscillator()
    ops.integrator("Newmark", 0.5, 0.25)
    ops.algorithm("Newton")
    ops.analysis("Transient")
    for command, args in (("integrator", ("NoSuchIntegrator",)),
                          ("integrator", ("Newmark", 0.5)),
                          ("algorithm", ("NoSuchAlgorithm",))):
        with pytest.raises(Exception):
            getattr(ops, command)(*args)
    assert _run() == reference


def test_valid_commands_are_unchanged():
    _oscillator()
    ops.integrator("Newmark", 0.5, 0.25)
    ops.algorithm("Newton")
    ops.analysis("Transient")
    # the Newmark recurrence for this oscillator, starting at rest with zero acceleration
    m, k, p, dt, gamma, beta = 1.0, 400.0, 1.0, 0.01, 0.5, 0.25
    u = v = a = 0.0
    for _ in range(5):
        u_new = (p + m * (u / (beta * dt**2) + v / (beta * dt) + (0.5 / beta - 1.0) * a)) \
            / (k + m / (beta * dt**2))
        a_new = (u_new - u) / (beta * dt**2) - v / (beta * dt) - (0.5 / beta - 1.0) * a
        v = v + dt * ((1.0 - gamma) * a + gamma * a_new)
        u, a = u_new, a_new
    assert _run() == pytest.approx(u, rel=1e-12)
