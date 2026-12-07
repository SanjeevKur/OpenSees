"""An element load the element cannot apply makes the analysis fail.

Each refused case loads a cantilever (L = 4, node 1 fixed) with an element load
that its element cannot apply:

- dispBeamColumn 3-D with a partial trapezoidal load (it has no partial loads),
- gradientInelasticBeamColumn 2-D and BeamGT with a uniform load (no addLoad),
- forceBeamColumn 3-D and elasticBeamColumn 3-D with beamUniformMoment,
- eleLoad -range over a forceBeamColumn and a zeroLength (2-D).

Before this change every one of them ran to rc = 0. In the first five the load
was missing without a word (the tip did not move). In the -range case the
zeroLength printed a warning and the analysis went on with the beam's load
applied (tip -0.003158), the spring's share silently not. Now analyze() returns
a negative value, every time it is called, and the reactions and reset
commands report the failure as well.

Each refused model has a control: the same model with a load the element does
take. A control must still converge and match the closed form where the element
is exact for it (a force-based element under a uniform load, w L^4 / 8 E I; any
of these elements under a tip load, P L^3 / 3 E I), so the failure comes from the
load and not from the model.
"""

import pathlib
import subprocess
import sys

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E, A, I, J, G = 200.0e6, 0.02, 4.0e-4, 8.0e-4, 8.0e7
L, W, P = 4.0, -10.0, -10.0
UNIFORM_TIP = W * L**4 / (8.0 * E * I)     # -0.004
POINT_TIP = P * L**3 / (3.0 * E * I)       # -0.0026667

REFUSED = [
    "dispBeamColumn3d_trapezoid",
    "gradientInelastic2d_uniform",
    "BeamGT2d_uniform",
    "forceBeamColumn3d_moment",
    "elasticBeamColumn3d_moment",
    "range_beam_zeroLength",
]

# control case, and the tip deflection it must reach (None: only converge and bend down)
CONTROLS = {
    "dispBeamColumn3d_trapezoid": ("dispBeamColumn3d_point", POINT_TIP),
    "gradientInelastic2d_uniform": ("gradientInelastic2d_point", None),
    "BeamGT2d_uniform": ("BeamGT2d_point", None),
    "forceBeamColumn3d_moment": ("forceBeamColumn3d_uniform", UNIFORM_TIP),
    "elasticBeamColumn3d_moment": ("elasticBeamColumn3d_uniform", UNIFORM_TIP),
    "range_beam_zeroLength": ("range_beam_only", None),
}


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


def build(case):
    """Build the cantilever of `case`, its element and its load pattern."""
    element, load = case.rsplit("_", 1)
    if element == "range_beam":         # range_beam_zeroLength, range_beam_only
        element = "range"
    three_d = element.endswith("3d")
    if three_d:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
        ops.section("Elastic", 1, E, A, I, I, G, J)
    else:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.geomTransf("Linear", 1)
        ops.section("Elastic", 1, E, A, I)
    ops.beamIntegration("Lobatto", 1, 1, 5)

    if element == "dispBeamColumn3d":
        ops.element("dispBeamColumn", 1, 1, 2, 1, 1)
    elif element in ("forceBeamColumn3d", "range"):
        ops.element("forceBeamColumn", 1, 1, 2, 1, 1)
    elif element == "elasticBeamColumn3d":
        ops.element("elasticBeamColumn", 1, 1, 2, A, E, G, J, I, I, 1)
    elif element == "gradientInelastic2d":
        ops.element("gradientInelasticBeamColumn", 1, 1, 2, 1, 1, 0.5)
    elif element == "BeamGT2d":
        for tag in (11, 12, 13):
            ops.uniaxialMaterial("Elastic", tag, 1.0e9)
        ops.element("BeamGT", 1, 1, 2, 11, 12, 13, 0.4, 0.4, 0.4, 30.0)
    else:
        raise ValueError(case)
    if element == "range":
        ops.node(3, L, 0.0)
        ops.fix(3, 1, 1, 1)
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.element("zeroLength", 2, 2, 3, "-mat", 1, "-dir", 2)

    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    if load == "point":
        ops.load(2, *((0.0, P, 0.0, 0.0, 0.0, 0.0) if three_d else (0.0, P, 0.0)))
    elif load == "uniform":
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", *((W, 0.0) if three_d else (W,)))
    elif load == "trapezoid":
        ops.eleLoad("-ele", 1, "-type", "-beamUniform",
                    W, 0.0, 0.0, 0.2, 0.8, 2.0 * W, 0.0, 0.0)
    elif load == "moment":
        ops.eleLoad("-ele", 1, "-type", "-beamUniformMoment", 0.0, 0.0, 5.0)
    elif load == "zeroLength":
        ops.eleLoad("-range", 1, 2, "-type", "-beamUniform", W)
    elif load == "only":
        ops.eleLoad("-ele", 1, "-type", "-beamUniform", W)
    else:
        raise ValueError(case)


def add_tip_load_pattern():
    """A second pattern with a supported tip load (2-D models)."""
    ops.pattern("Plain", 2, 1)
    ops.load(2, 0.0, P, 0.0)


def static_analysis(integrator=("LoadControl", 1.0)):
    ops.system("BandGen")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 25)
    ops.algorithm("Newton")
    ops.integrator(*integrator)
    ops.analysis("Static")


@pytest.mark.parametrize("case", REFUSED)
def test_refused_load_fails_the_analysis(case):
    build(case)
    static_analysis()
    assert ops.analyze(1) < 0
    # the step was not committed, and a second attempt is refused again
    assert ops.getTime() == 0.0
    assert ops.analyze(1) < 0


@pytest.mark.parametrize("case", REFUSED)
def test_supported_load_in_the_same_model_still_works(case):
    control, tip = CONTROLS[case]
    build(control)
    static_analysis()
    assert ops.analyze(1) == 0
    v = ops.nodeDisp(2, 2)
    if tip is None:
        assert v < 0.0
    else:
        assert v == pytest.approx(tip, rel=1e-10, abs=0.0)


@pytest.mark.parametrize("case", REFUSED)
def test_reactions_and_reset_report_the_refused_load(case):
    build(case)
    with pytest.raises(Exception):
        ops.reactions()
    with pytest.raises(Exception):
        ops.reset()


@pytest.mark.parametrize("integrator", [
    ("LoadControl", 1.0),
    ("DisplacementControl", 2, 2, -0.001),
    ("ArcLength", 0.001, 1.0),
    ("MinUnbalDispNorm", 0.1),
])
def test_static_integrators_stop_on_the_refused_load(integrator):
    # LoadControl fails in newStep; the others fail first in domainChanged,
    # which forms their reference load by applying the loads at lambda + 1.
    # A supported nodal load sits beside the refused one, so that the reference
    # load is not zero: without it these integrators stopped even before this
    # change ("zero reference load"), and the test could not tell the two apart.
    build("gradientInelastic2d_uniform")
    add_tip_load_pattern()
    static_analysis(integrator)
    assert ops.analyze(1) < 0
    assert ops.getTime() == 0.0


def test_failed_domain_changed_is_redone_by_the_next_analyze():
    # DisplacementControl forms its reference load in domainChanged. When that
    # fails, the analysis must not record the domain as set up: the next analyze
    # has to run domainChanged again (and fail there again), not go on to
    # newStep with an integrator that never found its control degree of freedom.
    # Run in a child process so its messages can be read whatever stream they use.
    script = (
        "import sys\n"
        "sys.path.insert(0, %r)\n"
        "import test_element_load_refused as t\n"
        "t.ops.wipe()\n"
        "t.build('gradientInelastic2d_uniform')\n"
        "t.add_tip_load_pattern()\n"
        "t.static_analysis(('DisplacementControl', 2, 2, -0.001))\n"
        "print('RC', t.ops.analyze(1), t.ops.analyze(1), flush=True)\n"
    ) % str(pathlib.Path(__file__).resolve().parent)
    run = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True)
    out = run.stdout + run.stderr
    rc = [line for line in out.splitlines() if line.startswith("RC")]
    assert rc and all(int(v) < 0 for v in rc[0].split()[1:]), out
    assert out.count("domainChanged failed") == 2, out


def test_refused_step_leaves_load_control_step_size_unchanged():
    # LoadControl scales its step by Jd / (iterations of the last step). A step
    # refused by a load must leave that step size as it was: once the refused
    # load is removed, the next step is the one a run without the refusals takes.
    def first_two_steps(refusals):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.node(3, L, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(3, 1, 1, 1)
        ops.geomTransf("Linear", 1)
        ops.element("elasticBeamColumn", 1, 1, 2, A, E, I, 1)
        ops.uniaxialMaterial("Elastic", 1, 1.0e3)
        ops.element("zeroLength", 2, 2, 3, "-mat", 1, "-dir", 2)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, 0.0, P, 0.0)
        ops.system("BandGen")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-12, 25)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 0.1, 3, 0.001, 1.0)
        ops.analysis("Static")
        assert ops.analyze(1) == 0
        if refusals:
            ops.pattern("Plain", 2, 1)
            ops.eleLoad("-ele", 2, "-type", "-beamUniform", W)
            for _ in range(refusals):
                assert ops.analyze(1) < 0
            ops.remove("loadPattern", 2)
        assert ops.analyze(1) == 0
        return ops.getTime()

    reference = first_two_steps(0)
    assert reference != pytest.approx(0.2)     # the scaling is active (factor != 1)
    assert first_two_steps(3) == reference


def test_transient_analysis_stops_on_the_refused_load():
    # Newmark applies the loads in updateDomain(t, dT)
    build("gradientInelastic2d_uniform")
    ops.mass(2, 1.0, 1.0, 1.0)
    ops.system("BandGen")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 25)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(1, 0.01) < 0
    assert ops.getTime() == 0.0
