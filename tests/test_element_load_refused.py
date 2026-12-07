"""An element load the element cannot apply is refused where it is defined.

Each refused case loads a cantilever (L = 4, node 1 fixed) with an element load
that its element cannot apply:

- dispBeamColumn 3-D with a partial trapezoidal load (it has no partial loads),
- gradientInelasticBeamColumn 2-D and BeamGT with a uniform load (no addLoad),
- forceBeamColumn 3-D and elasticBeamColumn 3-D with beamUniformMoment,
- eleLoad -range over a forceBeamColumn and a zeroLength (2-D).

Before the element-load change every one of them ran to rc = 0. In the first
five the load was missing without a word (the tip did not move). In the -range
case the zeroLength printed a warning and the analysis went on with the beam's
load applied (tip -0.003158), the spring's share silently not. With that change
(the element-load errors fix) analyze failed; with the definition-time check
(Domain::addElementalLoad asks the element, Element::canTakeLoad) the eleLoad
command itself fails, naming the element's class and the load's, and nothing is
added to the pattern. For -range the loads given to the elements before the one
that refuses stay defined; the command fails at the refusing element.

Each refused model has a control: the same model with a load the element does
take. A control must converge and match the closed form where the element is
exact for it (a force-based element under a uniform load, w L^4 / 8 E I; any of
these elements under a tip load, P L^3 / 3 E I), so the refusal comes from the
load and not from the model.

The failure of a refused load inside analyze (the element-load change: each
integrator stops, a failed domainChanged is redone, the transient path stops)
is the guard behind the definition check: ElementalLoad::applyLoad asks the
element again (ElementalLoad::isTakenBy) and refuses with the base addLoad. A
load defined by a script has passed that question already, so these tests get
a refused load into the domain the one way a script still can: a load whose
element was removed and replaced, under the same tag, by an element that cannot
take it, saved to a database and restored into a fresh domain
(LoadPattern::recvSelf adds the loads without Domain::addElementalLoad). That
route rests on `remove element` keeping the element's loads, a recorded defect
(analyzing such a model before the restore uses the removed element); if that
is fixed, the store has to be made another way. LoadControl's step size after
refused steps (a good step first, then refused ones) is not reachable this way:
restoring into a live analysis is itself a recorded crash.
"""

import contextlib
import io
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

# refused case: (how the refusal names the element, the load class it names).
# BeamGT has no getClassType (it prints UnknownMovableObject), so its class tag.
REFUSED = {
    "dispBeamColumn3d_trapezoid": ("DispBeamColumn3d (element 1,", "Beam3dPartialUniformLoad"),
    "gradientInelastic2d_uniform": ("GradientInelasticBeamColumn2d (element 1,", "Beam2dUniformLoad"),
    "BeamGT2d_uniform": ("(element 1, class tag 214)", "Beam2dUniformLoad"),
    "forceBeamColumn3d_moment": ("ForceBeamColumn3d (element 1,", "BeamUniformMoment"),
    "elasticBeamColumn3d_moment": ("ElasticBeam3d (element 1,", "BeamUniformMoment"),
    "range_beam_zeroLength": ("ZeroLength (element 2,", "Beam2dUniformLoad"),
}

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
    """Build the cantilever of `case`, its element and an empty load pattern 1."""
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
    return three_d


def add_load(case, three_d):
    """Give the model of `case` its load (the eleLoad of a refused case raises)."""
    load = case.rsplit("_", 1)[1]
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


def static_analysis():
    ops.system("BandGen")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


@pytest.mark.parametrize("case", sorted(REFUSED))
def test_refused_load_fails_at_eleload(case):
    three_d = build(case)
    err = io.StringIO()
    with contextlib.redirect_stderr(err), pytest.raises(Exception):
        add_load(case, three_d)
    element, load = REFUSED[case]
    assert element in err.getvalue(), err.getvalue()
    assert "cannot take the element load %s" % load in err.getvalue(), err.getvalue()


@pytest.mark.parametrize("case", sorted(REFUSED))
def test_refused_load_is_not_in_the_model(case):
    # the refused load was not added: the model analyzes without it. In the
    # -range case the beam, which comes before the zeroLength, took its load.
    three_d = build(case)
    with contextlib.redirect_stderr(io.StringIO()), pytest.raises(Exception):
        add_load(case, three_d)
    static_analysis()
    assert ops.analyze(1) == 0
    v = ops.nodeDisp(2, 2)
    if case == "range_beam_zeroLength":
        assert v < 0.0
    else:
        assert v == 0.0
    assert ops.analyze(1) == 0     # and a second step too


@pytest.mark.parametrize("case", sorted(REFUSED))
def test_supported_load_in_the_same_model_still_works(case):
    control, tip = CONTROLS[case]
    three_d = build(control)
    add_load(control, three_d)
    static_analysis()
    assert ops.analyze(1) == 0
    v = ops.nodeDisp(2, 2)
    if tip is None:
        assert v < 0.0
    else:
        assert v == pytest.approx(tip, rel=1e-10, abs=0.0)


def test_load_on_a_missing_element_fails_at_eleload():
    build("range_beam_only")
    err = io.StringIO()
    with contextlib.redirect_stderr(err), pytest.raises(Exception):
        ops.eleLoad("-ele", 7, "-type", "-beamUniform", W)
    assert "element 7 does not exist" in err.getvalue(), err.getvalue()


# --- the guard behind the definition check: a refused load restored from a database ---

def restore_refused_model(store, mass=False):
    """Restore a 2-D cantilever whose element 1 carries a load it cannot take.

    The point load was defined on an elasticBeamColumn 1, which was then removed
    and replaced by an ElasticTimoshenkoBeam 1 (it takes only uniform loads; its
    own addLoad refuses others with its own message, so the message shows which
    refusal ran: the guard's names the classes); the model was saved before any
    analysis and is restored into a fresh domain. Pattern 2 holds a supported tip
    load, so the reference load of the path-following integrators is not zero."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.node(3, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.fix(3, 1, 1, 1)
    if mass:
        ops.mass(2, 1.0, 1.0, 1.0)
    ops.geomTransf("Linear", 1)
    ops.element("elasticBeamColumn", 1, 1, 2, A, E, I, 1)
    ops.uniaxialMaterial("Elastic", 1, 1.0e3)
    ops.element("zeroLength", 2, 2, 3, "-mat", 1, "-dir", 2)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamPoint", P, 0.5)
    ops.pattern("Plain", 2, 1)
    ops.load(2, 0.0, P, 0.0)
    ops.remove("element", 1)
    ops.element("ElasticTimoshenkoBeam", 1, 1, 2, E, G, A, I, A, 1)
    ops.database("File", str(store))
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.database("File", str(store))
    with contextlib.redirect_stderr(io.StringIO()):
        ops.restore(1)


def static_setup(integrator=("LoadControl", 1.0)):
    ops.system("BandGen")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 25)
    ops.algorithm("Newton")
    ops.integrator(*integrator)
    ops.analysis("Static")


def test_restored_model_without_the_swap_analyzes(tmp_path):
    # the control of the route: the same store with the beam kept takes its load
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.element("elasticBeamColumn", 1, 1, 2, A, E, I, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.eleLoad("-ele", 1, "-type", "-beamUniform", W)
    ops.database("File", str(tmp_path / "s"))
    ops.save(1)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.database("File", str(tmp_path / "s"))
    ops.restore(1)
    static_setup()
    assert ops.analyze(1) == 0
    assert ops.nodeDisp(2, 2) == pytest.approx(UNIFORM_TIP, rel=1e-10, abs=0.0)


def test_restored_refused_load_fails_the_analysis(tmp_path):
    restore_refused_model(tmp_path / "s")
    assert ops.getEleTags() == [1, 2]
    static_setup()
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        assert ops.analyze(1) < 0
        assert ops.getTime() == 0.0
        assert ops.analyze(1) < 0
    # the guard's refusal (ElementalLoad::applyLoad), not the element's own
    assert ("ElasticTimoshenkoBeam2d (element 1, class tag" in err.getvalue()
            and "cannot take the element load Beam2dPointLoad" in err.getvalue()), err.getvalue()


def test_restored_refused_load_fails_reactions_and_reset(tmp_path):
    restore_refused_model(tmp_path / "s")
    with contextlib.redirect_stderr(io.StringIO()):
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
def test_static_integrators_stop_on_the_refused_load(tmp_path, integrator):
    # LoadControl fails in newStep; the others fail first in domainChanged,
    # which forms their reference load by applying the loads at lambda + 1
    restore_refused_model(tmp_path / "s")
    static_setup(integrator)
    with contextlib.redirect_stderr(io.StringIO()):
        assert ops.analyze(1) < 0
    assert ops.getTime() == 0.0


def test_failed_domain_changed_is_redone_by_the_next_analyze(tmp_path):
    # DisplacementControl forms its reference load in domainChanged. When that
    # fails, the analysis must not record the domain as set up: the next analyze
    # has to run domainChanged again (and fail there again), not go on to
    # newStep with an integrator that never found its control degree of freedom.
    # Run in a child process so its messages can be read whatever stream they use.
    script = (
        "import sys\n"
        "sys.path.insert(0, %r)\n"
        "import test_element_load_refused as t\n"
        "t.restore_refused_model(%r)\n"
        "t.static_setup(('DisplacementControl', 2, 2, -0.001))\n"
        "print('RC', t.ops.analyze(1), t.ops.analyze(1), flush=True)\n"
    ) % (str(pathlib.Path(__file__).resolve().parent), str(tmp_path / "s"))
    run = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True)
    out = run.stdout + run.stderr
    rc = [line for line in out.splitlines() if line.startswith("RC")]
    assert rc and all(int(v) < 0 for v in rc[0].split()[1:]), out
    assert out.count("domainChanged failed") == 2, out


def test_transient_analysis_stops_on_the_refused_load(tmp_path):
    # Newmark applies the loads in updateDomain(t, dT)
    restore_refused_model(tmp_path / "s", mass=True)
    ops.system("BandGen")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 25)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    with contextlib.redirect_stderr(io.StringIO()):
        assert ops.analyze(1, 0.01) < 0
    assert ops.getTime() == 0.0
