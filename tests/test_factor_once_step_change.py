"""A factored-once matrix must follow the integrator's coefficients.

The effective tangent of a transient step is c1 K + c2 C + c3 M, whose coefficients depend on dt and, for
TRBDF2, alternate from one step to the next. An algorithm with -factorOnce (or -initial, which implies it) keeps
its factorization across steps, so it must form it again when those coefficients change; otherwise a step is
solved with another step's matrix (Newton fails to converge, Linear returns a wrong answer with no error).
"""
import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


def _oscillator(algorithm, integrator=("Newmark", 0.5, 0.25)):
    """A linear spring (k = 400) with a unit mass under a unit step load."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0, "-mass", 1.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Elastic", 1, 400.0)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 50)
    ops.algorithm(*algorithm)
    ops.integrator(*integrator)
    ops.analysis("Transient")


def _halved_step(algorithm):
    """(return code, iterations, displacement) of a step at dt = 0.005 after one at dt = 0.01."""
    _oscillator(algorithm)
    assert ops.analyze(1, 0.01) == 0
    rc = ops.analyze(1, 0.005)
    return rc, ops.testIter(), ops.nodeDisp(2, 1)


FACTOR_ONCE = [("Linear", "-factorOnce"), ("Newton", "-initial"), ("Newton", "-factorOnce"),
               ("ModifiedNewton", "-factorOnce"), ("NewtonLineSearch", "-factorOnce"),
               ("KrylovNewton", "-iterate", "noTangent", "-factorOnce")]


@pytest.mark.parametrize("algorithm", FACTOR_ONCE, ids=lambda a: " ".join(a))
def test_a_new_dt_forms_the_matrix_again(algorithm):
    try:
        exact = _halved_step(("Newton",))[2]
        rc, iterations, displacement = _halved_step(algorithm)
        assert rc == 0
        assert displacement == pytest.approx(exact, rel=1e-10)
        if algorithm[0] != "Linear":
            assert iterations <= 2, "a linear problem converges at once with the right matrix"
    finally:
        ops.wipe()


@pytest.mark.parametrize("algorithm", [("Linear", "-factorOnce"), ("Newton", "-initial")],
                         ids=lambda a: " ".join(a))
def test_trbdf2_sub_steps_form_the_matrix_again(algorithm):
    """TRBDF2 alternates its coefficients at a constant dt."""
    try:
        results = []
        for words in (("Newton",), algorithm):
            _oscillator(words, integrator=("TRBDF2",))
            iterations = []
            for _ in range(20):
                assert ops.analyze(1, 0.01) == 0
                iterations.append(ops.testIter())
            results.append(ops.nodeDisp(2, 1))
            if words[0] == "Newton":
                # a linear problem converges at once with the right matrix; a kept trapezoidal
                # matrix on a backward-difference sub-step converges only slowly
                assert max(iterations) <= 2, iterations
        assert results[1] == pytest.approx(results[0], rel=1e-10)
    finally:
        ops.wipe()


def test_a_new_integrator_forms_the_matrix_again():
    """A new `integrator` command links a new integrator to the same algorithm."""
    try:
        results = []
        for words in (("Linear",), ("Linear", "-factorOnce")):
            _oscillator(words)
            assert ops.analyze(1, 0.01) == 0
            ops.integrator("Newmark", 0.5, 1.0 / 6.0)
            assert ops.analyze(1, 0.01) == 0
            results.append(ops.nodeDisp(2, 1))
        assert results[1] == pytest.approx(results[0], rel=1e-10)
    finally:
        ops.wipe()


@pytest.mark.parametrize("change", ["mass", "rayleigh"])
def test_a_change_of_matrix_data_forms_the_matrix_again(change):
    """A nodal mass or the Rayleigh factors set between steps change the matrix without a
    domain change."""
    try:
        results = []
        for words in (("Linear",), ("Linear", "-factorOnce")):
            _oscillator(words)
            assert ops.analyze(1, 0.01) == 0
            if change == "mass":
                ops.mass(2, 2.0)
            else:
                ops.rayleigh(2.0, 0.0, 0.0, 0.0)
            assert ops.analyze(5, 0.01) == 0
            results.append(ops.nodeDisp(2, 1))
        assert results[1] == pytest.approx(results[0], rel=1e-10)
    finally:
        ops.wipe()


KRYLOV_FACTOR_ONCE = ("KrylovNewton", "-iterate", "noTangent", "-factorOnce")


def test_a_constant_dt_keeps_one_factorization():
    """The matrix is still factored once while nothing changes, and once more for each real
    change (KrylovNewton counts its factorizations: numFact)."""
    try:
        _oscillator(KRYLOV_FACTOR_ONCE)
        assert ops.analyze(10, 0.01) == 0
        assert ops.numFact() == 1, "ten steps at one dt: one factorization"
        assert ops.analyze(10, 0.005) == 0
        assert ops.numFact() == 2, "a new dt: one more, then kept"
        ops.domainChange()
        assert ops.analyze(1, 0.005) == 0
        assert ops.numFact() == 3, "the domainChange command forms it again"
    finally:
        ops.wipe()


def test_setting_unchanged_data_keeps_the_factorization():
    """Setting Rayleigh factors to the values they already have changes nothing."""
    try:
        _oscillator(KRYLOV_FACTOR_ONCE)
        ops.rayleigh(0.1, 0.0, 0.0, 0.0)
        assert ops.analyze(2, 0.01) == 0
        before = ops.numFact()
        ops.rayleigh(0.1, 0.0, 0.0, 0.0)
        assert ops.analyze(2, 0.01) == 0
        assert ops.numFact() == before
    finally:
        ops.wipe()


def test_linear_factor_once_forms_the_matrix_again_after_a_topology_change():
    """A new element must reach Linear's kept factorization."""
    try:
        results = []
        for words in (("Linear",), ("Linear", "-factorOnce")):
            _oscillator(words)
            assert ops.analyze(1, 0.01) == 0
            ops.uniaxialMaterial("Elastic", 2, 600.0)
            ops.element("zeroLength", 2, 1, 2, "-mat", 2, "-dir", 1)
            assert ops.analyze(5, 0.01) == 0
            results.append(ops.nodeDisp(2, 1))
        assert results[1] == pytest.approx(results[0], rel=1e-10)
    finally:
        ops.wipe()


def test_newton_line_search_forms_the_matrix_again_for_a_much_smaller_dt():
    """With a halved step the line search recovers the right increment from a stale matrix; with a
    tenth of the step its correction is limited (minEta), so only the right matrix converges."""
    try:
        results = []
        for words in (("Newton",), ("NewtonLineSearch", "-factorOnce")):
            _oscillator(words)
            assert ops.analyze(1, 0.01) == 0
            assert ops.analyze(1, 0.001) == 0
            results.append((ops.testIter(), ops.nodeDisp(2, 1)))
        assert results[1][0] <= 2
        assert results[1][1] == pytest.approx(results[0][1], rel=1e-10)
    finally:
        ops.wipe()


def _between_steps(words, event, steps_after=5):
    """Displacement after three steps, the event, and steps_after more steps (dt = 0.01)."""
    _oscillator(words)
    assert ops.analyze(3, 0.01) == 0
    event()
    for _ in range(steps_after):
        assert ops.analyze(1, 0.01) == 0
    return ops.nodeDisp(2, 1)


def test_linear_factor_once_forms_the_matrix_again_after_a_new_numberer():
    """A new numberer resizes the system of equations, which clears the matrix."""
    try:
        reference = _between_steps(("Linear",), lambda: ops.numberer("RCM"))
        assert _between_steps(("Linear", "-factorOnce"), lambda: ops.numberer("RCM")) == \
            pytest.approx(reference, rel=1e-10)
    finally:
        ops.wipe()


def test_set_parameter_forms_the_matrix_again():
    """setParameter changes an element's stiffness without Domain::updateParameter."""
    try:
        change = lambda: ops.setParameter("-val", 800.0, "-ele", 1, "E")
        reference = _between_steps(("Linear",), change)
        for words in (("Linear", "-factorOnce"), ("Newton", "-initial")):
            assert _between_steps(words, change) == pytest.approx(reference, rel=1e-10)
    finally:
        ops.wipe()


def _chain(words):
    """Four unit masses on springs (k = 400) in a chain, the last loaded; ArpackSOE needs more than one
    degree of freedom for eigen."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    for n in range(1, 6):
        ops.node(n, 0.0)
    ops.fix(1, 1)
    for n in range(2, 6):
        ops.mass(n, 1.0)
    ops.uniaxialMaterial("Elastic", 1, 400.0)
    for e in range(1, 5):
        ops.element("zeroLength", e, e, e + 1, "-mat", 1, "-dir", 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(5, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-12, 10)
    ops.algorithm(*words)
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")


@pytest.mark.parametrize("eigen_calls", [1, 2])
@pytest.mark.parametrize("words", [("Linear", "-factorOnce"), ("Newton", "-initial")], ids=" ".join)
def test_an_eigen_solve_between_steps_forms_the_matrix_again(words, eigen_calls):
    """eigen (ArpackSOE) assembles and factors K - shift M in the analysis's own system of equations."""
    try:
        results = []
        for w in (("Linear",), words):
            _chain(w)
            assert ops.analyze(3, 0.01) == 0
            for k in range(eigen_calls):
                ops.eigen(1)
                if k + 1 < eigen_calls:
                    assert ops.analyze(1, 0.01) == 0
            for _ in range(5):
                assert ops.analyze(1, 0.01) == 0
            results.append(ops.nodeDisp(5, 1))
        assert results[1] == pytest.approx(results[0], rel=1e-10)
    finally:
        ops.wipe()


@pytest.mark.parametrize("integrator", [("TRBDF3",), ("BackwardEuler",), ("Houbolt",)], ids=" ".join)
def test_a_scheme_whose_coefficients_change_at_a_constant_dt(integrator):
    """TRBDF3 alternates its sub-steps; BackwardEuler and Houbolt start with trapezoidal coefficients."""
    try:
        results = []
        for words in (("Linear",), ("Linear", "-factorOnce")):
            _oscillator(words, integrator)
            assert ops.analyze(20, 0.01) == 0
            results.append(ops.nodeDisp(2, 1))
        assert results[1] == pytest.approx(results[0], rel=1e-10)
    finally:
        ops.wipe()


def test_a_variable_transient_forms_the_matrix_again():
    """VariableTransient chooses each dt itself."""
    try:
        results = []
        for words in (("Linear",), ("Linear", "-factorOnce")):
            _oscillator(words)
            ops.analysis("VariableTransient")
            assert ops.analyze(20, 0.01, 0.001, 0.02, 1) == 0
            results.append(ops.nodeDisp(2, 1))
        assert results[1] == pytest.approx(results[0], rel=1e-10)
    finally:
        ops.wipe()


def test_update_parameter_forms_the_matrix_again():
    try:
        def change():
            ops.parameter(1, "element", 1, "E")
            ops.updateParameter(1, 800.0)
        reference = _between_steps(("Linear",), change)
        assert _between_steps(("Linear", "-factorOnce"), change) == pytest.approx(reference, rel=1e-10)
    finally:
        ops.wipe()


def test_a_new_mass_forms_the_matrix_again_and_the_same_mass_does_not():
    try:
        reference = _between_steps(("Linear",), lambda: ops.mass(2, 2.0))
        assert _between_steps(("Linear", "-factorOnce"), lambda: ops.mass(2, 2.0)) == \
            pytest.approx(reference, rel=1e-10)
        _oscillator(KRYLOV_FACTOR_ONCE)
        assert ops.analyze(2, 0.01) == 0
        before = ops.numFact()
        ops.mass(2, 1.0)  # the mass it already has
        assert ops.analyze(2, 0.01) == 0
        assert ops.numFact() == before
    finally:
        ops.wipe()


def test_modal_damping_forms_the_matrix_again():
    try:
        results = []
        for words in (("Linear",), ("Linear", "-factorOnce")):
            _chain(words)
            assert ops.analyze(3, 0.01) == 0
            ops.eigen(2)
            ops.modalDamping(0.05)
            for _ in range(5):
                assert ops.analyze(1, 0.01) == 0
            results.append(ops.nodeDisp(5, 1))
        assert results[1] == pytest.approx(results[0], rel=1e-10)
    finally:
        ops.wipe()
