"""A failed step must not leave a factor-once algorithm's factorization in use.

A failed solve: when the factorization inside the system's solve() fails (singular matrix), an in-place solver
(ProfileSPD, BandGeneral, FullGeneral, BandSPD, SparseSYM) leaves its factors, or part of them, in the
matrix storage; an algorithm that keeps its state "formed" skips formTangent() on the next call and the
solver factors that storage as if it were the stiffness. The factor-once algorithm must instead do what
the plain algorithm does: form the matrix again (and report the singular matrix again).

A failed step: after a convergence failure the next attempt (the user's retry, or an adaptive loop) must form the
tangent again, as ModifiedNewton has done since 2023, instead of reusing the factorization that failed.
"""
import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


def _mechanism(system, algorithm):
    """node 1 (fixed) -[k = 0]- node 2 -[k = 2]- node 3: K singular; the self-equilibrated load lies in
    the range of K, so a wrong factorization can 'converge' to a solution of a mechanism."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    for n in (1, 2, 3):
        ops.node(n, 0.0)
    ops.fix(1, 1)
    ops.uniaxialMaterial("Elastic", 1, 0.0)
    ops.uniaxialMaterial("Elastic", 2, 2.0)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.element("zeroLength", 2, 2, 3, "-mat", 2, "-dir", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, -1.0)
    ops.load(3, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system(system)
    ops.test("NormUnbalance", 1.0e-10, 50)
    ops.algorithm(*algorithm)
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


FACTOR_ONCE = [("Linear", "-factorOnce"), ("Newton", "-factorOnce"), ("Newton", "-initial"),
               ("ModifiedNewton", "-factorOnce"), ("ModifiedNewton", "-initial"),
               ("NewtonLineSearch", "-factorOnce"),
               ("KrylovNewton", "-iterate", "noTangent", "-factorOnce"),
               ("ExpressNewton", 2, 1.0, "-factorOnce")]


@pytest.mark.parametrize("system", ["ProfileSPD", "BandGeneral", "UmfPack"])
@pytest.mark.parametrize("algorithm", FACTOR_ONCE, ids=lambda a: " ".join(map(str, a)))
def test_a_failed_factorization_is_not_reused(system, algorithm):
    try:
        _mechanism(system, algorithm)
        codes = [ops.analyze(1) for _ in range(3)]
        assert codes == [-3, -3, -3], "the singular matrix must be reported every time, as without -factorOnce"
        assert ops.nodeDisp(2, 1) == 0.0 and ops.nodeDisp(3, 1) == 0.0
    finally:
        ops.wipe()


def _softening(algorithm):
    """A nonlinear elastic spring whose slope falls 1000, 600, 360, 216: a tangent kept from an earlier
    segment converges ever more slowly and, with 25 iterations, fails at load factor 1.7."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    eps = [-0.01, -0.003, -0.002, -0.001, 0.0, 0.001, 0.002, 0.003, 0.01]
    sig = [-3.472, -1.96, -1.6, -1.0, 0.0, 1.0, 1.6, 1.96, 3.472]
    ops.uniaxialMaterial("ElasticMultiLinear", 1, "-strain", *eps, "-stress", *sig)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormUnbalance", 1.0e-8, 25)
    ops.algorithm(*algorithm)
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")


def _run_with_one_retry(algorithm, steps=25):
    """(load factor reached, displacement, iterations of each first attempt) with the usual script
    pattern: on a failure, try the same step once more."""
    _softening(algorithm)
    first_attempts = []
    for _ in range(steps):
        ok = ops.analyze(1)
        first_attempts.append((ok, ops.testIter()))
        if ok != 0 and ops.analyze(1) != 0:
            break
    return ops.getLoadFactor(1), ops.nodeDisp(2, 1), first_attempts


@pytest.mark.parametrize("algorithm", [("Newton", "-factorOnce"), ("ModifiedNewton", "-factorOnce"),
                                       ("NewtonLineSearch", "-factorOnce")],
                         ids=lambda a: " ".join(a))
def test_a_convergence_failure_forms_the_tangent_again(algorithm):
    try:
        exact = _run_with_one_retry(("Newton",))
        lam, u, attempts = _run_with_one_retry(algorithm)
        assert lam == pytest.approx(exact[0]) and u == pytest.approx(exact[1], rel=1e-8)
        # nothing changes before the first failure: steps 11..16 converge with the kept tangent
        assert [it for ok, it in attempts[10:16]] == [18] * 6
    finally:
        ops.wipe()


@pytest.mark.parametrize("algorithm", [("Newton", "-initial"), ("ModifiedNewton", "-initial")],
                         ids=lambda a: " ".join(a))
def test_an_initial_tangent_is_unchanged_by_a_failure(algorithm):
    """Forming the initial tangent again gives the same matrix: -initial results are unchanged."""
    try:
        lam, u, attempts = _run_with_one_retry(algorithm)
        assert lam == pytest.approx(1.6) and attempts[16] == (-3, 26)
    finally:
        ops.wipe()
