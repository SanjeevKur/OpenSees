"""Beam element loads in the force-interpolating elements, against closed forms.

forceBeamColumn, forceBeamColumnCBDI, forceBeamColumnCSBDI and mixedBeamColumn
take their element loads from one implementation (BeamElementLoads). These
tests check every load type in every element, 2d and 3d, in y and in z, with and
without shear flexibility, against an oracle that shares no code with OpenSees:

- a cantilever's tip deflection by virtual work, delta = int(M m / EI + V v / GAs),
- a fixed-fixed beam's end moments from the two compatibility conditions,

both evaluated from the statics of the load and integrated with the element's
Lobatto points (computed here). A force-based element is in exact equilibrium at
its integration points, so it must reproduce these to round-off. Where the
integrand is smooth (uniform and whole-length trapezoidal loads) the oracle also
equals the textbook closed form (w L^4/8EI + w L^2/2GAs, w L^2/12), which is
checked too. The y/z symmetry of a section with Iy = Iz is a second check in 3d.

G = 8e7 is a realistic shear stiffness, G = 5e5 a moderate one; G = 5e3 (shear
deflection about 30 % of the span) is kept only as a robustness case.
"""

import math

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops


E, A, I, J = 200.0e6, 0.02, 4.0e-4, 8.0e-4
# Small loads: CBDI/CSBDI keep large-displacement terms inside the element, so their
# converged answer differs from linear theory by a relative amount that grows with the
# load squared (measured, CSBDI 2d, G = 5e5: 1.25e-8 at w = 0.1, 1.25e-10 at w = 0.01,
# 1.25e-12 at w = 0.001). With these loads it is about 1e-10, while a load of the wrong
# sign or a dropped load changes the answer by a relative amount that does not depend
# on the load's size (CBDI's y point load: -10.85 % at every w).
L, W, P, MZ = 4.0, 0.01, 0.03, 0.005
NPTS = 5

FORCE_ELEMENTS = ["forceBeamColumn", "forceBeamColumnCBDI", "forceBeamColumnCSBDI"]
LOADS = ["uniform", "point", "partial", "trapezoid", "trapezoid_whole"]
REL = {"forceBeamColumn": 1e-10, "forceBeamColumnCBDI": 1e-8,
       "forceBeamColumnCSBDI": 1e-8, "mixedBeamColumn": 1e-10}


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


# ---------------------------------------------------------------- the oracle

def lobatto(n):
    """Gauss-Lobatto points and weights on [0, 1] (weights sum to 1)."""
    def legendre(k, t):                 # P_k(t) and P_{k-1}(t)
        p0, p1 = 1.0, t
        for j in range(2, k + 1):
            p0, p1 = p1, ((2 * j - 1) * t * p1 - (j - 1) * p0) / j
        return p1, p0

    k = n - 1
    pts = [-1.0]
    for i in range(1, n - 1):
        t = -math.cos(math.pi * i / k)  # Chebyshev-Lobatto start
        for _ in range(100):
            # interior points are the roots of P'_k; Newton with P'_k and P''_k
            # from (1 - t^2) P'_k = k (P_{k-1} - t P_k) and the Legendre equation
            p, pm = legendre(k, t)
            dp = k * (pm - t * p) / (1 - t * t)
            d2p = (2 * t * dp - k * (k + 1) * p) / (1 - t * t)
            step = dp / d2p
            t -= step
            if abs(step) < 1e-16:
                break
        pts.append(t)
    pts.append(1.0)
    wts = [2.0 / (n * k * legendre(k, t)[0] ** 2) for t in pts]
    return [(t + 1) / 2 for t in pts], [w / 2 for w in wts]


def load_segments(load):
    """The load as a list of (a, b, qa, qb) intensity pieces (downward), or a point load."""
    if load == "uniform":
        return [(0.0, L, W, W)]
    if load == "partial":
        return [(0.2 * L, 0.7 * L, W, W)]
    if load == "trapezoid":
        return [(0.2 * L, 0.7 * L, W, 2 * W)]
    if load == "trapezoid_whole":
        return [(0.0, L, W, 2 * W)]
    raise ValueError(load)


def _int_poly_times(a, b, qa, qb, lo, x):
    """int_lo^b q(s) (s - x) ds and int_lo^b q(s) ds for q linear from qa at a to qb at b."""
    if lo >= b:
        return 0.0, 0.0
    lo = max(lo, a)
    k = (qb - qa) / (b - a)
    c0 = qa - k * a                     # q(s) = c0 + k s

    def F(s):                           # antiderivative of (c0 + k s)(s - x)
        return c0 * (s * s / 2 - x * s) + k * (s ** 3 / 3 - x * s * s / 2)

    def G(s):                           # antiderivative of (c0 + k s)
        return c0 * s + k * s * s / 2
    return F(b) - F(lo), G(b) - G(lo)


def cantilever_section_forces(load, x):
    """Hogging moment H and shear S (both positive for a downward load) at x, cantilever free at L."""
    if load == "point":
        a = 0.3 * L
        return (P * (a - x), P) if x <= a else (0.0, 0.0)
    H = S = 0.0
    for a, b, qa, qb in load_segments(load):
        h, s = _int_poly_times(a, b, qa, qb, x, x)
        H += h
        S += s
    return H, S


def cantilever_tip(load, GAs, npts=NPTS):
    """Downward tip deflection by virtual work, integrated at the element's Lobatto points."""
    xs, ws = lobatto(npts)
    d = 0.0
    for xi, wi in zip(xs, ws):
        x = xi * L
        H, S = cantilever_section_forces(load, x)
        d += wi * L * (H * (L - x) / (E * I) + (S / GAs if GAs else 0.0))
    return d


def simply_supported_forces(load, x):
    """Sagging moment and shear (V = dM/dx) of the simply supported beam at x, downward load."""
    if load == "point":
        a = 0.3 * L
        RI = P * (1 - a / L)
        return (RI * x, RI) if x <= a else (RI * x - P * (x - a), RI - P)
    RI = 0.0
    for a, b, qa, qb in load_segments(load):
        m_about_J, total = _int_poly_times(a, b, qa, qb, a, L)   # int q (s - L) ds, int q ds
        RI += -m_about_J / L
    M = RI * x
    V = RI
    for a, b, qa, qb in load_segments(load):
        if x <= a:
            continue
        hi = min(x, b)
        # int_a^hi q(s) (x - s) ds and int_a^hi q(s) ds
        k = (qb - qa) / (b - a)
        c0 = qa - k * a

        def F(s):
            return c0 * (x * s - s * s / 2) + k * (x * s * s / 2 - s ** 3 / 3)

        def G(s):
            return c0 * s + k * s * s / 2
        M -= F(hi) - F(a)
        V -= G(hi) - G(a)
    return M, V


def fixed_end_moments(load, GAs, npts=NPTS):
    """End moments (sagging-positive) of a fixed-fixed beam: rotations at both ends zero."""
    xs, ws = lobatto(npts)
    f = [[0.0, 0.0], [0.0, 0.0]]
    r = [0.0, 0.0]
    for xi, wi in zip(xs, ws):
        x = xi * L
        M0, V0 = simply_supported_forces(load, x)
        bm = (1 - xi, xi)               # M = M0 + (1-xi) MI + xi MJ
        bv = (-1 / L, 1 / L)            # V = V0 + (MJ - MI)/L
        cs = 1 / GAs if GAs else 0.0
        for i in range(2):
            r[i] -= wi * L * (bm[i] * M0 / (E * I) + bv[i] * V0 * cs)
            for j in range(2):
                f[i][j] += wi * L * (bm[i] * bm[j] / (E * I) + bv[i] * bv[j] * cs)
    det = f[0][0] * f[1][1] - f[0][1] * f[1][0]
    MI = (r[0] * f[1][1] - f[0][1] * r[1]) / det
    MJ = (f[0][0] * r[1] - f[1][0] * r[0]) / det
    return MI, MJ


# ---------------------------------------------------------------- the model

def build(element, ndm, G, support):
    """One element from node 1 (x=0) to node 2 (x=L). support: 'cantilever' or 'fixed'."""
    if ndm == 2:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, L, 0.0)
        ops.fix(1, 1, 1, 1)
        if support == "fixed":
            ops.fix(2, 0, 1, 1)          # axial left free: no axial load
        ops.geomTransf("Linear", 1)
        if G:
            ops.section("Elastic", 1, E, A, I, G, 1.0)
        else:
            ops.section("Elastic", 1, E, A, I)
    else:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(1, 0.0, 0.0, 0.0)
        ops.node(2, L, 0.0, 0.0)
        ops.fix(1, 1, 1, 1, 1, 1, 1)
        if support == "fixed":
            ops.fix(2, 0, 1, 1, 1, 1, 1)
        ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)   # local y = global Y, local z = global Z
        if G:
            ops.section("Elastic", 1, E, A, I, I, G, J, 1.0, 1.0)
        else:
            ops.section("Elastic", 1, E, A, I, I, 8.0e7, J)
    ops.beamIntegration("Lobatto", 1, 1, NPTS)
    ops.element(element, 1, 1, 2, 1, 1)


def apply_load(ndm, load, direction):
    """eleLoad, downward (negative local y or z)."""
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    if load == "moment":
        ops.eleLoad("-ele", 1, "-type", "-beamUniformMoment", MZ)
        return
    if load == "point":
        if ndm == 2:
            args = ["-beamPoint", -P, 0.3]
        else:
            args = ["-beamPoint", -P if direction == "y" else 0.0, -P if direction == "z" else 0.0, 0.3]
        ops.eleLoad("-ele", 1, "-type", *args)
        return
    (a, b, qa, qb), = load_segments(load)
    aL, bL = a / L, b / L
    y, z = (1.0, 0.0) if direction == "y" else (0.0, 1.0)
    if load == "uniform":
        # Beam2dUniformLoad / Beam3dUniformLoad: the parser makes a partial-load class
        # when more than the start values are given, even for aL = 0, bL = 1
        args = ["-beamUniform", -qa] if ndm == 2 else ["-beamUniform", -qa * y, -qa * z]
    elif ndm == 2:
        args = ["-beamUniform", -qa, 0.0, aL, bL, -qb, 0.0]
    else:
        args = ["-beamUniform", -qa * y, -qa * z, 0.0, aL, bL, -qb * y, -qb * z, 0.0]
    ops.eleLoad("-ele", 1, "-type", *args)


def solve():
    ops.system("BandGen")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0


def tip(ndm, direction):
    return -ops.nodeDisp(2, 2 if (ndm == 2 or direction == "y") else 3)


def end_moments(ndm, direction):
    ops.reactions()
    if ndm == 2:
        dof = 3
    else:
        dof = 6 if direction == "y" else 5
    return ops.nodeReaction(1, dof), ops.nodeReaction(2, dof)


CASES = [(2, "y"), (3, "y"), (3, "z")]


def _check(value, expected, rel):
    # purely relative: no expected value here is zero
    assert value == pytest.approx(expected, rel=rel, abs=0.0), (value, expected)


# ---------------------------------------------------------------- the oracle itself

def test_oracle_against_textbook_closed_forms():
    GAs = 5.0e5 * A
    assert cantilever_tip("uniform", 0.0) == pytest.approx(W * L**4 / (8 * E * I), rel=1e-13)
    assert cantilever_tip("uniform", GAs) == pytest.approx(
        W * L**4 / (8 * E * I) + W * L**2 / (2 * GAs), rel=1e-13)
    # w at the support rising to 2w at the free end: uniform w plus a triangle 0 -> w that
    # peaks at the free end (11 w L^4/120EI; shear int_0^L w (L^2 - x^2)/2L dx = w L^2/3);
    # the integrands are polynomials of degree <= 5, exact for Lobatto 5
    exact = (W * L**4 / (8 * E * I) + 11 * W * L**4 / (120 * E * I)
             + (W * L**2 / 2 + W * L**2 / 3) / GAs)
    assert cantilever_tip("trapezoid_whole", GAs) == pytest.approx(exact, rel=1e-13)
    MI, MJ = fixed_end_moments("uniform", 0.0)
    assert MI == pytest.approx(-W * L**2 / 12, rel=1e-13)
    assert MJ == pytest.approx(-W * L**2 / 12, rel=1e-13)
    # w -> 2w fixed-fixed: |MI| = 7 w L^2/60 ... exact EB values for w(1 + x/L)
    MI, MJ = fixed_end_moments("trapezoid_whole", 0.0)
    assert MI == pytest.approx(-(W * L**2 / 12 + W * L**2 / 30), rel=1e-12)
    assert MJ == pytest.approx(-(W * L**2 / 12 + W * L**2 / 20), rel=1e-12)
    # discontinuous loads converge to the continuous closed form as points are added
    a = 0.3 * L
    point_exact = P * a**2 * (3 * L - a) / (6 * E * I)
    assert cantilever_tip("point", 0.0, npts=40) == pytest.approx(point_exact, rel=1e-2)


# ---------------------------------------------------------------- the elements

@pytest.mark.parametrize("ndm,direction", CASES)
@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("G", [None, 8.0e7, 5.0e5])
@pytest.mark.parametrize("element", FORCE_ELEMENTS)
def test_cantilever_tip(element, G, load, ndm, direction):
    build(element, ndm, G, "cantilever")
    apply_load(ndm, load, direction)
    solve()
    _check(tip(ndm, direction), cantilever_tip(load, G * A if G else 0.0), REL[element])


@pytest.mark.parametrize("ndm,direction", CASES)
@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("G", [None, 8.0e7, 5.0e5])
@pytest.mark.parametrize("element", FORCE_ELEMENTS)
def test_fixed_fixed_end_moments(element, G, load, ndm, direction):
    build(element, ndm, G, "fixed")
    apply_load(ndm, load, direction)
    solve()
    MI, MJ = fixed_end_moments(load, G * A if G else 0.0)
    RI, RJ = end_moments(ndm, direction)
    _check(abs(RI), abs(MI), REL[element])
    _check(abs(RJ), abs(MJ), REL[element])


@pytest.mark.parametrize("ndm,direction", CASES)
@pytest.mark.parametrize("load", LOADS)
def test_mixed_cantilever_tip(load, ndm, direction):
    # mixedBeamColumn carries no shear rows: Euler-Bernoulli only
    build("mixedBeamColumn", ndm, None, "cantilever")
    apply_load(ndm, load, direction)
    solve()
    _check(tip(ndm, direction), cantilever_tip(load, 0.0), REL["mixedBeamColumn"])


@pytest.mark.parametrize("ndm,direction", CASES)
@pytest.mark.parametrize("load", LOADS)
def test_mixed_fixed_fixed_end_moments(load, ndm, direction):
    build("mixedBeamColumn", ndm, None, "fixed")
    apply_load(ndm, load, direction)
    solve()
    MI, MJ = fixed_end_moments(load, 0.0)
    RI, RJ = end_moments(ndm, direction)
    _check(abs(RI), abs(MI), REL["mixedBeamColumn"])
    _check(abs(RJ), abs(MJ), REL["mixedBeamColumn"])


@pytest.mark.parametrize("G", [None, 8.0e7, 5.0e5])
@pytest.mark.parametrize("element", FORCE_ELEMENTS + ["mixedBeamColumn"])
def test_uniform_moment_cantilever(element, G):
    # A cantilever under a distributed moment m carries M = m (L - x) and no shear, so
    # its tip deflection m L^3 / 3EI does not depend on the shear stiffness. A load shear
    # of the wrong sign against the element's own shear makes it depend on G.
    if element == "mixedBeamColumn" and G:
        pytest.skip("mixedBeamColumn carries no shear rows")
    build(element, 2, G, "cantilever")
    apply_load(2, "moment", "y")
    solve()
    xs, ws = lobatto(NPTS)
    expected = sum(w * L * MZ * (L - x * L) ** 2 / (E * I) for x, w in zip(xs, ws))
    assert expected == pytest.approx(MZ * L**3 / (3 * E * I), rel=1e-13)
    _check(abs(ops.nodeDisp(2, 2)), expected, REL[element])


@pytest.mark.parametrize("load", LOADS)
@pytest.mark.parametrize("element", FORCE_ELEMENTS + ["mixedBeamColumn"])
def test_y_z_symmetry(element, load):
    # a section with Iy = Iz must deflect the same under the same load in y and in z
    G = None if element == "mixedBeamColumn" else 5.0e5
    results = []
    for direction in ("y", "z"):
        ops.wipe()
        build(element, 3, G, "cantilever")
        apply_load(3, load, direction)
        solve()
        results.append(tip(3, direction))
    _check(results[1], results[0], REL[element])


@pytest.mark.parametrize("ndm,direction", CASES)
@pytest.mark.parametrize("load", ["point", "partial", "trapezoid"])
@pytest.mark.parametrize("element", FORCE_ELEMENTS)
def test_plastic_deformation_zero_for_elastic_section(element, load, ndm, direction):
    # plasticDeformation = v - f q - v0, where v0 are the deformations the element loads
    # cause in the basic system: zero for an elastic section only if v0 is built with the
    # same shear convention as the element's own state determination
    build(element, ndm, 5.0e5, "fixed")
    apply_load(ndm, load, direction)
    solve()
    # the scale is the load's own rotation, w L^3/EI (8e-6); a v0 of the wrong shear sign
    # leaves end rotations of 1.3e-7 here, while round-off and CBDI's second-order axial
    # term stay below 1e-13
    vp = ops.eleResponse(1, "plasticDeformation")
    assert max(abs(v) for v in vp) <= 1.0e-6 * W * L**3 / (E * I), vp


@pytest.mark.parametrize("load", LOADS)
def test_robustness_very_flexible_shear(load):
    # G = 5e3: the shear deflection is about 30 % of the span (robustness only)
    for ndm, direction in CASES:
        ops.wipe()
        build("forceBeamColumn", ndm, 5.0e3, "cantilever")
        apply_load(ndm, load, direction)
        solve()
        _check(tip(ndm, direction), cantilever_tip(load, 5.0e3 * A), REL["forceBeamColumn"])


def _ddm_cantilever_3d(element, direction, parameter, value):
    """3-D cantilever under a uniform load; tip deflection and, if parameter, its DDM derivative."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, L, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.geomTransf("Linear", 1, 0.0, 0.0, 1.0)
    Ev, Av = (value, A) if parameter == "E" else (E, value)
    ops.section("Elastic", 1, Ev, Av, I, I, 8.0e7, J)
    ops.beamIntegration("Lobatto", 1, 1, NPTS)
    ops.element(element, 1, 1, 2, 1, 1)
    apply_load(3, "uniform", direction)
    ops.system("BandGen")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.parameter(1, "element", 1, parameter)
    ops.sensitivityAlgorithm("-computeAtEachStep")
    assert ops.analyze(1) == 0
    dof = 2 if direction == "y" else 3
    return ops.nodeDisp(2, dof), ops.sensNodeDisp(2, dof, 1)


@pytest.mark.parametrize("direction", ["y", "z"])
def test_ddm_sensitivity_to_E_with_uniform_load_3d(direction):
    # d(tip)/dE by DDM against a central finite difference; the closed form is -tip/E.
    # A spurious 0.5 wz L in the z reaction derivative made the z case wrong by 1e8.
    u, ddm = _ddm_cantilever_3d("forceBeamColumn", direction, "E", E)
    h = E * 1.0e-6
    fd = (_ddm_cantilever_3d("forceBeamColumn", direction, "E", E + h)[0]
          - _ddm_cantilever_3d("forceBeamColumn", direction, "E", E - h)[0]) / (2 * h)
    assert fd == pytest.approx(-u / E, rel=1e-6)
    assert ddm == pytest.approx(fd, rel=1e-6)


@pytest.mark.parametrize("direction", ["y", "z"])
@pytest.mark.parametrize("element", ["forceBeamColumn", "forceBeamColumnCBDI"])
def test_ddm_sensitivity_to_A_with_uniform_load_3d(element, direction):
    # The tip deflection under a transverse load does not depend on A: d(tip)/dA = 0.
    # The spurious 0.5 wz L made it -5.3e-6 in z whatever the parameter. (CBDI is checked
    # with A rather than E: its sensitivity to E is wrong for another reason, recorded
    # separately, even without element loads.)
    u, ddm = _ddm_cantilever_3d(element, direction, "A", A)
    assert abs(ddm) <= 1.0e-8 * abs(u) / A, (u, ddm)
