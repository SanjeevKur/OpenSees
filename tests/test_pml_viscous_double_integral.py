"""The PML element in 3D with mass proportional damping.

Its equation has the first and the second time integral of the displacement:
    m a + c v + k u + g U + h W = f(t),   U = integral of u,   W = integral of U
h is alphaM times the matrix of the corner regions, zero without alphaM.

The element with one free displacement is compared with this equation, solved here
by Runge-Kutta. The five coefficients are read from the tangent at five time steps:
    m 4/dt^2 + c 2/dt + k + g dt/3 + h dt^2/12
(Newmark 1/2, 1/4 and the element's own 1/12, 1/48).
"""
import math
import subprocess
import sys

import pytest

import opensees as ops

PERIOD, FORCE = 0.05, 100.0
NODES = [(0, 0, -1), (1, 0, -1), (1, 1, -1), (0, 1, -1), (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]


def model(alpha_m, tag=1):
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 9)
    for i, xyz in enumerate(NODES, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, *[0 if (i, dof) == (7, 1) else 1 for dof in range(1, 10)])
    ops.nDMaterial('ElasticIsotropic', 1, 1.0e4, 0.3, 2.0)
    ops.element('PML', tag, *range(1, 9), 1, 1.0, 'General', 0.0, 0.0, 0.0, 1.0, 1.0, -1.0,
                '-alphabeta', 60.0, 60.0)
    ops.rayleigh(alpha_m, 0.0, 0.0, 0.0)
    ops.timeSeries('Trig', 1, 0.0, 1.0e9, PERIOD)
    ops.pattern('Plain', 1, 1)
    ops.load(7, FORCE, *[0.0]*8)
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('FullGeneral')
    ops.test('NormDispIncr', 1.0e-14, 20)
    ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25)
    ops.analysis('Transient')


def tangent(dt):
    assert ops.analyze(1, dt) == 0
    return ops.printA('-ret')[0]


def solve(a, b):
    n = len(b)
    rows = [list(r) + [x] for r, x in zip(a, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(rows[r][i]))
        rows[i], rows[p] = rows[p], rows[i]
        for r in range(n):
            if r != i:
                q = rows[r][i]/rows[i][i]
                rows[r] = [x - q*y for x, y in zip(rows[r], rows[i])]
    return [rows[i][n]/rows[i][i] for i in range(n)]


def coefficients(alpha_m, tags):
    steps = [0.01, 0.02, 0.04, 0.06, 0.08]
    a, b = [], []
    for dt in steps:
        model(alpha_m, next(tags))
        b.append(tangent(dt))
        s = dt/0.04
        a.append([1/s**2, 1/s, 1.0, s, s*s])
    x = solve(a, b)
    d = 0.04
    return x[0]*d*d/4, x[1]*d/2, x[2], x[3]*3/d, x[4]*12/d**2


def exact(coef, end, steps=20000):
    m, c, k, g, h = coef
    w = 2*math.pi/PERIOD

    def rate(t, y):
        W, U, u, v = y
        return (U, u, v, (FORCE*math.sin(w*t) - c*v - k*u - g*U - h*W)/m)

    y, dt = (0.0,)*4, end/steps
    for i in range(steps):
        t = i*dt
        k1 = rate(t, y)
        k2 = rate(t + dt/2, [a + dt/2*b for a, b in zip(y, k1)])
        k3 = rate(t + dt/2, [a + dt/2*b for a, b in zip(y, k2)])
        k4 = rate(t + dt, [a + dt*b for a, b in zip(y, k3)])
        y = tuple(a + dt/6*(p + 2*q + 2*r + s) for a, p, q, r, s in zip(y, k1, k2, k3, k4))
    return y[2]


@pytest.fixture
def tags():
    """New element tags in each model, so that no case depends on the one before."""
    yield iter(range(tags.first, tags.first + 100))
    tags.first += 100
    ops.wipe()


tags.first = 1


# Without the second integral the limit is off by 7e-5, 1.1e-3 and 3.9e-3 at 5, 50 and 200.
@pytest.mark.parametrize('alpha_m', [0.0, 5.0, 50.0, 200.0])
def test_the_response_converges_to_the_equation(alpha_m, tags):
    end = 0.2
    want = exact(coefficients(alpha_m, tags), end)
    errors = []
    for steps in (200, 400, 800):
        model(alpha_m, next(tags))
        assert ops.analyze(steps, end/steps) == 0
        errors.append(abs(ops.nodeDisp(7, 1)/want - 1))
    # second order: half the step, a quarter of the error
    assert errors[0]/errors[1] == pytest.approx(4, rel=0.1)
    assert errors[1]/errors[2] == pytest.approx(4, rel=0.1)


def test_a_new_model_with_the_same_tag_has_its_own_matrices(tags):
    model(5.0, next(tags))
    want = tangent(0.01)
    tag = next(tags)
    model(50.0, tag)
    assert tangent(0.01) != pytest.approx(want, rel=1e-3)
    model(5.0, tag)
    assert tangent(0.01) == pytest.approx(want, rel=1e-12)


def test_new_damping_factors_reach_the_matrices(tags):
    model(50.0, next(tags))
    want = tangent(0.01)
    model(5.0, next(tags))
    tangent(0.01)
    ops.rayleigh(50.0, 0.0, 0.0, 0.0)
    assert tangent(0.01) == pytest.approx(want, rel=1e-12)


def test_an_unknown_material_is_an_error_and_not_a_crash():
    code = '\n'.join([
        'import opensees as ops',
        "ops.model('basic', '-ndm', 3, '-ndf', 9)",
        f'for i, x in enumerate({NODES}, 1): ops.node(i, *map(float, x))',
        'try:',
        "    ops.element('PML', 1, *range(1, 9), 99, 1.0, 'General', 0.0, 0.0, 0.0, 1.0, 1.0, -1.0)",
        'except Exception:',
        "    print('refused')"])
    run = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert run.returncode == 0 and 'refused' in run.stdout
