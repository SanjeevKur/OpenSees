try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Steel01 with isotropic hardening (a1-a4): the stress must not depend on how a
# load reversal is cut into steps.
#
# A load reversal happens at the committed strain, at the start of a step, so
# the band that applies to the whole step is the one the reversal sets. The
# compression bound after loading to eps_max (with eps_min the last minimum) is
#
#     sigma = b E0 eps - shiftN fy (1 - b),
#     shiftN = 1 + a1 ((eps_max - eps_min) / (2 a2 eps_y))^0.8,
#
# and the tension bound after reversing from eps_min is
#
#     sigma = b E0 eps + shiftP fy (1 - b),
#     shiftP = 1 + a3 ((eps_max - eps_min) / (2 a4 eps_y))^0.8.
#
# The first step after a reversal already lies on the band the reversal sets.
# When that step reaches the opposite edge (one step, or the first of a few
# large ones), its stress must be on the widened edge; later steps of the same
# leg return to it in any case, so every step is compared, not only the last.
# The default a1 = a3 = 0 has no shift and is a control. Steel01Thermal at
# ambient temperature carries the same code.

FY, E0, B = 420.0, 2.0e5, 0.01
EPSY = FY / E0

HARDENING = [(0.05, 5.0, 0.05, 5.0), (0.2, 2.0, 0.2, 2.0), (0.2, 1.0, 0.1, 1.0), (0.0, 1.0, 0.0, 1.0)]
AMPLITUDES = [0.005, 0.010, 0.030]
STEPS = [1, 2, 3, 5, 20]


def _shift(a, a_scale, strain_range):
   return 1.0 + a * (strain_range / (2.0 * a_scale * EPSY)) ** 0.8


def _band_rule(path, a):
   """The stress at every strain of the path by the band rule above, written
   from the rule: at a reversal (an increment of the opposite sign to the last
   one, at the committed strain) record the extreme and set the shift of the
   edge being approached, then clip the elastic trial to the band."""
   a1, a2, a3, a4 = a
   eps_c, sig_c, eps_max, eps_min, shift_p, shift_n, loading = 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0
   stresses = []
   for eps in path:
      d = eps - eps_c
      if d > 0.0 and loading == -1:
         eps_min = min(eps_min, eps_c)
         shift_p = _shift(a3, a4, eps_max - eps_min)
      if d < 0.0 and loading == 1:
         eps_max = max(eps_max, eps_c)
         shift_n = _shift(a1, a2, eps_max - eps_min)
      if d != 0.0:
         loading = 1 if d > 0.0 else -1
      upper = B * E0 * eps + shift_p * FY * (1.0 - B)
      lower = B * E0 * eps - shift_n * FY * (1.0 - B)
      sig = max(lower, min(upper, sig_c + E0 * d))
      stresses.append(sig)
      eps_c, sig_c = eps, sig
   return stresses


def _material_path(material, a, path):
   ops.wipe()
   ops.uniaxialMaterial(material, 1, FY, E0, B, *a)
   ops.testUniaxialMaterial(1)
   stresses = []
   for eps in path:
      ops.setStrain(eps)
      stresses.append(ops.getStress())
   ops.wipe()
   return stresses


@pytest.mark.parametrize('material', ['Steel01', 'Steel01Thermal'])
@pytest.mark.parametrize('a', HARDENING)
@pytest.mark.parametrize('amplitude', AMPLITUDES)
@pytest.mark.parametrize('n', STEPS)
def test_a_reversal_gives_the_band_whatever_the_number_of_steps(material, a, amplitude, n):
   # 0 -> +A in one step, -> -A in n steps, -> +A in n steps, -> -A in n steps
   A = amplitude
   down = [A - 2.0 * A * k / n for k in range(1, n + 1)]
   up = [-A + 2.0 * A * k / n for k in range(1, n + 1)]
   path = [A] + down + up + down
   stresses = _material_path(material, a, path)
   for step, (s, expected) in enumerate(zip(stresses, _band_rule(path, a))):
      assert s == pytest.approx(expected, rel=1e-12, abs=1e-9 * FY), (step, path[step])

   s_first_down = stresses[n]
   s_up = stresses[2 * n]
   s_second_down = stresses[3 * n]

   a1, a2, a3, a4 = a
   # first reversal: eps_max = A, eps_min = 0 (the initial value)
   expected_first_down = B * E0 * (-A) - _shift(a1, a2, A) * FY * (1.0 - B)
   # second reversal: eps_max = A, eps_min = -A
   expected_up = B * E0 * A + _shift(a3, a4, 2.0 * A) * FY * (1.0 - B)
   # third reversal: the extremes are unchanged
   expected_second_down = B * E0 * (-A) - _shift(a1, a2, 2.0 * A) * FY * (1.0 - B)

   assert s_first_down == pytest.approx(expected_first_down, rel=1e-12)
   assert s_up == pytest.approx(expected_up, rel=1e-12)
   assert s_second_down == pytest.approx(expected_second_down, rel=1e-12)


# DDM at a reversal step that lands on the bound. A truss of unit length and
# area under load control: up to +72 in small steps, then to -200 in ONE step
# (the reversal step reaches the compression bound), then to +400 in one step,
# then on to +420 in small steps. The displacement at each load has a closed
# form on the bounds, and DDM must equal central finite differences at every
# step, including the two one-step reversals, for all seven parameters.
# (Unloading from a bound in small steps is covered by
# steel01_ddm_isotropic_check.tcl.)

DDM_NOMINAL = {'fy': 50.5, 'E': 20000.0, 'b': 0.01, 'a1': 0.2, 'a2': 2.0, 'a3': 0.2, 'a4': 2.0}
DDM_NAMES = list(DDM_NOMINAL)
FD_STEP = 1.0e-6
RELATIVE_TOLERANCE = 1.0e-5
ABSOLUTE_FLOOR = 1.0e-7


def _load_values():
   values = [0.0]
   values += [72.0 * k / 18 for k in range(1, 19)]     # to +72 in 18 steps
   # One-step reversals that end on the widened bound. (A load that the
   # elastic unloading reaches before the bound would end the step elastic, and
   # Newton started from the plastic tangent b E cycles on such a step.)
   values += [-200.0]                                  # one-step reversal onto the bound
   values += [400.0]                                   # one-step reversal onto the bound
   values += [400.0 + 20.0 * k / 5 for k in range(1, 6)]      # on to +420 in 5 steps
   return values


def _truss(p, sens_name=None):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   ops.node(1, 0.0)
   ops.node(2, 1.0)
   ops.fix(1, 1)
   ops.uniaxialMaterial('Steel01', 1, p['fy'], p['E'], p['b'], p['a1'], p['a2'], p['a3'], p['a4'])
   ops.element('Truss', 1, 1, 2, 1.0, 1)
   values = _load_values()
   ops.timeSeries('Path', 1, '-dt', 1.0, '-useLast', '-values', *values)
   ops.pattern('Plain', 1, 1)
   ops.load(2, 1.0)
   ops.constraints('Plain')
   ops.numberer('Plain')
   ops.system('BandGeneral')
   ops.test('NormUnbalance', 1.0e-12, 50, 0)
   # Plain Newton started from the plastic tangent cycles between two states
   # when it unloads from a bound (piecewise-linear response); the line search
   # converges, and it forms the current tangent at every iteration, which
   # the sensitivity solve reuses (as in steel01_ddm_isotropic_check.tcl)
   ops.algorithm('NewtonLineSearch', '-type', 'Bisection', '-tol', 0.8, '-maxIter', 20,
                 '-minEta', 0.001, '-maxEta', 10.0)
   ops.integrator('LoadControl', 1.0)
   ops.analysis('Static')
   if sens_name is not None:
      ops.parameter(1, 'element', 1, sens_name)
      ops.sensitivityAlgorithm('-computeAtEachStep')
   u, du = [], []
   for step in range(1, len(values)):
      assert ops.analyze(1) == 0, f'step {step}'
      u.append(ops.nodeDisp(2, 1))
      if sens_name is not None:
         du.append(ops.sensNodeDisp(2, 1, 1))
   ops.wipe()
   return u, du


def test_the_one_step_reversals_reach_the_widened_band():
   p = DDM_NOMINAL
   u, _ = _truss(p)
   fy, E, b = p['fy'], p['E'], p['b']
   epsy = fy / E
   shift = lambda a, a_scale, r: 1.0 + a * (r / (2.0 * a_scale * epsy)) ** 0.8
   eps_max = (72.0 - fy * (1.0 - b)) / (b * E)
   shift_n = shift(p['a1'], p['a2'], eps_max - 0.0)
   eps_min = (-200.0 + shift_n * fy * (1.0 - b)) / (b * E)
   shift_p = shift(p['a3'], p['a4'], eps_max - eps_min)
   assert u[17] == pytest.approx(eps_max, rel=1e-12)
   assert u[18] == pytest.approx(eps_min, rel=1e-12)
   assert u[19] == pytest.approx((400.0 - shift_p * fy * (1.0 - b)) / (b * E), rel=1e-12)
   assert u[24] == pytest.approx((420.0 - shift_p * fy * (1.0 - b)) / (b * E), rel=1e-12)


@pytest.mark.parametrize('name', DDM_NAMES)
def test_ddm_equals_finite_differences_through_one_step_reversals(name):
   p0 = DDM_NOMINAL[name]
   h = FD_STEP * abs(p0)
   _, ddm = _truss(DDM_NOMINAL, name)
   u_plus, _ = _truss(dict(DDM_NOMINAL, **{name: p0 + h}))
   u_minus, _ = _truss(dict(DDM_NOMINAL, **{name: p0 - h}))
   fd = [(up - um) / (2.0 * h) for up, um in zip(u_plus, u_minus)]
   floor = ABSOLUTE_FLOOR * max(abs(x) for x in fd)
   for step, (d, f) in enumerate(zip(ddm, fd), start=1):
      assert abs(d - f) <= RELATIVE_TOLERANCE * abs(f) + floor, (name, step, d, f)
