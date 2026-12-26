try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# SelfCentering kept the history of trials that were tried and abandoned:
# setTrialStrain changed the trial activation, upper and lower points and the
# slip strain without first setting them back to their committed values, a
# trial at the committed strain returned early with the previous trial's
# stress, and revertToLastCommit restored only strain, stress and tangent. A
# Newton iteration that overshot into an activation branch therefore moved the
# flag for good, and two algorithms that both converged gave different paths.
#
# The checks:
# - a committed cyclic strain path gives the same stress and tangent at every
#   step with and without rejected trials before each step (far in tension, far
#   in compression, back at the committed strain);
# - the first loading is the closed form: k1 up to the activation stress, then
#   k2.

K1, K2, ACT, BETA = 2.0e5, 2.0e4, 400.0, 0.8
PARAMETERS = [
   (K1, K2, ACT, BETA),
   (K1, K2, ACT, 0.5, 0.0, 0.0, 0.03, 0.1),        # with bearing
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _material_path(params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial('SelfCentering', 1, *params)
   ops.testUniaxialMaterial(1)
   out, committed = [], 0.0
   for e in strains:
      if rejected is not None:
         for r in (rejected, -rejected, committed):
            ops.setTrialStrain(r)
      ops.setStrain(e)   # the converged trial and its commit
      out.append((ops.getStress(), ops.getTangent()))
      committed = e
   ops.wipe()
   return out


@pytest.mark.parametrize('params', PARAMETERS, ids=['flag', 'flag-bearing'])
def test_rejected_trials_leave_no_trace(params):
   strains = _path(0.02)
   plain = _material_path(params, strains)
   tried = _material_path(params, strains, rejected=0.06)
   scale = max(abs(s) for s, _ in plain)
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-12 * scale, (step, s0, s1)
      assert t1 == pytest.approx(t0, rel=1e-12), (step, t0, t1)


def test_the_first_loading_is_the_flag_shape_closed_form():
   eps_act = ACT / K1
   strains = [0.5 * eps_act, eps_act, 3.0 * eps_act, 10.0 * eps_act]
   out = _material_path((K1, K2, ACT, BETA), strains)
   for e, (s, t) in zip(strains, out):
      expected = K1 * e if e <= eps_act else ACT + K2 * (e - eps_act)
      assert s == pytest.approx(expected, rel=1e-12), (e, s, expected)

