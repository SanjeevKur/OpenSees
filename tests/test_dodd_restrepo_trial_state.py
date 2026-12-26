try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Dodd_Restrepo restored its history arrays from the committed state before
# every call of the Fortran routine, but not the values the routine writes
# besides them: a trial past the shifted ultimate strain (the rebar fracture
# path) set the true ultimate stress Fpsu to zero for good, and that path
# returns without setting the stress and tangents, which then kept the
# previous call's values. One rejected trial beyond fracture therefore broke
# the bar in the converged response. These values are now committed and
# restored with the arrays, and revertToLastCommit restores the arrays too.
#
# The check: a committed cyclic strain path gives the same stress and tangent
# at every step with and without rejected trials before each step (an
# overshoot of 1.2 and 1.5 times the step followed by a trial on the other
# side, and far trials at 2.5 and 3 times the amplitude, past fracture,
# followed by the committed strain).

MATERIALS = [
   ([420.0, 620.0, 0.01, 0.12, 2.0e5, 0.04, 560.0], 0.03),
   ([500.0, 700.0, 0.012, 0.10, 2.0e5, 0.035, 620.0], 0.03),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial('Dodd_Restrepo', 1, *params)
   ops.testUniaxialMaterial(1)
   out, committed = [], 0.0
   for e in strains:
      d = e - committed
      if isinstance(rejected, str):
         far = float(rejected) * max(abs(x) for x in strains)
         trials = (far, -far, committed)
      elif rejected is not None:
         trials = (committed + rejected * d, committed - 0.5 * d)
      else:
         trials = ()
      for r in trials:
         ops.setTrialStrain(r)
      ops.setStrain(e)   # the converged trial and its commit
      out.append((ops.getStress(), ops.getTangent()))
   ops.wipe()
   return out


@pytest.mark.parametrize('rejected', [1.2, 1.5, '2.5', '3.0'])
@pytest.mark.parametrize('params,amp', MATERIALS)
def test_rejected_trials_leave_no_trace(params, amp, rejected):
   strains = _path(amp)
   plain = _run(params, strains)
   tried = _run(params, strains, rejected)
   scale = max(abs(s) for s, _ in plain)
   tscale = max(abs(t) for _, t in plain)
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-9 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-9 * tscale, (step, t0, t1)
