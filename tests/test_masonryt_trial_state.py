try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Masonryt restored most of its history from the committed state at the start
# of a trial, but not the tension history (the largest tensile strain reached
# and its state flag), nor the stress and tangent, which two cases of the
# state determination leave unset; and a trial wrote the committed area.
# A Newton iteration that overshot into tension and came back therefore changed
# the converged response. Every trial now starts with revertToLastCommit, and
# the area is committed only by commitState.
#
# The check: a committed cyclic strain path gives the same stress and tangent
# at every step with and without rejected trials before each step (an
# overshoot of 1.2 and 1.5 times the step followed by a trial on the other
# side, and far trials at 3 times the amplitude followed by the committed
# strain).

MATERIALS = [
   ([-4.0, 0.2, -0.002, -0.006, 0.0002, 4000.0, 1.0, 1.0, 1.0, -0.002, -0.006, 0.3, 0.2, 1.5, 0.6, 1.5, 0.5, 1.1, 1.5,
     1.0, 1.0], 0.003),
   ([-5.0, 0.3, -0.0025, -0.007, 0.0003, 5000.0, 1.0, 1.0, 1.0, -0.002, -0.006, 0.3, 0.2, 1.5, 0.6, 1.5, 0.5, 1.1, 1.5,
     1.0, 1.0], 0.003),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial('Masonryt', 1, *params)
   ops.testUniaxialMaterial(1)
   out, committed = [], 0.0
   for e in strains:
      d = e - committed
      if rejected == 'far':
         trials = (3.0 * max(abs(x) for x in strains), -3.0 * max(abs(x) for x in strains), committed)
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


@pytest.mark.parametrize('rejected', [1.2, 1.5, 'far'])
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
