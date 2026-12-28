try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# Pinching4 and BarSlip keep the damage factors in use (for stiffness and
# strength) and the damaged unloading stiffnesses and envelopes built from
# them in members with no committed copy. The state determination changes
# them when a trial crosses to the other side, and commitState rebuilds the
# committed damaged stiffness and envelope from them, so a rejected trial on
# the other side left its damage in the converged response. The factors in
# use are now committed, and every trial (and revertToLastCommit) rebuilds the
# four derived members from them with the expressions commitState uses.
#
# The check: a committed cyclic deformation path gives the same stress and
# tangent at every step with and without rejected trials before each step (an
# overshoot of 1.2 and 1.5 times the step followed by a trial on the other
# side, and far trials at 3 times the amplitude followed by the committed
# deformation).

MATERIALS = [
   ('Pinching4', [100.0, 1.0, 200.0, 4.0, 240.0, 10.0, 50.0, 30.0, 0.5, 0.25, 0.05, 1.0, 0.2, 0.3, 0.2, 0.9,
                  0.5, 0.5, 2.0, 2.0, 0.5, 1.0, 0.0, 1.0, 1.0, 0.9, 10.0, 'energy'], 15.0),
   ('Pinching4', [80.0, 0.8, 160.0, 3.0, 200.0, 8.0, 40.0, 25.0, 0.4, 0.2, 0.1, 0.8, 0.3, 0.2, 0.1, 0.8,
                  0.4, 0.6, 1.5, 1.5, 0.4, 0.8, 0.1, 0.9, 1.2, 0.8, 8.0, 'cycle'], 12.0),
   ('BarSlip', [30.0, 420.0, 2.0e5, 600.0, 2000.0, 20.0, 500.0, 4.0, 400.0, 500.0, 'strong', 'beamtop'], 1.0),
   ('BarSlip', [35.0, 450.0, 2.0e5, 650.0, 2500.0, 25.0, 600.0, 6.0, 500.0, 600.0, 'weak', 'column'], 1.0),
]


def _path(amp, n=12):
   pts = []
   for a in (0.3, -0.6, 1.0, -1.0, 0.5, 1.4, -1.4, 0.2):
      start = pts[-1] if pts else 0.0
      pts += [start + (a * amp - start) * i / n for i in range(1, n + 1)]
   return pts


def _run(name, params, strains, rejected=None):
   ops.wipe()
   ops.uniaxialMaterial(name, 1, *params)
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
@pytest.mark.parametrize('name,params,amp', MATERIALS, ids=lambda x: x if isinstance(x, str) else None)
def test_rejected_trials_leave_no_trace(name, params, amp, rejected):
   strains = _path(amp)
   plain = _run(name, params, strains)
   tried = _run(name, params, strains, rejected)
   scale = max(abs(s) for s, _ in plain)
   tscale = max(abs(t) for _, t in plain)
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-9 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-9 * tscale, (step, t0, t1)
