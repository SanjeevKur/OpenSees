try:
   import opensees as ops
except ModuleNotFoundError:
   import openseespy.opensees as ops
import pytest

# The p-y, t-z and q-z springs (PySimple1/2, TzSimple1/2, QzSimple1/2 and the
# PyLiq1, TzLiq1, QzLiq1 materials built on them) computed every trial as an
# increment from the previous TRIAL (dz = newz - Tz), with the previous trial's
# tangent, and never went back to the committed state before a new trial. A
# Newton iteration that overshot and came back therefore left its trace in
# the gap, near-field and far-field components, and the converged response
# depended on the iterations: a q-z spring's stress differed by about its whole
# peak after an overshoot of 1.2 times the step.
#
# The check: a committed cyclic displacement path gives the same force and
# tangent at every step with and without rejected trials before each step
# (an ordinary overshoot of 1.2 and 1.5 times the step followed by a trial on
# the other side, and far trials at 3 times the amplitude), for every class.

MATERIALS = [
   ('PySimple1', [1, 100.0, 0.01, 0.3], 0.1),
   ('PySimple1', [2, 100.0, 0.01, 0.0], 0.1),
   ('PySimple2', [1, 100.0, 0.01, 0.3], 0.1),
   ('TzSimple1', [1, 50.0, 0.002], 0.02),
   ('TzSimple2', [1, 50.0, 0.002], 0.02),
   ('QzSimple1', [1, 1000.0, 0.005], 0.02),
   ('QzSimple1', [1, 100.0, 0.002], 0.01),
   ('QzSimple1', [2, 1000.0, 0.005, 0.3, 0.1], 0.02),
   ('QzSimple2', [1, 1000.0, 0.005], 0.02),
   ('PyLiq1', [2, 100.0, 0.01, 0.3, 0.0, 10.0, 1, 2], 0.1),
   ('TzLiq1', [1, 10.0, 0.001, 0.0, 1, 2], 0.01),
   ('QzLiq1', [1, 100.0, 0.005, 0.0, 0.0, 1.0, 1, 2], 0.05),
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
      committed = e
   ops.wipe()
   return out


# The liquefaction springs scale the response with the excess pore pressure,
# read from a time series at the domain time, and take the consolidation
# stress when the stage first changes to 1. That stress (and the record that
# it was taken) were not committed: a trial abandoned at another time (so at
# another pore pressure) set them for the rest of the analysis. The check: the
# stage changes to 1 at step 24, and before each step a trial is taken at a
# later time (same deformation, or an overshoot), then the time is set back.

LIQ_MATERIALS = [
   ('PyLiq1', [2, 100.0, 0.01, 0.3, 0.0, 10.0], 0.1),
   ('TzLiq1', [1, 10.0, 0.001, 0.0], 0.01),
   ('QzLiq1', [1, 100.0, 0.005, 0.0, 0.0, 1.0], 0.05),
]
SWITCH = 24


def _run_liq(name, params, strains, rejected=None):
   ops.wipe()
   ops.model('basic', '-ndm', 1, '-ndf', 1)
   times = [float(i) for i in range(200)]
   values = [100.0 if t <= SWITCH else max(20.0, 100.0 - 1.5 * (t - SWITCH)) for t in times]
   ops.timeSeries('Path', 1, '-time', *times, '-values', *values)
   ops.node(1, 0.0)
   ops.node(2, 0.0)
   ops.fix(1, 1)
   # the stage is class-wide; updateMaterialStage reaches materials in elements
   ops.uniaxialMaterial(name, 9, *params, '-timeSeries', 1)
   ops.element('zeroLength', 1, 1, 2, '-mat', 9, '-dir', 1)
   ops.uniaxialMaterial(name, 1, *params, '-timeSeries', 1)
   ops.testUniaxialMaterial(1)
   out, committed = [], 0.0
   for i, e in enumerate(strains):
      if i == SWITCH:
         ops.updateMaterialStage('-material', 9, '-stage', 1)
      if rejected == 'same':
         ops.setTime(i + 0.5)
         ops.setTrialStrain(e)
      elif rejected is not None:
         ops.setTime(i + 0.5)
         ops.setTrialStrain(committed + rejected * (e - committed))
      ops.setTime(float(i))
      ops.setStrain(e)   # the converged trial and its commit
      out.append((ops.getStress(), ops.getTangent()))
      committed = e
   ops.wipe()
   return out


@pytest.mark.parametrize('rejected', ['same', 1.2])
@pytest.mark.parametrize('name,params,amp', LIQ_MATERIALS, ids=lambda x: x if isinstance(x, str) else None)
def test_pore_pressure_of_rejected_trials_leaves_no_trace(name, params, amp, rejected):
   strains = _path(amp)
   plain = _run_liq(name, params, strains)
   tried = _run_liq(name, params, strains, rejected)
   scale = max(abs(s) for s, _ in plain)
   tscale = max(abs(t) for _, t in plain)
   for step, ((s0, t0), (s1, t1)) in enumerate(zip(plain, tried)):
      assert abs(s1 - s0) <= 1e-9 * scale, (step, s0, s1)
      assert abs(t1 - t0) <= 1e-9 * tscale, (step, t0, t1)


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
