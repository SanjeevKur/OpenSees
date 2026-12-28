import sys
sys.path.insert(0, '../../SRC/interpreter/')
# sys.path.insert(0, '../build/lib/')
import opensees as ops


ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.uniaxialMaterial('Elastic', 1, 3000.0)

ops.node(1, 0.0)
ops.node(2, 72.0)

ops.fix(1, 1)

ops.element('Truss', 1, 1, 2, 10.0, 1)
ops.timeSeries('Linear', 1)
ops.pattern('Plain', 1, 1)
ops.load(2, 100.0)

ops.constraints('Transformation')
ops.numberer('ParallelPlain')
ops.test('NormDispIncr', 1e-6, 6, 2)
ops.system('ProfileSPD')
ops.integrator('Newmark', 0.5, 0.25)
# ops.analysis('Transient')
ops.algorithm('Linear')
ops.analysis('VariableTransient')


ops.recorder('Node', '-file', 'example_variable_analysis_steps.out', '-time', '-node', 2, '-dof', 1, 'disp')
ops.analyze(5, 0.0001, 0.00001, 0.001, 10)
time = ops.getTime()
print(f'time: ', ops.getTime())
# The variable analysis ends at numSteps * dT = 0.0005: one step at the
# target dT, then the step grows (up to dtMax) and the last step is the time
# left, 0.0004 (it used to take a whole step of dtMax and end at 0.0011).
approx_vtime = 0.0001 * 5
assert 0.99 < time / approx_vtime < 1.01,  (time,  approx_vtime)
ops.remove('recorders')
with open('example_variable_analysis_steps.out') as f:
    times = [float(line.split()[0]) for line in f if line.strip()]
import os
os.remove('example_variable_analysis_steps.out')
# the variable analysis is active: two committed steps, not five
assert len(times) == 2, times
assert abs(times[0] - 0.0001) < 1e-12 and abs(times[1] - 0.0005) < 1e-12, times
ops.setTime(0.0)
# Can still run a non-variable analysis - since analyze function has multiple dispatch.
ops.analyze(5, 0.0001)
time = ops.getTime()
print(f'time: ', ops.getTime())
approx_vtime = 0.0001 * 5  # variable transient is not active so time should be dt * 5
# If variable transient is not active then time would be 0.0005
assert 0.99 < time / approx_vtime < 1.01,  (time,  approx_vtime)
