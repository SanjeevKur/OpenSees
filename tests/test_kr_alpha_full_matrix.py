"""KRAlphaExplicit and KRAlphaExplicit_TP solve with a full matrix. Most systems of
equations have room only for the entries of the model's graph and left the
others out, so that the response was wrong with success codes; SparseSYM never
returned. A system that cannot hold the matrix now stops the first step, and one
that can (a small model, a wide band) still runs.

Each case is a process of its own with a time limit."""
import os
import subprocess
import sys

import pytest

CASE = r"""
import sys
import opensees as ops
kind, system, masses, dt = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])


def run(system):
    # a chain of masses; 'pair' couples all of them, so that the graph is full
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.node(0, 0.0)
    ops.fix(0, 1)
    ops.uniaxialMaterial('Elastic', 1, 400.0)
    for i in range(1, masses+1):
        ops.node(i, 0.0)
        ops.mass(i, 1.0)
        ops.element('zeroLength', i, i-1, i, '-mat', 1, '-dir', 1)
    if 'pair' in sys.argv:
        tag = masses
        for i in range(1, masses+1):
            for j in range(i+2, masses+1):
                tag += 1
                ops.element('zeroLength', tag, i, j, '-mat', 1, '-dir', 1)
    ops.rayleigh(0.1, 0.0, 0.0, 0.0)
    ops.timeSeries('Trig', 1, 0.0, 100.0, 1.0)
    ops.pattern('Plain', 1, 1)
    ops.load(masses, 10.0)
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system(system)
    ops.algorithm('Linear')
    ops.integrator(kind, 0.8)
    ops.analysis('Transient')
    response = []
    for _ in range(60):
        if ops.analyze(1, dt) != 0:
            return len(response), response
        response.append(ops.nodeDisp(masses, 1))
    return 60, response


steps, wanted = run('FullGeneral')
assert steps == 60
steps, got = run(system)
peak = max(abs(u) for u in wanted)
print('RESULT', steps, max([abs(a-b) for a, b in zip(got, wanted)], default=0.0)/peak)
"""

SPARSE = ['BandGeneral', 'BandSPD', 'ProfileSPD', 'UmfPack', 'SuperLU', 'SparseSYM', 'Diagonal']


def _run(*arguments):
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p))
    try:
        done = subprocess.run([sys.executable, '-c', CASE, *map(str, arguments)], env=env,
                              capture_output=True, text=True, timeout=20)
    except subprocess.TimeoutExpired:
        pytest.fail('the analysis did not return')
    assert done.returncode == 0, done.stderr[-500:]
    words = [line for line in done.stdout.splitlines() if line.startswith('RESULT')][0].split()
    return int(words[1]), float(words[2]), done.stderr


@pytest.mark.parametrize('system', SPARSE)
@pytest.mark.parametrize('kind', ['KRAlphaExplicit', 'KRAlphaExplicit_TP'])
def test_a_system_without_room_for_the_matrix_is_refused(kind, system):
    steps, _, messages = _run(kind, system, 8, 0.05)
    assert steps == 0
    assert 'FullGeneral' in messages


@pytest.mark.parametrize('system', SPARSE)
def test_one_mass_runs_with_every_system(system):
    steps, off, _ = _run('KRAlphaExplicit', system, 1, 0.05)
    assert steps == 60 and off < 1e-12


@pytest.mark.parametrize('system', SPARSE[:-1])
@pytest.mark.parametrize('model', [(2,), (5, 'pair')])
def test_a_model_whose_graph_is_full_runs(model, system):
    steps, off, _ = _run('KRAlphaExplicit', system, model[0], 0.05, *model[1:])
    assert steps == 60 and off < 1e-12


@pytest.mark.parametrize('dt', [0.02, 0.005, 0.001])
def test_with_smaller_steps_it_is_refused_or_right(dt):
    # the entries left out shrink with the step
    steps, off, _ = _run('KRAlphaExplicit', 'BandGeneral', 8, dt)
    assert steps == 0 or off < 1e-7
