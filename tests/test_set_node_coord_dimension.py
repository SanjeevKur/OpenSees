"""setNodeCoord with a dimension outside 1..ndm is an error.

The command wrote coords(dim-1) without checking dim, so dim = 0 or dim > ndm
wrote outside the coordinate vector: the process ended, or the call was
accepted and memory was overwritten. Each call runs in a child process, so the
old behaviour fails this test instead of ending the test run.
"""

import os
import subprocess
import sys
import textwrap

import pytest


CHILD = textwrap.dedent("""
    import sys
    try:
        import opensees as ops
    except ModuleNotFoundError:
        import openseespy.opensees as ops
    dim = int(sys.argv[1])
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 0.0)
    try:
        ops.setNodeCoord(1, dim, 5.0)
    except Exception:
        print("ERROR REPORTED", ops.nodeCoord(1))
    else:
        print("ACCEPTED", ops.nodeCoord(1))
""")


def _child(dim):
    here = os.path.dirname(os.path.abspath(__file__))
    return subprocess.run([sys.executable, "-c", CHILD, str(dim)], cwd=here, capture_output=True,
                          text=True, timeout=60)


@pytest.mark.parametrize("dim", [0, -1, 3, 1000000])
def test_a_dimension_outside_the_model_is_an_error(dim):
    child = _child(dim)
    assert child.returncode == 0, f"the process ended with {child.returncode}"
    assert "ERROR REPORTED [0.0, 0.0]" in child.stdout


@pytest.mark.parametrize("dim, coords", [(1, "[5.0, 0.0]"), (2, "[0.0, 5.0]")])
def test_a_valid_dimension_sets_the_coordinate(dim, coords):
    child = _child(dim)
    assert child.returncode == 0
    assert f"ACCEPTED {coords}" in child.stdout
