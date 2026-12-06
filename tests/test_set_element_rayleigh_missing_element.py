"""setElementRayleighDampingFactors with a tag that names no element is an error, not a crash.

The command dereferenced the element without checking that it exists, so a
wrong tag ended the process (a segmentation fault). It runs in a child process
here, so that the old behaviour fails this test instead of ending the test run.
"""

import os
import subprocess
import sys
import textwrap


CHILD = textwrap.dedent("""
    try:
        import opensees as ops
    except ModuleNotFoundError:
        import openseespy.opensees as ops
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.uniaxialMaterial("Elastic", 1, 1.0)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.setElementRayleighDampingFactors(1, 0.1, 0.0, 0.0, 0.0)  # an element that exists
    try:
        ops.setElementRayleighDampingFactors(99, 0.1, 0.0, 0.0, 0.0)
    except Exception:
        print("ERROR REPORTED")
    else:
        print("NO ERROR")
""")


def test_a_missing_element_is_an_error():
    here = os.path.dirname(os.path.abspath(__file__))
    child = subprocess.run([sys.executable, "-c", CHILD], cwd=here, capture_output=True, text=True,
                           timeout=60)
    assert child.returncode == 0, f"the process ended with {child.returncode}"
    assert "ERROR REPORTED" in child.stdout
