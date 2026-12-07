"""eleLoad accepts an element load exactly when the analysis applies it.

The agreement oracle for the definition-time check (Element::canTakeLoad, asked
by Domain::addElementalLoad). For every element class in
element_load_oracle_models.MODELS and every element load type the front end can
create (element_load_oracle_models.PY_LOADS / TCL_LOADS), the model is built,
the load is given to element 1 with eleLoad, and:

- accepted: a linear static step must apply it (analyze returns 0). A type an
  element lists but its addLoad does not handle is refused by addLoad's final
  else, so analyze fails: the list is too wide.
- refused: the message must be the definition-time refusal naming the element's
  class, and the type must be one the element's addLoad does not apply either.
  That second half cannot be seen in a build with the check (the load never
  reaches analyze), so it is read from element_load_agreement_expected.json,
  recorded on a build WITHOUT the check, where eleLoad
  accepts every load the parser makes and analyze fails exactly when the
  element's addLoad refuses it: a type the element applies but does not list
  shows here as refused where the record says "takes" (the list is too narrow).

Every outcome is compared with the record, Python and Tcl alike, and in Tcl
both in a Plain pattern and in a Fire pattern, which applies each load with a
vector of nine load factors (ElementalLoad::applyLoad(const Vector &)): there
an element takes only what that path applies (Element::canTakeLoadFactors, or
for the thermal actions, which apply through the one-factor addLoad,
Element::canTakeLoad). To record
again (after an element gains or loses a load type), run this file as a script
with a build without the check:

    python test_element_load_agreement.py --record --tcl <OpenSees.exe>

The Tcl half runs OpenSees.exe from OPENSEES_TCL_EXE; it is skipped, with that
reason, when the variable is not set.
"""

import contextlib
import io
import json
import os
import pathlib
import subprocess
import sys
import tempfile

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import element_load_oracle_models as models  # noqa: E402

RECORD = HERE / "element_load_agreement_expected.json"
DEFINITION_REFUSAL = "cannot take the element load"


def _static_linear():
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def run_python_case(cls, load):
    """Build `cls`, give element 1 the load `load`, analyze one linear step.

    Returns (outcome, detail): outcome is "accepted" (detail: analyze's return),
    "refused" (detail: the message) or "parse" (the parser rejected the input
    for this model, e.g. -beamTemp outside 2-D; detail: the message)."""
    model = models.MODELS[cls]
    ops.wipe()
    model.py_build(ops)
    ops.timeSeries("Linear", 9001)
    ops.pattern("Plain", 9001, 9001)
    args = models.py_load_args(load, model, ops)
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        try:
            ops.eleLoad("-ele", model.ele, "-type", *args)
            accepted = True
        except Exception:
            accepted = False
    message = err.getvalue()
    if not accepted:
        outcome = "refused" if DEFINITION_REFUSAL in message else "parse"
        ops.wipe()
        return outcome, message.strip()
    _static_linear()
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        rc = ops.analyze(1)
    ops.wipe()
    return "accepted", (rc, err.getvalue().strip())


TCL_CASE_MARK = "@@CASE"


def tcl_script(cls, loads, fire=False):
    """One Tcl script that runs every load of `loads` on `cls`, each in a fresh
    model, and marks each case on stderr (opserr's stream, so the messages of a
    case sit between its marks). fire: the loads are in a Fire pattern, which
    applies each load with a vector of nine load factors."""
    model = models.MODELS[cls]
    out = ["proc build {} {", model.tcl_build, "}"]
    if fire:
        series = "\n".join("timeSeries Linear %d" % (9001 + i) for i in range(9))
        pattern = "pattern Fire 9001 " + " ".join(str(9001 + i) for i in range(9)) + " {"
    else:
        series = "timeSeries Linear 9001"
        pattern = "pattern Plain 9001 9001 {"
    for i, load in enumerate(loads):
        out += ["wipe", "build"]
        if i == 0:
            out.append("puts stderr \"%s classtag [getEleClassTags %d]\"" % (TCL_CASE_MARK, model.ele))
        out += [
            series,
            "puts stderr \"%s %s begin\"" % (TCL_CASE_MARK, load),
            pattern,
            "  set ok [catch {%s} msg]" % models.tcl_load_command(load, model),
            "}",
            "if {$ok} {",
            "  puts stderr \"%s %s eleload-error\"" % (TCL_CASE_MARK, load),
            "} else {",
            "  system FullGeneral; numberer Plain; constraints Transformation",
            "  algorithm Linear; integrator LoadControl 1.0; analysis Static",
            "  set rc [analyze 1]",
            "  puts stderr \"%s %s analyze $rc\"" % (TCL_CASE_MARK, load),
            "}",
        ]
    out += ["wipe", "puts stderr \"%s all-done\"" % TCL_CASE_MARK]
    return "\n".join(out) + "\n"


def run_tcl_cases(exe, cls, loads, fire=False):
    """Run the Tcl cases of `cls`; returns {load: (outcome, detail)}, and the class
    tag of the model's element under "__classtag__". A model Tcl can build only once
    per process (Model.tcl_once) runs each case in its own process."""
    if models.MODELS[cls].tcl_once and len(loads) > 1:
        results = {}
        for load in loads:
            results.update(run_tcl_cases(exe, cls, [load], fire))
        return results
    with tempfile.TemporaryDirectory() as work:
        script = pathlib.Path(work) / "agreement.tcl"
        script.write_text(tcl_script(cls, loads, fire))
        run = subprocess.run([exe, str(script)], cwd=work, capture_output=True,
                             text=True, timeout=600)
    lines = (run.stdout + "\n" + run.stderr).splitlines()
    results, current, messages = {}, None, []
    for line in run.stderr.splitlines():
        # a mark can follow a message on the same line (eleLoad's message about a
        # load it could not add ends without a newline)
        if TCL_CASE_MARK in line:
            before, line = line.split(TCL_CASE_MARK, 1)
            if before.strip() and current is not None:
                messages.append(before)
            line = TCL_CASE_MARK + line
            parts = line.split()
            if parts[1] == "all-done":
                break
            if parts[1] == "classtag":
                results["__classtag__"] = [int(t) for t in parts[2:]]
                continue
            load, what = parts[1], parts[2]
            if what == "begin":
                current, messages = load, []
            elif what == "eleload-error":
                text = "\n".join(messages)
                results[load] = ("refused" if DEFINITION_REFUSAL in text else "parse", text)
            elif what == "analyze":
                results[load] = ("accepted", (int(parts[3]), "\n".join(messages)))
        elif current is not None:
            messages.append(line)
    missing = [load for load in loads if load not in results]
    assert not missing, "Tcl run of %s stopped before %s:\n%s" % (cls, missing, "\n".join(lines[-40:]))
    return results


def verdict(outcome, detail):
    """What the element did with the load: "takes", "refuses" or "parse".

    In a build without the check, an accepted load that analyze refuses is the
    element's refusal; in a build with it, an accepted load must be applied."""
    if outcome == "accepted":
        return "takes" if detail[0] == 0 else "refuses"
    return "refuses" if outcome == "refused" else "parse"


def _expected():
    """The record as {front end: {class: {load: verdict}}}. It is stored compactly:
    per class the loads the element takes and those the parser rejects; every other
    load of that front end the element refuses."""
    stored = json.loads(RECORD.read_text())
    loads = {"python": models.PY_LOADS, "tcl": models.TCL_LOADS, "tcl_fire": models.TCL_LOADS}
    table = {}
    for fe, classes in stored.items():
        table[fe] = {}
        for cls, row in classes.items():
            table[fe][cls] = {load: ("takes" if load in row["takes"] else
                                     "parse" if load in row["parse"] else "refuses")
                              for load in loads[fe]}
    return table


def _compact(table):
    return {fe: {cls: {"takes": sorted(l for l, v in row.items() if v == "takes"),
                       "parse": sorted(l for l, v in row.items() if v == "parse")}
                 for cls, row in classes.items()}
            for fe, classes in table.items()}


PY_CLASSES = sorted(c for c, m in models.MODELS.items() if not m.no_python)
TCL_CLASSES = sorted(c for c, m in models.MODELS.items() if not m.no_tcl)


def _python_cases():
    return [(cls, load) for cls in PY_CLASSES
            for load in models.PY_LOADS if models.load_fits(load, models.MODELS[cls])]


def names_the_element(cls, message):
    """The refusal names the model's element by tag and class tag ("(element 1,
    class tag 3)"): by class name too where the class has getClassType, but
    several print UnknownMovableObject or their base class's name."""
    model = models.MODELS[cls]
    return "(element %d, class tag %d)" % (model.ele, models.CLASS_TAGS[cls]) in message


@pytest.fixture(autouse=True)
def clean_domain():
    ops.wipe()
    yield
    ops.wipe()


@pytest.mark.parametrize("cls", PY_CLASSES)
def test_every_model_analyzes_without_an_element_load(cls):
    # the control: a failed analyze in the cases below is the load's, not the model's
    ops.wipe()
    models.MODELS[cls].py_build(ops)
    ops.timeSeries("Linear", 9001)
    ops.pattern("Plain", 9001, 9001)
    _static_linear()
    assert ops.analyze(1) == 0
    # and it is the class it names
    assert ops.getEleClassTags(models.MODELS[cls].ele) == [models.CLASS_TAGS[cls]]


@pytest.mark.parametrize("cls,load", _python_cases())
def test_python_eleload_agrees_with_analyze(cls, load):
    outcome, detail = run_python_case(cls, load)
    if outcome == "accepted":
        # what eleLoad accepts the analysis must apply
        assert detail[0] == 0, "%s accepted %s but analyze returned %s:\n%s" % (cls, load, detail[0], detail[1])
    if outcome == "refused":
        assert names_the_element(cls, detail), detail
    assert verdict(outcome, detail) == _expected()["python"][cls][load], (outcome, detail)


TCL_EXE = os.environ.get("OPENSEES_TCL_EXE")


@pytest.mark.skipif(not TCL_EXE, reason="OPENSEES_TCL_EXE (the OpenSees.exe to test) is not set")
@pytest.mark.parametrize("pattern", ["tcl", "tcl_fire"])
@pytest.mark.parametrize("cls", TCL_CLASSES)
def test_tcl_eleload_agrees_with_analyze(cls, pattern):
    loads = [load for load in models.TCL_LOADS if models.load_fits(load, models.MODELS[cls])]
    results = run_tcl_cases(TCL_EXE, cls, loads, fire=pattern == "tcl_fire")
    assert results.pop("__classtag__") == [models.CLASS_TAGS[cls]]     # the class it names
    expected = _expected()[pattern][cls]
    wrong = {}
    for load, (outcome, detail) in results.items():
        if outcome == "accepted" and detail[0] != 0:
            wrong[load] = ("accepted but analyze returned %s" % detail[0], detail[1])
        elif outcome == "refused" and not names_the_element(cls, detail):
            wrong[load] = ("refusal does not name the element", detail)
        elif verdict(outcome, detail) != expected[load]:
            wrong[load] = ("%s, recorded %s" % (verdict(outcome, detail), expected[load]), detail)
    assert not wrong, wrong


def record(tcl_exe):
    """Record what each element does with each load, on a build without the check."""
    table = {"python": {}, "tcl": {}, "tcl_fire": {},
             "detail": {"python": {}, "tcl": {}, "tcl_fire": {}}}
    for cls, load in _python_cases():
        outcome, detail = run_python_case(cls, load)
        if outcome == "refused":
            raise SystemExit("this build has the definition-time check: record on a build without it")
        table["python"].setdefault(cls, {})[load] = verdict(outcome, detail)
        table["detail"]["python"].setdefault(cls, {})[load] = [outcome, detail]
    for pattern in ("tcl", "tcl_fire"):
        for cls in TCL_CLASSES:
            loads = [load for load in models.TCL_LOADS if models.load_fits(load, models.MODELS[cls])]
            results = run_tcl_cases(tcl_exe, cls, loads, pattern == "tcl_fire")
            if results.pop("__classtag__") != [models.CLASS_TAGS[cls]]:
                raise SystemExit("%s: the Tcl model builds another class" % cls)
            for load, (outcome, detail) in results.items():
                if outcome == "refused":
                    raise SystemExit("this build has the definition-time check: record on a build without it")
                table[pattern].setdefault(cls, {})[load] = verdict(outcome, detail)
                table["detail"][pattern].setdefault(cls, {})[load] = [outcome, detail]
    return table


if __name__ == "__main__":
    # python test_element_load_agreement.py --record --tcl <OpenSees.exe> --out <dir>
    # writes <dir>/element_load_agreement_expected.json (to review, then to put beside
    # this file) and <dir>/element_load_agreement_details.json (every message)
    if "--record" in sys.argv:
        exe = sys.argv[sys.argv.index("--tcl") + 1]
        out = pathlib.Path(sys.argv[sys.argv.index("--out") + 1])
        table = record(exe)
        details = table.pop("detail")
        compact = _compact(table)
        text = "{\n" + ",\n".join(
            ' "%s": {\n' % fe + ",\n".join("  %s: %s" % (json.dumps(cls), json.dumps(row))
                                           for cls, row in sorted(compact[fe].items())) + "\n }"
            for fe in sorted(compact)) + "\n}\n"
        (out / RECORD.name).write_text(text)
        (out / "element_load_agreement_details.json").write_text(
            json.dumps(details, indent=1, sort_keys=True) + "\n")
        print("recorded in", out)
