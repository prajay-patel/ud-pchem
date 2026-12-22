"""
pchem_common.py — shared tools for the CHE 3331 notebook problems.

Students never need to open this file. It provides:
  * the plot style used in every notebook, plus plot_note() and chem() for labels inside plots
  * "self-checks" that test your *process*, never hand you the answer:
        check_consistency()  - does your hand-derived answer agree with your own computation?
        check_property()     - does your result obey a physical rule (normalized, boundary conditions, ...)?
        check_hidden()       - is your number within tolerance of the key? (prints only [OK] or [Not yet])
        check_derivative()   - does your derivative formula agree with a numerical derivative?
  * interact() with a fallback that draws each plot once when sliders are unavailable
"""
import base64 as _b64
import struct as _struct
import os as _os
import re as _re
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from IPython.display import display

# ------------------------------------------------------------------ plot style
plt.rcParams.update({"font.size": 16, "axes.labelsize": 16, "xtick.labelsize": 14, "ytick.labelsize": 14,
                     "legend.fontsize": 12, "figure.dpi": 100, "figure.figsize": (8, 5.5),
                     "axes.spines.top": False, "axes.spines.right": False})

_NOTE_POS = {"upper right": (0.97, 0.96, "right", "top"), "upper left": (0.03, 0.96, "left", "top"),
             "lower right": (0.97, 0.04, "right", "bottom"), "lower left": (0.03, 0.04, "left", "bottom"),
             "upper center": (0.5, 0.96, "center", "top"), "lower center": (0.5, 0.04, "center", "bottom"),
             "center right": (0.97, 0.5, "right", "center"), "center left": (0.03, 0.5, "left", "center"),
             "center": (0.5, 0.5, "center", "center")}


def plot_note(ax, text, loc="upper right", fontsize=13, **kw):
    """Write a text box inside the plot window (use instead of a title). Supports $math$."""
    x, y, ha, va = _NOTE_POS[loc]
    put = ax.text2D if hasattr(ax, "text2D") else ax.text
    return put(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=fontsize, zorder=10,
               bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.75", alpha=0.9), **kw)


def chem(formula):
    """'CO2' -> 'CO$_2$' so chemical formulas show subscripts in plots."""
    return _re.sub(r"(?<=[A-Za-z\)])(\d+)", r"$_{\1}$", formula)


# ------------------------------------------------------------------ sliders (with fallback)
try:
    import ipywidgets as widgets
    from ipywidgets import interact, FloatSlider, IntSlider, Dropdown, Checkbox, fixed
    WIDGETS_OK = True
except ImportError:
    WIDGETS_OK = False

if _os.environ.get("PCHEM_TEST") or not WIDGETS_OK:
    def interact(_f, **kw):                      # draw once with the starting values
        vals = {k: (v.value if hasattr(v, "value") else (v[0] if isinstance(v, (list, tuple)) else v))
                for k, v in kw.items()}
        return _f(**vals)
    if not WIDGETS_OK:
        class _W:
            def __init__(self, value=None, **kw): self.value = value
        FloatSlider = IntSlider = Dropdown = Checkbox = _W
        def fixed(x): return x


# ------------------------------------------------------------------ self-checks
def _todo(x):
    return x is Ellipsis or x is None


def _num(x):
    return np.asarray(x, dtype=float)


def check_consistency(name, hand, computed, rtol=0.01):
    """Compare YOUR hand-derived answer with YOUR numerical result. Reveals nothing new."""
    if _todo(hand) or _todo(computed):
        print(f"[To do] {name}: fill in both your hand answer and your computed value.")
        return False
    try:
        h, c = float(hand), float(computed)
    except (TypeError, ValueError):
        print(f"[Not yet] {name}: both values must be numbers.")
        return False
    diff = abs(h - c) / max(abs(c), 1e-300)
    if diff <= rtol:
        print(f"[OK] {name}: your hand answer and your computation agree (within {diff:.1%}).")
        return True
    print(f"[Not yet] {name}: your hand answer ({h:.4g}) and your computation ({c:.4g}) differ by {diff:.1%}. "
          "At least one of them has an error. Check signs, units, and the formula you used.")
    return False


def check_property(name, condition, message_ok, message_bad):
    """Report whether a physical requirement (normalization, boundary condition, ...) is satisfied."""
    if _todo(condition):
        print(f"[To do] {name}: not done yet.")
        return False
    print(("[OK] " + message_ok) if bool(condition) else ("[Not yet] " + message_bad))
    return bool(condition)


def _decode(key):
    return _struct.unpack("<d", _b64.b64decode(key[::-1]))[0]


def _encode(value):                                  # used by the instructor to make keys
    return _b64.b64encode(_struct.pack("<d", float(value))).decode()[::-1]


def check_hidden(name, value, key, rtol=0.02, hint=""):
    """Compare with a hidden key. Prints only [OK] / [Not yet], never the expected value."""
    if _todo(value):
        print(f"[To do] {name}: not done yet.")
        return False
    try:
        ok = np.isclose(float(value), _decode(key), rtol=rtol, atol=0)
    except (TypeError, ValueError):
        print(f"[Not yet] {name}: your answer must be a single number.")
        return False
    print(f"[OK] {name}: within tolerance." if ok else f"[Not yet] {name}: not within tolerance. {hint}".rstrip())
    return bool(ok)


def check_derivative(name, f, df, wrt, points, h=None, rtol=1e-4):
    """Check your derivative formula df against a numerical derivative of f.
    f and df take (x, y); wrt is 'x', 'y', 'xx', 'yy', 'xy' or 'yx'. Prints [OK]/[Not yet] and the worst mismatch."""
    if _todo(df):
        print(f"[To do] {name}: not done yet.")
        return False
    if h is None:
        h = 1e-5 if wrt in ("x", "y") else 1e-3
    def num(x, y):
        if wrt == "x":  return (f(x + h, y) - f(x - h, y)) / (2 * h)
        if wrt == "y":  return (f(x, y + h) - f(x, y - h)) / (2 * h)
        if wrt == "xx": return (f(x + h, y) - 2 * f(x, y) + f(x - h, y)) / h**2
        if wrt == "yy": return (f(x, y + h) - 2 * f(x, y) + f(x, y - h)) / h**2
        return (f(x + h, y + h) - f(x + h, y - h) - f(x - h, y + h) + f(x - h, y - h)) / (4 * h * h)
    try:
        if _todo(df(*points[0])):
            print(f"[To do] {name}: not done yet.")
            return False
    except Exception:
        pass
    worst = 0.0
    for x, y in points:
        try:
            mine = float(df(x, y))
        except Exception as e:
            print(f"[Not yet] {name}: your function raised {type(e).__name__}: {e}")
            return False
        if mine is Ellipsis:
            print(f"[To do] {name}: not done yet."); return False
        ref = num(x, y)
        worst = max(worst, abs(mine - ref) / max(abs(ref), 1e-8))
    if worst < rtol:
        print(f"[OK] {name}: agrees with the numerical derivative at all {len(points)} test points.")
        return True
    print(f"[Not yet] {name}: disagrees with the numerical derivative (worst relative error {worst:.1e}). "
          "Recheck the product and chain rules.")
    return False


def check_value(name, value, expected, rtol=1e-3, atol=1e-10, hint=""):
    """Compare a number (or array) with the key. Prints only [OK] / [Not yet]."""
    if _todo(value):
        print(f"[To do] {name}: not done yet. Replace the ... with your code.")
        return False
    try:
        ok = np.allclose(_num(value), _num(expected), rtol=rtol, atol=atol)
    except Exception as e:
        print(f"[Not yet] {name}: I couldn't compare your answer ({type(e).__name__}).")
        return False
    print(f"[OK] {name}: correct!" if ok else f"[Not yet] {name}: not quite. " + (f"Hint: {hint}" if hint else "Check your formula and units."))
    return bool(ok)


def check_function(name, func, reference, test_inputs, rtol=1e-4, atol=1e-10, hint=""):
    """Test your function on several inputs. On a mismatch it says which input failed, never the right output."""
    for args in test_inputs:
        args = args if isinstance(args, tuple) else (args,)
        try:
            got = func(*args)
        except Exception as e:
            print(f"[Not yet] {name}: your function raised {type(e).__name__}: {e}")
            return False
        if _todo(got):
            print(f"[To do] {name}: not done yet. Replace the ... with your code.")
            return False
        try:
            same = np.allclose(_num(got), _num(reference(*args)), rtol=rtol, atol=atol)
        except Exception:
            print(f"[Not yet] {name}: your function returned something that isn't a number.")
            return False
        if not same:
            print(f"[Not yet] {name}: wrong result for input {args}. " + (f"Hint: {hint}" if hint else "Check your formula and units."))
            return False
    print(f"[OK] {name}: passed all {len(test_inputs)} tests!")
    return True


QUIZZES = {}     # graded quiz questions, filled in by each course script. They never include the answers.


def quiz_choice(question, *choices):
    """A multiple-choice question. Choices are lettered A, B, C, ... and none is marked as correct.

    The choices go in the "code" field because JupyterQuiz (2.8 to 2.9.6) leaves plain-text choices out of
    its answer string.
    """
    return {"question": question, "type": "multiple_choice",
            "answers": [{"code": f"{letter}. {text}", "correct": False, "feedback": "Answer selected."}
                        for letter, text in zip("ABCDEFGH", choices)]}


def quiz_number(question):
    """A numerical question. The 2% tolerance is applied when the instructor scores the notebook."""
    return {"question": question + " Type a number and press Enter.", "type": "numeric",
            "answers": [{"type": "default", "feedback": "Answer entered."}]}


def graded_quiz(quiz_id):
    """Show a graded quiz. It records answers without saying whether they are right."""
    try:
        from jupyterquiz import display_quiz
    except ImportError:
        print("JupyterQuiz isn't installed. Run the Import Packages cell at the top, then run this cell again.")
        return
    questions = [dict(q, question=f"{i}. {q['question']}") for i, q in enumerate(QUIZZES[quiz_id], 1)]
    neutral = {"--jq-incorrect-color": "#345995", "--jq-multiple-choice-bg": "#30343b", "--jq-numeric-bg": "#30343b"}
    from IPython.display import HTML, display
    display(HTML("<style>.MCButton .QuizCode :is(pre, code) {background: transparent !important; "
                 "color: inherit !important; font-family: inherit !important}</style>"))
    display_quiz(questions, shuffle_answers=False, preserve_responses=True, max_width=760, colors=neutral)


def check_column(table, name, expected, rtol=1e-3, atol=0, hint=""):
    """check_value for a table column. It counts as not started if the column is missing or holds ... values."""
    todo = table is ... or name not in table or any(v is ... for v in table[name])
    return check_value(f"column {name}", ... if todo else table[name], expected, rtol=rtol, atol=atol, hint=hint)


def check_plot(ax, lines=1, shaded=False, name="your plot"):
    """Check the parts of a student's plot: enough curves, both axis labels, a legend (and a shaded region)."""
    if not ax.lines and not ax.collections:
        print(f"[To do] {name}: nothing drawn yet.")
        return False
    missing = []
    if len(ax.lines) < lines:
        missing.append(f"at least {lines} curves (found {len(ax.lines)})")
    if shaded and not ax.collections:
        missing.append("a shaded region (ax.fill_between)")
    if not ax.get_xlabel().strip():
        missing.append("an x-axis label")
    if not ax.get_ylabel().strip():
        missing.append("a y-axis label")
    if ax.get_legend() is None:
        missing.append("a legend (give each curve a label, then call ax.legend())")
    print(f"[Not yet] {name} still needs: " + ", ".join(missing) + "." if missing
          else f"[OK] {name}: curves, axis labels and legend are all there.")
    return not missing


def done(func, *test_args):
    """True if your function runs and returns a number (used to skip plots until you finish)."""
    try:
        r = func(*test_args)
        if _todo(r):
            raise ValueError
        _num(r)
        return True
    except Exception:
        print("[To do] Finish the exercise above first, then run this cell again.")
        return False


def _run_in_notebook(code):
    """Run hidden plotting/checking code in the notebook's namespace, so it can see your variables."""
    from IPython import get_ipython
    ip = get_ipython()
    exec(code, ip.user_ns if ip is not None else globals())
