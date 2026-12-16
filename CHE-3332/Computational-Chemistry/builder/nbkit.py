import nbformat as nbf
from pathlib import Path

HERE = Path(__file__).parent

def md(text):
    return nbf.v4.new_markdown_cell(text.strip("\n"))

def code(text, hidden=False, tags=None):
    c = nbf.v4.new_code_cell(text.strip("\n"))
    meta = {}
    if hidden:
        meta["jupyter"] = {"source_hidden": True}
        tags = (tags or []) + ["hide-input"]
    if tags:
        meta["tags"] = tags
    c.metadata.update(meta)
    return c

def setup_cell(extra=""):
    src = "# ⚙️ SETUP CELL: just run it (Shift + Enter). No editing needed.\n"
    for f in ["helpers_common.py", "helpers_reader.py", "helpers_psi4.py"]:
        src += "\n" + (HERE / f).read_text()
    src += "\n" + extra.strip("\n") + "\nprint('✅ Setup complete. You are ready to go!')\n"
    return code(src, hidden=True)

HOW_TO = r"""
:::{admonition} 🧭 How to use this notebook
:class: note
* A notebook is made of **cells**. Click a gray **code cell** and press **Shift + Enter** to run it. A `[*]` next to a cell means it is still running, and a number like `[3]` means it is done.
* **Run the cells in order, from top to bottom.** If something looks wrong, choose **Kernel → Restart Kernel and Run All Cells** (or **Run → Run All Cells**).
* Only change lines marked **✏️ EDIT HERE**. Everything else is ready to go.
* Text after a `#` in code is a **comment**. Python ignores it; it is there to explain things to you.
* Double-click a **✍️ Your answer** box to type in it. Press **Shift + Enter** when you are done.
* Save often: **File → Save Notebook** (Ctrl/Cmd + S).
:::

:::{admonition} 🔀 Two ways to get your numbers
:class: important
Every exercise gives you a choice. **You only need to do ONE option per exercise.**

**Option A: run Psi4 right here.** The calculation runs inside this notebook, so you don't have to copy anything.

**Option B: use the regular ChemCompute interface.** Build and submit the job on the ChemCompute website as usual. Then either
* **B1: upload the output file.** Download the output file from ChemCompute, then drag it into the file browser on the left (or use the ⬆ *Upload* button) so it lands in the **same folder as this notebook**. Type its file name in the code cell and the notebook reads the numbers for you.
* **B2: type the numbers in.** Copy the values from your output file into the code cell by hand.

All options fill in the same table, so the analysis cells after them work no matter which one you used. The B options only change entries you actually provide, so running them after Option A won't erase anything.
:::
"""

def answer(prompt=None):
    p = f"**{prompt}**\n\n" if prompt else ""
    return md(p + ":::{admonition} ✍️ Your answer\n:class: tip\n*Double-click here and replace this line with your answer.*\n:::")

def write(cells, name, title, subtitle="CHE 4V41: Computational Chemistry"):
    front = md(f"---\ntitle: {title}\nsubtitle: {subtitle}\n---")
    nb = nbf.v4.new_notebook()
    nb.cells = [front] + cells
    nb.metadata = {"kernelspec": {"name": "python3", "display_name": "Python 3 (ipykernel)", "language": "python"},
                   "language_info": {"name": "python"}}
    out = HERE.parent / "notebooks" / name
    out.parent.mkdir(exist_ok=True)
    nbf.write(nb, out)
    print("wrote", out)
