# ---------------------------------------------------------------
# Tables and plots (you do NOT need to understand this code!)
# ---------------------------------------------------------------
import pandas as pd
import matplotlib.pyplot as plt
pd.set_option("display.precision", 6)
plt.rcParams.update({"figure.figsize": (7, 4.5), "figure.dpi": 110, "font.size": 11,
                     "axes.spines.top": False, "axes.spines.right": False})

def fill_in(table, new_values):
    """Copy numbers from new_values into table, skipping anything left as None."""
    count = 0
    for row, value in new_values.items():
        if value is None:
            continue
        if isinstance(value, dict):
            table.setdefault(row, {})
            for k, v in value.items():
                if v is not None:
                    table[row][k] = v
                    count += 1
        else:
            table[row] = value
            count += 1
    print(f"✅ Stored {count} value(s).")

def missing(table, rows, columns):
    """List which entries of the table are still empty."""
    gaps = [f"{r} → {c}" for r in rows for c in columns
            if table.get(r, {}).get(c) is None]
    if gaps:
        print("⚠️  Still missing:", "; ".join(gaps))
    else:
        print("✅ Table complete!")
    return gaps

def save_csv(df, filename):
    df.to_csv(filename)
    print(f"💾 Saved {filename} — you can download it from the file browser on the left.")
