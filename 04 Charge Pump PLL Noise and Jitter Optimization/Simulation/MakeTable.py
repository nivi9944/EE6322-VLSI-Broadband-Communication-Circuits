# EE6322 - helper: LaTeX rows for the +/-20% corner table
import json
r = json.load(open("results.json"))
s = lambda x: r"$-20\%$" if x < 1 else (r"$+20\%$" if x > 1 else "0")
rows = []
for c in r["corners"]:
    cells = [s(c["R"]), s(c["C1"]), s(c["C2"])]
    nom = c["R"] == c["C1"] == c["C2"] == 1.0
    if nom:
        cells = [r"\textbf{nom}"] * 3
    line = " & ".join(cells) + f" & {c['f3dB']/1e6:.3f} & {c['pm']:.1f} & {c['jit']*1e15:.0f}" + r"\\"
    if nom:
        line = r"\rowcolor{tblhead} " + line
    rows.append(line)
open("report/corner_rows.tex", "w").write("\n".join(rows) + "\n")
print("\n".join(rows[:2]))
