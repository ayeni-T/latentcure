"""Cross-check the numbers typed in the prose of main.tex and supplement.tex against the results.
Every decimal number in the prose must appear in numbers.json, in a generated table, or in the
list of constants below (theory values, settings). Unmatched numbers are printed for review.
Usage: python3 check_numbers6.py <manuscript dir> <figures dir>"""
import sys, re, json, os, glob
D = sys.argv[1]
pool = set()
def add(v):
    if isinstance(v, dict): [add(x) for x in v.values()]
    elif isinstance(v, (list, tuple)): [add(x) for x in v]
    elif isinstance(v, (int, float)):
        for d in range(0, 5): pool.add(f"{abs(v):.{d}f}")
        pool.add(f"{abs(v)*100:.1f}"); pool.add(f"{abs(v)*100:.0f}")
    elif isinstance(v, str):
        for x in re.findall(r"\d+\.\d+|\d+", v): pool.add(x)
add(json.load(open(os.path.join(D, "numbers.json"))))
if os.path.exists(os.path.join(D, "numbers7.json")): add(json.load(open(os.path.join(D, "numbers7.json"))))  # round-7 results
for t in glob.glob(os.path.join(D, "tables", "*.tex")):
    for x in re.findall(r"\d+\.\d+|\d+", open(t).read()): pool.add(x)
for f in ["fig1_values_weibull.csv", "fig1_values_families.csv"]:
    p = os.path.join(sys.argv[2], f)
    for x in re.findall(r"\d+\.\d+", open(p).read()): add(float(x))
# constants: theory closed forms, design settings, literature facts
CONST = "0.0309 0.0451 0.3921 0.035 0.045 0.32 0.98 0.02 5.7 1.5 1.38 0.05 0.95 0.975 0.8 0.9 0.2 0.4 0.5 0.6 0.7 0.1 0.15 0.10 0.25 0.12 0.01 0.03 0.04 0.005 0.003 0.011 9.6 9.64 0.49 1.0 4.0 4.4 4.6 0.4.2 0.4.1 0.3.0 0.4.0 1.13 0.06 0.45 1.1 0.0065 0.57 0.007 0.001".split()
# underflow example in Supplement S4 (X cell 49, replicate 3), from the 0.4.2 regression diagnosis
CONST += "37.5 54.3 59 193".split()
pool.update(CONST)
def prose(tex):
    tex = re.sub(r"%.*", "", tex)
    tex = re.sub(r"\\begin\{(tabular|longtable|verbatim|equation|align|gathered)\*?\}.*?\\end\{\1\*?\}", " ", tex, flags=re.S)
    tex = re.sub(r"\\(label|ref|eqref|cite[pt]?|citealp|tabin|includegraphics|url|href|bibliography\w*)\{[^}]*\}", " ", tex)
    return tex
bad = []
for name in ["main.tex", "supplement.tex"]:
    tx = prose(open(os.path.join(D, name)).read())
    for m in re.finditer(r"(?<![\w.])\d+\.\d+(?![\w])", tx):
        x = m.group(0)
        if x not in pool and x.rstrip("0") not in pool:
            ctx = tx[max(0, m.start() - 50): m.end() + 20].replace("\n", " ")
            bad.append((name, x, ctx))
print(f"{len(bad)} prose numbers not found in results:")
for b in bad: print(" ", b[0], b[1], "|", b[2])
