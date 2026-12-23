"""Shared file layout, unrooted split scoring and Newick normalization."""
from pathlib import Path

def parse(text, path="<tree>"):
    """Parse one Newick tree; ignore lengths, internal labels, and [] comments.

    Quoted labels (including doubled quotes) are preserved. Compare nontrivial
    UNROOTED splits, deduplicating the two representations of a degree-two root.
    No pruning or underscore/space rewriting is performed.
    """
    clean = []
    tokens, i = [], 0
    while i < len(text):
        c = text[i]
        if c.isspace():
            i += 1
        elif c == "[":
            depth, i = 1, i + 1
            while i < len(text) and depth:
                if text[i] == "[":
                    depth += 1
                elif text[i] == "]":
                    depth -= 1
                i += 1
            if depth:
                raise ValueError("Unclosed Newick comment: " + str(path))
        elif c in "(),:;":
            tokens.append((c, c))
            i += 1
        elif c == "'":
            label, i = "", i + 1
            while True:
                if i >= len(text):
                    raise ValueError("Unclosed quoted Newick label: " + str(path))
                if text[i] == "'":
                    i += 1
                    if i < len(text) and text[i] == "'":
                        label += "'"
                        i += 1
                    else:
                        break
                else:
                    label += text[i]
                    i += 1
            tokens.append(("label", label))
        else:
            start = i
            while i < len(text) and not text[i].isspace() and text[i] not in "(),:;[]'":
                i += 1
            if start == i:
                raise ValueError("Unexpected character in Newick: " + str(path))
            tokens.append(("label", text[start:i]))
    tokens.append(("end", ""))
    pos, leaves, descendants = 0, set(), []

    def visit():
        nonlocal pos
        if tokens[pos][0] == "(":
            pos += 1
            clean.append("(")
            group = visit()
            while tokens[pos][0] == ",":
                pos += 1
                clean.append(",")
                group |= visit()
            if tokens[pos][0] != ")":
                raise ValueError("Expected ')' in Newick: " + str(path))
            pos += 1
            clean.append(")")
            if tokens[pos][0] == "label":
                pos += 1  # Internal support or node name.
        else:
            kind, label = tokens[pos]
            if kind != "label" or not label or label in leaves or "#H" in label:
                raise ValueError("Missing/duplicate/hybrid leaf label in tree: " + str(path))
            if any(ord(x)<32 or x in "/\\" for x in label):
                raise ValueError("Unexpected character in taxon name")
            clean.append(label if re.fullmatch(r"[a-zA-Z0-9._+-]+", label) else "'" + label.replace("'", "''") + "'")
            leaves.add(label)
            group = {label}
            pos += 1
        if tokens[pos][0] == ":":
            pos += 1
            if tokens[pos][0] != "label":
                raise ValueError("Missing branch length: " + str(path))
            float(tokens[pos][1])
            pos += 1
        descendants.append(frozenset(group))
        return group

    taxa = frozenset(visit())
    if tokens[pos][0] != ";" or tokens[pos + 1][0] != "end" or len(taxa) < 4:
        raise ValueError("Expected exactly one Newick tree with >=4 taxa: " + str(path))
    first = min(taxa)
    splits = {taxa - s if first in s else s for s in descendants if 2 <= len(s) <= len(taxa) - 2}
    return taxa, splits, "".join(clean)+";\n"

import re
import tarfile
from functools import lru_cache
import csv
from fractions import Fraction
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
BENCH = {"camus":"CAMUS-dataset", "level2":"TOB-QMC-dataset"}
QMC = ["tob_default","tob_3f1a","dse_b1","t1_b1"]
EC = ["ectoblob_"+c+s for s in ("","_no_star") for c in ("bon","bbc")]

def require(condition, message):
    if not condition:
        raise ValueError(message)

@lru_cache(maxsize=len(BENCH))
def archived_trees(folder):
    """Read each dataset archive once. Keys are the original trees/... paths."""
    archive = folder / "trees.tar.gz"
    trees = {}
    with tarfile.open(archive, "r:gz") as tar:
        for item in tar:
            key = Path(item.name)
            require(item.isfile() and key.parts[:1] == ("trees",)
                    and ".." not in key.parts and key.suffix == ".nwk"
                    and key not in trees, "Unexpected member in " + str(archive))
            with tar.extractfile(item) as stream:
                trees[key] = stream.read().decode("utf-8")
    return trees

def tree_text(relative, data=DATA):
    """Look up a released topology by dataset and path inside trees.tar.gz."""
    dataset, *member = relative.parts
    return archived_trees(data / dataset)[Path(*member)]

def read(path):
    with path.open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f))

def write(path, rows):
    rows = list(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def key(r):
    return r["size"], r["ils"], r["replicate"]

def directory(ds, r):
    n, ils, rep = key(r)
    return Path(BENCH[ds])/"trees"/("n"+n)/("ils_"+ils if ils else "")/rep

def treepath(ds, r):
    suffix = "" if r["rule"]=="primary" else "."+r["rule"]
    return directory(ds,r)/(r["method"]+suffix+".nwk")

def metrics(R,S,C,G,H):
    # G and H are guide size and number of genuine guide splits.
    L, F = H-C, G-H
    D = G-S-L
    require(0 <= C <= min(R,S,H) and 0 <= D <= F, "Inconsistent split counts")
    return dict(F1=Fraction(2*C,R+S) if R+S else Fraction(1),
                FNR=Fraction(R-C,R) if R else None, FPR=Fraction(S-C,S) if S else None,
                L=L,F=F,D=D,D_over_F=Fraction(D,F) if F else None)

def grid(ds, data=DATA):
    folder = data/BENCH[ds]
    cases = read(folder/"cases.csv")
    records = read(folder/"accuracy.csv")
    times = read(folder/"resources.csv")
    cases_by_key = {key(r):r for r in cases}
    by_case = defaultdict(list)
    for r in records:
        by_case[key(r)].append(r)
    levels = [""] if ds=="camus" else ["0.25","0.5","1.0","2.0"]
    sizes = ["50","100","150","200"] if ds=="camus" else ["50","100","200"]
    require(set(by_case)==set(cases_by_key) and len(by_case)==len(cases)==50*len(levels)*len(sizes),"Unexpected case coverage")
    expected_times = set()
    for n in sizes:
        ids = None
        for i in levels:
            reps = [k[2] for k in by_case if k[:2]==(n,i)]
            reps.sort(key=lambda t:int(t.split("_")[-1]))
            require(len(reps)==50 and (ids is None or ids==reps), "Replicate mismatch")
            ids = reps
            for rep in reps:
                group = by_case[n,i,rep]
                expected = {(m,"primary") for m in ["guide"]+QMC+(["dse_a"] if ds=="camus" else [])}
                if int(n)<=100:
                    expected.update((m,t) for m in EC for t in ("early","late"))
                require(len(group)==len(expected) and {(r["method"],r["rule"]) for r in group}==expected,"Missing or duplicate method for "+rep)
                if rep in reps[:3]:
                    expected_times.update((n,i,rep,m) for m,t in expected if m not in ("guide","dse_a"))
                g = next(x for x in group if x["method"]=="guide")
                for x in group:
                    metrics(int(cases_by_key[n,i,rep]["R"]),int(x["S"]),int(x["C"]),int(g["S"]),int(g["C"]))
    require(len(times)==len(expected_times) and {(*key(t),t["method"]) for t in times}==expected_times,"Timing grid mismatch")
    require(all(0<float(t[col])<float("inf") for t in times for col in ("seconds","peak_rss_MiB")),"Invalid timing")
    return cases_by_key,by_case,times

def scored(ds):
    cases, groups, times = grid(ds)
    for k,rows in groups.items():
        g = next(x for x in rows if x["method"]=="guide")
        for r in rows:
            yield dict(cases[k], **r, **metrics(int(cases[k]["R"]),int(r["S"]),int(r["C"]),int(g["S"]),int(g["C"])))

def external(ds, r, root):
    n,ils,rep = key(r)
    if ds=="camus":
        d=root/("n"+n)/rep
        truth=d/"true_net.nwk.tob"
        if not truth.exists() and (d/"true_tob.nwk").exists():
            truth=d/"true_tob.nwk"
        return d/"g_500.nwk",truth
    d=root/"LEVEL_2"/("TAXA_"+n)/rep
    truth=d/(rep+"_ils_1.0.blob_tree")
    nested=d/rep/truth.name
    if not truth.exists() and nested.exists():
        truth=nested
    return d/(rep+"_ils_"+ils+".estimated_gene_trees"),truth
