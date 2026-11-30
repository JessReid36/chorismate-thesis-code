#!/usr/bin/env python3
"""cs6_forms2b.py - the reader of STAGE 6, FORMS TEST 2B, committed before its output exists.

FORMS TEST 2 read the held numerical frequencies (its run H_freq) as CHECK FAILED, because the
check expected 63 displacements where ORCA prints 126 for a frequency calculation over 21 moving
atoms (STAGE6_FORMS_TEST2B_20261130.txt, section 1). FORMS TEST 2B makes that run once more from
the same input, and this reader reads it under the checks that text states: central differences
used, 21 displaced atoms and which, 126 displacements, a normal end, and a Hessian file of 72 and
24. The sphere of the run carries no charge: no number of a design and no change of a barrier is
formed. No energy and no frequency is read.

usage (as cs6_forms2b_harvest.sh calls it):
   python3 cs6_forms2b.py --res <results repo> --code <code repo> --prereg <pre-registration>
                          --result <result document to write> --tsv <table to write>
If a gate fails it prints why and writes nothing.
"""
import argparse, csv, hashlib, importlib.util, os, re, subprocess, sys

PIN_PREREG = "58433e98406e9a78367ef2e64ad591652a2b3f638ee4b4427412d586ae6a0511"
S6REL = "phase2.2/cs_stage6"
DIR = "forms2b"
PRE = "STAGE6_FORMS_TEST2B_20261130.txt"
NBF = {"SMALL": 88}                   # STO-3G: 5 x (10 C + 6 O) + 8 H
NEL = 118
ANCHORS = [4, 15, 23]
NSUB = 24
NDISP = 126                           # 21 moving atoms x 3 x 2: central differences count both directions
HESS = {"$hessian": 72, "$atoms": 24}
FOUND = "number of displacements: FAILS (126, expected 63)"      # FORMS TEST 2's reading of H_freq
W = 96
HOLD, FAILS, NOTR = "HOLDS", "FAILS", "NOT REACHED"


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def rd(p):
    with open(p, errors="replace", newline="") as f:
        return f.read()


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def stop(why):
    print("THE READER STOPPED AT A GATE: " + why)
    print("Nothing was written.")
    sys.exit(1)


def echoed_input(text):
    """the input lines as ORCA echoes them, up to END OF INPUT"""
    out = []
    for l in text.split("\n"):
        if "****END OF INPUT****" in l:
            break
        m = re.match(r"^\|\s*\d+>( (.*))?$", l)
        if m:
            out.append((m.group(2) or "").rstrip())
    return out


def one(pattern, text):
    """the value of a line that must stand in the output exactly once; (value or None, how many lines)"""
    M = re.findall(pattern, text, re.M)
    return (M[0].strip() if len(M) == 1 else None), len(M)


def first(pattern, text):
    """the value of the first such line, as FORMS TEST 2 read these two; (value or None, 1 or 0)"""
    M = re.findall(pattern, text, re.M)
    return (M[0].strip(), 1) if M else (None, 0)


def displaced_list(text):
    """the atoms ORCA names after 'List of displaced atoms', over as many lines as it uses; a list for each time the line stands"""
    L = text.split("\n")
    out = []
    for i, l in enumerate(L):
        if l.startswith("List of displaced atoms"):
            a = [int(x) for x in l.split("...", 1)[1].split()]
            j = i + 1
            while j < len(L) and L[j].strip() and all(x.isdigit() for x in L[j].split()):
                a += [int(x) for x in L[j].split()]
                j += 1
            out.append(a)
    return out


def hess_file(path):
    """sizes after $hessian and $atoms, the matrix, and the list of frequencies of an ORCA .hess file; None if there is no file"""
    if not os.path.isfile(path):
        return None
    L = rd(path).split("\n")
    out = {"$hessian": None, "$atoms": None, "H": None, "freq": None}
    for key in ("$hessian", "$atoms"):
        for i, l in enumerate(L):
            if l.strip() == key:
                try:
                    out[key] = int(L[i + 1].split()[0])
                except (ValueError, IndexError):
                    pass
                break
    try:
        i = [k for k, l in enumerate(L) if l.strip() == "$hessian"][0]
        n = int(L[i + 1].split()[0])
        H = [[None] * n for _ in range(n)]
        k = i + 2
        while True:
            cols = [int(x) for x in L[k].split()]
            k += 1
            for r in range(n):
                f = L[k].split()
                assert int(f[0]) == r and len(f) == len(cols) + 1
                for c, v in zip(cols, f[1:]):
                    H[r][c] = float(v)
                k += 1
            if cols[-1] == n - 1:
                break
        assert all(v is not None for row in H for v in row)
        out["H"] = H
    except (ValueError, IndexError, AssertionError):
        pass
    try:
        i = [k for k, l in enumerate(L) if l.strip() == "$vibrational_frequencies"][0]
        n = int(L[i + 1].split()[0])
        out["freq"] = [float(L[i + 2 + k].split()[1]) for k in range(n)]
    except (ValueError, IndexError):
        pass
    return out


def main():
    ap = argparse.ArgumentParser()
    for a in ("res", "code", "prereg", "result", "tsv"):
        ap.add_argument("--" + a, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D = os.path.join(S6, DIR)

    # GB.1 the pre-registration is the committed one
    if not os.path.isfile(a.prereg) or sha(a.prereg) != PIN_PREREG:
        stop("the pre-registration given is not the committed %s." % PRE)
    # GB.2 the programs are the committed ones
    for f in ("cs6_forms2b_prepare.py", "cs6_forms2b.py"):
        q = subprocess.run(["git", "-C", a.code, "diff", "--quiet", "HEAD", "--", "phase2.2/" + f])
        r = subprocess.run(["git", "-C", a.code, "cat-file", "-e", "HEAD:phase2.2/" + f], stderr=subprocess.DEVNULL)
        if q.returncode or r.returncode:
            stop("%s is not committed, or differs from its committed version." % f)
    prep = load(os.path.join(a.code, "phase2.2/cs6_forms2b_prepare.py"), "prep")
    if list(prep.ANCHORS) != ANCHORS or prep.NSUB != NSUB or [r[0] for r in prep.RUNS] != ["H_freq"]:
        stop("the committed cs6_forms2b_prepare.py does not hold the anchors and the run this reader was written for.")
    # GB.3 the committed inputs are the ones the committed program forms from committed files (forms2/H_freq's three, byte for byte)
    try:
        F = prep.build(S6)
    except AssertionError as e:
        stop("the committed program does not form forms2b/ from the committed files: %s" % e)
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL + "/" + DIR], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL + "/" + DIR) for t in tracked if t)
    if not set(F) <= tracked:
        stop("files of forms2b/ that the program forms are not committed: %s" % ", ".join(sorted(set(F) - tracked)[:5]))
    for p in sorted(F):
        if rd(os.path.join(D, p)) != F[p]:
            stop("forms2b/%s is not the file the committed program forms from the committed files." % p)
    for f in prep.INPUTS:
        if sha(os.path.join(D, "H_freq", f)) != sha(os.path.join(S6, prep.SRC, f)):
            stop("forms2b/H_freq/%s is not the committed %s/%s byte for byte." % (f, prep.SRC, f))
    # GB.4 the output, if it exists, echoes the committed input beside it
    o = os.path.join(D, "H_freq", "job.out")
    if os.path.isfile(o):
        want = rd(os.path.join(D, "H_freq", "job.inp")).split("\n")
        got = echoed_input(rd(o))
        strip = lambda L: [x.rstrip() for x in L][:max([i + 1 for i, x in enumerate(L) if x.strip()] or [0])]
        if got and strip(got) != strip(want):
            stop("H_freq/job.out does not echo the committed job.inp beside it.")
    # GB.5 the finding this test answers is the committed one
    found = None
    p2 = os.path.join(S6, "forms2.tsv")
    if os.path.isfile(p2):
        for row in csv.DictReader(open(p2), delimiter="\t"):
            if row.get("run") == "H_freq":
                found = (row.get("word"), row.get("checks", ""))
    if found is None or found[0] != "CHECK FAILED" or FOUND not in found[1]:
        stop("the committed forms2.tsv does not hold, for H_freq, CHECK FAILED with \"%s\"." % FOUND)

    # the job log
    exitc = {}
    lp = os.path.join(D, "run_F1.pbs.out")
    if os.path.isfile(lp):
        for l in rd(lp).split("\n"):
            m = re.match(r"^(\S+) orca_exit=(\d+) normal=(\d+)", l)
            if m:
                exitc[m.group(1)] = int(m.group(2))

    rows = []
    for r, job, cap, lv, state, sph, form in prep.RUNS:
        d = os.path.join(D, r)
        o = os.path.join(d, "job.out")
        row = dict(run=r, job=job, level=lv, cap_s=cap, orca_exit=exitc.get(r, ""), status="", cycles="", checks="", reported="", word="", form=form)
        if not os.path.isfile(o):
            row.update(status="NOT RUN", word="NOT SETTLED", checks="not read: no output")
            rows.append(row)
            continue
        t = rd(o)
        began = ("ORCA LEAN-SCF" in t) or re.search(r"^Iteration\s+Energy \(Eh\)", t, re.M) is not None
        normal = "ORCA TERMINATED NORMALLY" in t
        if not began:
            row["status"] = "REFUSED"
        elif normal:
            row["status"] = "ACCEPTED AND ENDED NORMALLY"
        elif row["orca_exit"] == 124:
            row["status"] = "ACCEPTED, STOPPED AT ITS CAP"
        else:
            row["status"] = "ACCEPTED, DID NOT END NORMALLY"
        if not began:
            row.update(checks="not read: no SCF began", word="REFUSED")
            rows.append(row)
            continue
        C, rep = [], []                                   # (what, state, detail)

        def chk(what, got, n, want):
            """a line that must stand once: NOT REACHED if it is absent, FAILS if it stands more than once or says something else"""
            if n == 0:
                C.append((what, NOTR, ""))
            elif n > 1:
                C.append((what, FAILS, "the line stands %d times" % n))
            elif str(got) == str(want):
                C.append((what, HOLD, str(got)))
            else:
                C.append((what, FAILS, "%s, expected %s" % (got, want)))

        chk("electrons", *first(r"Number of Electrons\s+NEL\s+\.\.\.\.\s+(\d+)", t), NEL)
        chk("basis functions", *first(r"^Number of basis functions\s+\.\.\.\s+(\d+)", t), NBF[lv])
        chk("central differences", *one(r"^Central differences\s+\.\.\.\s+(.+?)\s*$", t), "used")
        chk("number of displaced atoms", *one(r"^Number of displaced atoms\s+\.\.\.\s+(\d+)", t), NSUB - len(ANCHORS))
        dl = displaced_list(t)
        want = [i + 1 for i in range(NSUB) if i not in ANCHORS]
        if not dl:
            C.append(("the displaced atoms are the 21 that are not anchors", NOTR, ""))
        elif len(dl) > 1:
            C.append(("the displaced atoms are the 21 that are not anchors", FAILS, "the list stands %d times" % len(dl)))
        elif dl[0] == want:
            C.append(("the displaced atoms are the 21 that are not anchors", HOLD, "ORCA's atoms 1 to 24 without 5, 16 and 24"))
        else:
            C.append(("the displaced atoms are the 21 that are not anchors", FAILS, "ORCA lists %s" % " ".join(str(x) for x in dl[0])))
        chk("number of displacements", *one(r"^Number of displacements\s+\.\.\.\s+(\d+)", t), NDISP)
        hf = hess_file(os.path.join(d, "job.hess"))
        C.append(("ended normally and wrote job.hess", HOLD if (normal and hf is not None) else (NOTR if not normal else FAILS), ""))
        if hf is None:
            C.append(("job.hess holds 72 after $hessian and 24 after $atoms", NOTR if not normal else FAILS, "no job.hess"))
        else:
            got = {k: hf[k] for k in HESS}
            C.append(("job.hess holds 72 after $hessian and 24 after $atoms", HOLD if got == HESS else FAILS, "$hessian %s, $atoms %s" % (got["$hessian"], got["$atoms"])))
        tn, k = one(r"^Total Number of atoms\s+\.\.\.\s+(\d+)", t)
        rep.append("ORCA's \"Total Number of atoms\": %s" % (tn if k == 1 else "the line stands %d times" % k))
        if hf is not None and hf["H"] is not None and len(hf["H"]) == 3 * NSUB:
            idx = [3 * x + c for x in ANCHORS for c in range(3)]
            n = len(hf["H"])
            big = max(max(abs(hf["H"][i][j]), abs(hf["H"][j][i])) for i in idx for j in range(n))
            rep.append("largest absolute element of job.hess in the anchors' rows and columns %.1e (largest of the whole matrix %.4f)" % (big, max(abs(v) for row in hf["H"] for v in row)))
        else:
            rep.append("the matrix of job.hess was not read")
        if hf is not None and hf["freq"] is not None:
            rep.append("job.hess lists %d frequencies, %d of them zero" % (len(hf["freq"]), sum(1 for v in hf["freq"] if v == 0.0)))
        else:
            rep.append("the frequencies of job.hess were not read")
        m = re.findall(r"^Numerical frequency calculation\s+\.\.\.\s+([\d.]+) sec", t, re.M)
        rep.append("ORCA's time for the frequency calculation: %s" % ("%s s" % m[-1] if m else "not printed"))

        row["checks"] = "; ".join("%s: %s%s" % (w, s, " (%s)" % dt if dt else "") for w, s, dt in C)
        row["reported"] = "; ".join(rep)
        states = [s for _, s, _ in C]
        row["word"] = "CHECK FAILED" if FAILS in states else ("WORKS" if all(s == HOLD for s in states) else "NOT SETTLED")
        rows.append(row)

    # the document
    import textwrap
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - FORMS TEST 2B - RESULT", "The held numerical frequencies of FORMS TEST 2 once more, read under a check stated before the run", "=" * W, ""]
    L.append(P("Read by cs6_forms2b.py under %s, which was committed with the inputs before the job was submitted." % PRE))
    L.append("   results repository at %s" % head[:12])
    L.append("   reader               cs6_forms2b.py  sha256 %s" % sha(os.path.join(a.code, "phase2.2/cs6_forms2b.py")))
    L.append("   inputs formed by     cs6_forms2b_prepare.py  sha256 %s" % sha(os.path.join(a.code, "phase2.2/cs6_forms2b_prepare.py")))
    L += ["", P("THE GATES, as they held: GB.1 the pre-registration is the committed one; GB.2 the two programs are the committed ones; GB.3 every input of forms2b/ is the file the committed program forms from the committed files, and the three files of the run are the committed files of forms2/H_freq byte for byte; GB.4 the output that exists echoes the committed input beside it; GB.5 forms2.tsv holds for H_freq the word CHECK FAILED and \"%s\"." % FOUND), ""]
    L += ["=" * W, "RB.1  THE RUN", "=" * W, ""]
    for row in rows:
        L.append("%-10s %-5s  %s" % (row["run"], row["level"], row["word"]))
        L.append(P("form: %s" % row["form"], 3))
        L.append(P("status: %s%s" % (row["status"], "" if row["orca_exit"] == "" else " (orca exit %s)" % row["orca_exit"]), 3))
        L.append(P("checks: %s" % (row["checks"] or "-"), 3))
        if row["reported"]:
            L.append(P("reported, deciding nothing: %s" % row["reported"], 3))
        L.append("")
    L += ["=" * W, "RB.2  WHAT THE WORD SENDS THE NEXT STEP TO (pre-registration, section 5; its words govern)", "=" * W, ""]
    L.append(P("WORKS: held numerical frequencies are used in the pilot's package as tested here, and the pre-registration of DIAGNOSTIC 62 counts 126 displacements for a held frequency calculation and 144 for a free one, 63 and 72 for the Hessian at the start of a search. CHECK FAILED, REFUSED or NOT SETTLED: the form stays out of the pilot's package, no third check is written for the same output, and the printout goes to Jessica."))
    L += ["", P("The sphere of this test carries no charge. It forms no number of a design and no change of a barrier, and it adopts nothing. The energies and the frequencies of a run at HF STO-3G mean nothing and none is read. A second run of one input by one program is not an independent measurement.")]
    L += ["", "Runs: %d. %s." % (len(rows), "; ".join("%s: %d" % (k, sum(1 for r in rows if r["word"] == k)) for k in ("WORKS", "CHECK FAILED", "REFUSED", "NOT SETTLED") if any(r["word"] == k for r in rows)))]
    txt = "\n".join(L) + "\n"
    with open(a.result, "w") as f:
        f.write(txt)
    # the columns of forms2.tsv, in its order; "cycles" stays empty, as it was for H_freq there (no optimisation is made)
    cols = ["run", "job", "level", "cap_s", "orca_exit", "status", "cycles", "checks", "reported", "word", "form"]
    with open(a.tsv, "w") as f:
        f.write("\t".join(cols) + "\n")
        for row in rows:
            f.write("\t".join(str(row[c]) for c in cols) + "\n")
    print(txt, end="")


if __name__ == "__main__":
    main()
