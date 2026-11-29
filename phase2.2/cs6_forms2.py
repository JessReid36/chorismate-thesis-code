#!/usr/bin/env python3
"""cs6_forms2.py - the reader of STAGE 6, FORMS TEST 2, committed before any of its outputs exists.

It answers one question for each of ten runs: did ORCA 6.0.1 on hpc1 accept this form of input, and
does the output show the form did what it was written to do (the three anchors held and no sphere
taken into the optimiser, ORCA's own count of freedoms, the count of displacements of a Hessian, a
Hessian file passed from one job to the next, a gradient file). No sphere of the test carries a
charge: it forms no number of a design and no change of a barrier. The one energy it compares is
that of the control through QMMM with a far sphere of no charge, against D56's committed control.

usage (as cs6_forms2_harvest.sh calls it):
   python3 cs6_forms2.py --res <results repo> --code <code repo> --prereg <pre-registration>
                         --result <result document to write> --tsv <table to write>
If a gate fails it prints why and writes nothing.
"""
import argparse, csv, hashlib, importlib.util, os, re, subprocess, sys

PIN_PREREG = "10392e3cbaace77899e7d50555801d4c6d3c50b28346815567e636544dff6573"
S6REL = "phase2.2/cs_stage6"
DIR = "forms2"
PRE = "STAGE6_FORMS_TEST2_20261129.txt"
NBF = {"WORK": 402, "SMALL": 88}      # D56's G56.6 at def2-SVPD; STO-3G: 5 x (10 C + 6 O) + 8 H
NEL = 118
TOL_E = 1.0e-6                        # Eh: the control through QMMM reproduces D56's control
TOL_X = 1.0e-6                        # A: an atom that is held has not moved
ANCHORS = [4, 15, 23]
NSUB = 24
W = 96
HOLD, FAILS, NOTR = "HOLDS", "FAILS", "NOT REACHED"


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def rd(p):
    with open(p, errors="replace") as f:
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


def num(pattern, text, last=False):
    M = re.findall(pattern, text, re.M)
    if not M:
        return None
    return int(M[-1] if last else M[0])


def fnum(pattern, text):
    M = re.findall(pattern, text, re.M)
    return float(M[-1]) if M else None


def fixed_atoms(text):
    """the atoms ORCA names after 'Fixed atoms used in optimizer', over as many lines as it uses; None if the line is absent"""
    L = text.split("\n")
    for i, l in enumerate(L):
        if l.startswith("Fixed atoms used in optimizer"):
            out = [int(x) for x in l.split("...", 1)[1].split()]
            j = i + 1
            while j < len(L) and L[j].strip() and all(x.isdigit() for x in L[j].split()):
                out += [int(x) for x in L[j].split()]
                j += 1
            return out
    return None


def frames(path):
    """the geometries of an xyz file with one or many frames: a list of lists of (x, y, z)"""
    if not os.path.isfile(path):
        return []
    L = rd(path).split("\n")
    out, i = [], 0
    while i < len(L):
        if not L[i].strip():
            i += 1
            continue
        try:
            n = int(L[i].split()[0])
            F = [tuple(float(x) for x in L[i + 2 + k].split()[1:4]) for k in range(n)]
        except (ValueError, IndexError):
            break
        if any(len(p) != 3 for p in F):
            break
        out.append(F)
        i += n + 2
    return out


def moved(fr, ref, idx):
    """the largest distance, over the frames, of the atoms idx from where ref has them"""
    return max(sum((f[i][c] - ref[i][c]) ** 2 for c in range(3)) ** 0.5 for f in fr for i in idx)


def engrad(path):
    """(number of atoms, number of gradient values) of an ORCA .engrad file, or None"""
    if not os.path.isfile(path):
        return None
    L = [l.strip() for l in rd(path).split("\n")]
    try:
        i = L.index("# Number of atoms")
        n = int(L[i + 2])
        j = L.index("# The current gradient in Eh/bohr")
        g = []
        k = j + 2
        while k < len(L) and not L[k].startswith("#") and L[k]:
            g.append(float(L[k]))
            k += 1
        return n, len(g)
    except (ValueError, IndexError):
        return None


def hess_blocks(path):
    """the sizes ORCA writes after $hessian and $atoms in a .hess file"""
    if not os.path.isfile(path):
        return None
    L = rd(path).split("\n")
    out = {}
    for key in ("$hessian", "$atoms"):
        for i, l in enumerate(L):
            if l.strip() == key:
                try:
                    out[key] = int(L[i + 1].split()[0])
                except (ValueError, IndexError):
                    out[key] = None
                break
    return out


def main():
    ap = argparse.ArgumentParser()
    for a in ("res", "code", "prereg", "result", "tsv"):
        ap.add_argument("--" + a, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D = os.path.join(S6, DIR)

    # GF.1 the pre-registration is the committed one
    if not os.path.isfile(a.prereg) or sha(a.prereg) != PIN_PREREG:
        stop("the pre-registration given is not the committed %s." % PRE)
    # GF.2 the programs are the committed ones
    for f in ("cs6_forms2_prepare.py", "cs6_forms2.py"):
        q = subprocess.run(["git", "-C", a.code, "diff", "--quiet", "HEAD", "--", "phase2.2/" + f])
        r = subprocess.run(["git", "-C", a.code, "cat-file", "-e", "HEAD:phase2.2/" + f], stderr=subprocess.DEVNULL)
        if q.returncode or r.returncode:
            stop("%s is not committed, or differs from its committed version." % f)
    prep = load(os.path.join(a.code, "phase2.2/cs6_forms2_prepare.py"), "prep")
    if list(prep.ANCHORS) != ANCHORS or prep.NSUB != NSUB:
        stop("the committed cs6_forms2_prepare.py does not hold the anchors this reader was written for.")
    # GF.3 the committed inputs are the ones the committed program forms from committed files
    F = prep.build(S6)
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL + "/" + DIR], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL + "/" + DIR) for t in tracked if t)
    inputs = set(F)
    if not inputs <= tracked:
        stop("files of forms2/ that the program forms are not committed: %s" % ", ".join(sorted(inputs - tracked)[:5]))
    for p in sorted(F):
        if rd(os.path.join(D, p)) != F[p]:
            stop("forms2/%s is not the file the committed program forms from the committed files." % p)
    # GF.4 every output that exists echoes, as the input it ran, the committed input beside it
    runs = [r[0] for r in prep.RUNS]
    for r in runs:
        o = os.path.join(D, r, "job.out")
        if os.path.isfile(o):
            want = rd(os.path.join(D, r, "job.inp")).split("\n")
            got = echoed_input(rd(o))
            strip = lambda L: [x.rstrip() for x in L][:max([i + 1 for i, x in enumerate(L) if x.strip()] or [0])]
            if got and strip(got) != strip(want):
                stop("%s/job.out does not echo the committed job.inp beside it." % r)
    # GF.5 D56's committed energies of the control
    E56 = {}
    for row in csv.DictReader(open(os.path.join(S6, "d56.tsv")), delimiter="\t"):
        if row["run"] in ("SV_C_ctl_R", "SV_C_ctl_TS"):
            E56[row["run"][-2:].lstrip("_")] = float(row["E_Eh"])
    if set(E56) != {"R", "TS"}:
        stop("d56.tsv does not hold D56's energies of the control at R and at TS.")
    # the job logs
    exitc, copied = {}, None
    for j in prep.JOBS:
        lp = os.path.join(D, "run_%s.pbs.out" % j)
        if os.path.isfile(lp):
            for l in rd(lp).split("\n"):
                m = re.match(r"^(\S+) orca_exit=(\d+) normal=(\d+)", l)
                if m:
                    exitc[m.group(1)] = int(m.group(2))
                if l.startswith("H_irc freq.hess copied from H_freq/job.hess cp_exit=0"):
                    copied = True
                elif l.startswith("H_irc:") or (l.startswith("H_irc freq.hess copied") and copied is None):
                    copied = False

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

        def chk(what, got, want, reached=True):
            if not reached or got is None:
                C.append((what, NOTR, ""))
            elif got == want:
                C.append((what, HOLD, ""))
            else:
                C.append((what, FAILS, "%s, expected %s" % (got, want)))

        ref = frames(os.path.join(d, "combined.xyz"))[0]
        nsph = len(ref) - NSUB
        held = [x for x in ANCHORS] + list(range(NSUB, NSUB + nsph))
        chk("electrons", num(r"Number of Electrons\s+NEL\s+\.\.\.\.\s+(\d+)", t), NEL)
        chk("basis functions", num(r"^Number of basis functions\s+\.\.\.\s+(\d+)", t), NBF[lv])
        ncyc = len(re.findall(r"GEOMETRY OPTIMIZATION CYCLE", t))

        if r in ("G_R", "G_TS"):
            E = fnum(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)
            if not normal or E is None:
                C.append(("energy against D56's control", NOTR, ""))
            else:
                dE = E - E56[state]
                C.append(("energy against D56's control", HOLD if abs(dE) <= TOL_E else FAILS, "%+.1e Eh" % dE))
            for lab, pat in (("force field's part", r"^FINAL SINGLE POINT ENERGY \(MM\)\s+(-?\d+\.\d+)"), ("sum", r"^FINAL SINGLE POINT ENERGY \(QM/MM\)\s+(-?\d+\.\d+)"),
                             ("LJ interaction", r"^LJ interaction\s+(-?\d+\.\d+)")):
                v = fnum(pat, t)
                rep.append("%s %s" % (lab, "not printed" if v is None else "%.10f Eh" % v))
        if r.startswith("H_opt") or r == "H_ts":
            row["cycles"] = ncyc
            chk("size of region for optimizer", num(r"^Size of region for optimizer\s+\.\.\.\s+(\d+)", t), NSUB)
            chk("fixed atoms used in optimizer", fixed_atoms(t), ANCHORS)
            if r == "H_ts":
                chk("degrees of freedom", num(r"^The number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t), 72)
            else:
                chk("degrees of freedom", num(r"^Number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t), 63)
            C.append(("a first cycle finished", HOLD if ncyc >= 2 else NOTR, "%d cycle(s) begun" % ncyc))
            fr = frames(os.path.join(d, "job_trj.xyz"))
            ok = [f for f in fr if len(f) == len(ref)]
            if ncyc < 2 or len(ok) < 2 or len(ok) != len(fr):
                C.append(("anchors and spheres where the input has them", NOTR, "%d geometries of %d atoms in job_trj.xyz" % (len(ok), len(ref))))
            else:
                m = moved(ok, ref, held)
                C.append(("anchors and spheres where the input has them", HOLD if m <= TOL_X else FAILS, "largest move %.1e A over %d geometries" % (m, len(ok))))
                rep.append("largest move of a moving atom %.4f A" % moved(ok, ref, [i for i in range(NSUB) if i not in ANCHORS]))
        if r == "H_ts":
            nd = num(r"Number of displacements\s+\.\.\.\s+(\d+)", t)
            rep.append("displacements of the Hessian at the start: %s" % ("not printed" if nd is None else nd))
        if r == "H_freq":
            chk("number of displacements", num(r"Number of displacements\s+\.\.\.\s+(\d+)", t), 63)
            hb = hess_blocks(os.path.join(d, "job.hess"))
            C.append(("ended normally and wrote job.hess", HOLD if (normal and hb is not None) else (NOTR if not normal else FAILS), ""))
            rep.append("job.hess: " + ("not written" if hb is None else "$hessian %s, $atoms %s" % (hb.get("$hessian"), hb.get("$atoms"))))
        if r == "H_irc":
            C.append(("the Hessian file was copied by the job", HOLD if copied else (NOTR if copied is None else FAILS), ""))
            trj = sorted(f for f in os.listdir(d) if re.match(r"^job_IRC.*_trj\.xyz$", f))
            best, note = None, "no IRC trajectory file"
            for f in trj:
                fr = frames(os.path.join(d, f))
                if fr and all(len(g) == len(ref) for g in fr) and (best is None or len(fr) > len(best[1])):
                    best = (f, fr, held)
            if best is None:
                for f in trj:
                    fr = frames(os.path.join(d, f))
                    if fr and all(len(g) == NSUB for g in fr) and (best is None or len(fr) > len(best[1])):
                        best = (f, fr, ANCHORS)
            if best is None or len(best[1]) < 2:
                C.append(("an IRC trajectory with at least two geometries", NOTR, note if best is None else "%s holds %d" % (best[0], len(best[1]))))
                C.append(("anchors where the input has them", NOTR, ""))
            else:
                C.append(("an IRC trajectory with at least two geometries", HOLD, "%s holds %d of %d atoms" % (best[0], len(best[1]), len(best[1][0]))))
                m = moved(best[1], ref, best[2])
                C.append(("anchors where the input has them", HOLD if m <= TOL_X else FAILS, "largest move %.1e A%s" % (m, "" if len(best[2]) > 3 else "; the file does not hold the sphere")))
            rep.append("IRC trajectory files: %s" % (", ".join(trj) or "none"))
        if r == "Q_engrad":
            g = engrad(os.path.join(d, "job.engrad"))
            if not normal:
                C.append(("job.engrad holds 27 atoms and 81 values", NOTR, ""))
            else:
                C.append(("job.engrad holds 27 atoms and 81 values", HOLD if g == (27, 81) else FAILS, "not read" if g is None else "%d atoms, %d values" % g))

        row["checks"] = "; ".join("%s: %s%s" % (w, s, " (%s)" % dt if dt else "") for w, s, dt in C)
        row["reported"] = "; ".join(rep)
        states = [s for _, s, _ in C]
        row["word"] = "CHECK FAILED" if FAILS in states else ("WORKS" if all(s == HOLD for s in states) else "NOT SETTLED")
        rows.append(row)

    # the document
    import textwrap
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - FORMS TEST 2 - RESULT", "Does ORCA 6.0.1 on hpc1 accept each new form of input that the pilot relaxation needs", "=" * W, ""]
    L.append(P("Read by cs6_forms2.py under %s, which was committed with the inputs before any job was submitted." % PRE))
    L.append("   results repository at %s" % head[:12])
    L.append("   reader               cs6_forms2.py  sha256 %s" % sha(os.path.join(a.code, "phase2.2/cs6_forms2.py")))
    L.append("   inputs formed by     cs6_forms2_prepare.py  sha256 %s" % sha(os.path.join(a.code, "phase2.2/cs6_forms2_prepare.py")))
    L += ["", P("THE GATES, as they held: GF.1 the pre-registration is the committed one; GF.2 the two programs are the committed ones; GF.3 every input of forms2/ is the file the committed program forms from the committed files; GF.4 every output that exists echoes the committed input beside it; GF.5 d56.tsv holds D56's energies of the control at R and at TS."), ""]
    L += ["=" * W, "RF.1  EACH RUN", "=" * W, ""]
    for row in rows:
        L.append("%-10s %-5s  %s" % (row["run"], row["level"], row["word"]))
        L.append(P("form: %s" % row["form"], 3))
        L.append(P("status: %s%s%s" % (row["status"], "" if row["orca_exit"] == "" else " (orca exit %s)" % row["orca_exit"],
                                        "" if row["cycles"] == "" else "; optimisation cycles begun %s" % row["cycles"]), 3))
        L.append(P("checks: %s" % (row["checks"] or "-"), 3))
        if row["reported"]:
            L.append(P("reported, deciding nothing: %s" % row["reported"], 3))
        L.append("")
    cnt = {}
    for row in rows:
        cnt[row["word"]] = cnt.get(row["word"], 0) + 1
    L += ["=" * W, "RF.2  WHAT EACH WORD SENDS THE NEXT STEP TO (pre-registration, section 4; its words govern)", "=" * W, ""]
    L.append(P("WORKS: the form is used in the pilot's package as it was tested. REFUSED, CHECK FAILED or NOT SETTLED: the form is not used in the pilot's package until a dated note says how it is mended and a run shows it. Where what ORCA prints differs from what the draft of DIAGNOSTIC 62 says it prints, the pre-registration of DIAGNOSTIC 62 is worded to this result."))
    L += ["", P("No sphere of this test carries a charge. It forms no number of a design and no change of a barrier, and it adopts nothing. The energies of its runs at HF STO-3G mean nothing and none is read.")]
    L += ["", "Runs: %d. %s." % (len(rows), "; ".join("%s: %d" % (k, cnt[k]) for k in ("WORKS", "CHECK FAILED", "REFUSED", "NOT SETTLED") if k in cnt))]
    txt = "\n".join(L) + "\n"
    with open(a.result, "w") as f:
        f.write(txt)
    cols = ["run", "job", "level", "cap_s", "orca_exit", "status", "cycles", "checks", "reported", "word", "form"]
    with open(a.tsv, "w") as f:
        f.write("\t".join(cols) + "\n")
        for row in rows:
            f.write("\t".join(str(row[c]) for c in cols) + "\n")
    print(txt, end="")


if __name__ == "__main__":
    main()
