#!/usr/bin/env python3
"""cs6_d62_levels.py - the comparison of STAGE6_DIAGNOSTIC62_NOTE1_20261201.txt: the free control's geometry in vacuo at
B3LYP-D3BJ/def2-SVP (relax/S6-C, committed since 21 October 2026) and at CAM-B3LYP-D3BJ/def2-SVPD (d62's free arm).

   python3 cs6_d62_levels.py --res <results repo> --code <code repo> --result <file>

It decides nothing and is not a reading of DIAGNOSTIC 62 (the note, section 5). It reads committed files only and stops,
writing nothing, if the note is not the committed one, if a file it reads is not committed or is changed, if an input does
not open with the level the note names, if the two structures of a pair did not start from the same frame-42436
structure, or if a B3LYP structure is not a converged one. A CAM-B3LYP structure that is not there yet, or did not
converge, is said so and not compared. Geometry is read with the committed wp4_analyse.py. Standard library only."""
import argparse, hashlib, importlib.util, math, os, re, subprocess, sys, textwrap

PIN_NOTE = "fedf60922b94e5b82cd7669d8c3075955d42ffcc2b2f4095ecdc0393c3104db9"
S6REL = "phase2.2/cs_stage6"
NOTE = "STAGE6_DIAGNOSTIC62_NOTE1_20261201.txt"
LINE_B = "! B3LYP D3BJ def2-SVP def2/J RIJCOSX TightSCF"
LINE_C = "! CAM-B3LYP D3BJ def2-SVPD def2/J RIJCOSX TightSCF"
PAIRS = (("reactant", "relax/S6-C/R_opt", "d62/F_R0", "frame_42436/reactant_qm.xyz"),
         ("TS", "relax/S6-C/TS_opt2", "d62/F_ts", "frame_42436/transition_state_qm.xyz"))
NSUB = 24
BRK, FRM, FOLD, DIH = (7, 8), (0, 12), (4, 23), (7, 8, 17, 19)
SAME = 1e-6      # A: the two starts of a pair against the frame's structure
W = 100


def stop(msg):
    print("THE COMPARISON STOPPED: %s\nNothing was written." % msg)
    sys.exit(1)


def dihedral(p0, p1, p2, p3):
    sub = lambda a, b: [a[i] - b[i] for i in range(3)]
    cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    dot = lambda a, b: sum(a[i] * b[i] for i in range(3))
    b0, b1, b2 = sub(p0, p1), sub(p2, p1), sub(p3, p2)
    n = math.sqrt(dot(b1, b1))
    b1 = [x / n for x in b1]
    v = [b0[i] - dot(b0, b1) * b1[i] for i in range(3)]
    w = [b2[i] - dot(b2, b1) * b1[i] for i in range(3)]
    return math.degrees(math.atan2(dot(cross(b1, v), w), dot(v, w)))


def main():
    ap = argparse.ArgumentParser()
    for x in ("res", "code", "result"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)

    def committed(repo, rel):
        e = subprocess.run(["git", "-C", repo, "cat-file", "-e", "HEAD:" + rel], stderr=subprocess.DEVNULL).returncode == 0
        return e and subprocess.run(["git", "-C", repo, "diff", "--quiet", "HEAD", "--", rel]).returncode == 0 and os.path.isfile(os.path.join(repo, rel))

    for f in ("cs6_d62_levels.py", "wp4_analyse.py"):
        if not committed(a.code, "phase2.2/" + f):
            stop("%s is not committed in the code repository, or differs from its committed version." % f)
    spec = importlib.util.spec_from_file_location("w4", os.path.join(a.code, "phase2.2", "wp4_analyse.py"))
    w4 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(w4)

    def need(rel):
        if not committed(a.res, S6REL + "/" + rel):
            stop("%s is not committed in the results repository, or is changed." % rel)
        return open(os.path.join(S6, rel), errors="replace").read()

    def there(rel):
        return committed(a.res, S6REL + "/" + rel)

    note = need(NOTE)
    if hashlib.sha256(open(os.path.join(S6, NOTE), "rb").read()).hexdigest() != PIN_NOTE:
        stop("%s is not the note this program was written under." % NOTE)

    def xyz(rel):
        L = need(rel).split("\n")
        n = int(L[0].split()[0])
        return [l.split()[0] for l in L[2:2 + n]][:NSUB], [[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]][:NSUB]

    def ended(t):
        return t.count("GEOMETRY OPTIMIZATION CYCLE"), "THE OPTIMIZATION HAS CONVERGED" in t, "ORCA TERMINATED NORMALLY" in t

    d = lambda X, p: math.dist(X[p[0]], X[p[1]])
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    last_par = lambda rel: " ".join(need(rel).strip().split("\n\n")[-1].split())
    res_a = sorted(os.path.relpath(t, S6REL) for t in tracked if re.match(r"^%s/STAGE6_DIAGNOSTIC62_ROUND1A_RESULT_\d{8}\.txt$" % re.escape(S6REL), t))
    res_b = sorted(os.path.relpath(t, S6REL) for t in tracked if re.match(r"^%s/STAGE6_DIAGNOSTIC62_ROUND1B_RESULT_\d{8}\.txt$" % re.escape(S6REL), t))
    words = {"reactant": "not read yet (the first part's result is not committed)", "TS": "not read yet (the chains' result is not committed)"}
    if len(res_a) == 1:
        m = re.search(r"R62\.3 F_R0: ([A-Z ]+)\.", last_par(res_a[0]))
        words["reactant"] = "R62.3 F_R0: %s (%s)" % (m.group(1) if m else "not read, R62.1 stopped the reading", res_a[0])
    if len(res_b) == 1:
        m = re.search(r"Free arm: R62\.4 (PASSED|NO TS)", last_par(res_b[0]))
        words["TS"] = "R62.4, free arm: %s (%s)" % (m.group(1) if m else "not read", res_b[0])

    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - NOTE 1 - RESULT", "The free control's geometry in vacuo at two levels of theory. It decides nothing.", "=" * W, "",
         P("Made by cs6_d62_levels.py under %s, which was committed before any output of d62 was read. B is B3LYP-D3BJ/def2-SVP (relax/S6-C, 21 October 2026); C is CAM-B3LYP-D3BJ/def2-SVPD (d62's free arm). Both are the control alone, free, in vacuo, each pair started from the same frame-42436 structure. Distances in A, the dihedral in degrees." % NOTE),
         "   results repository at %s" % head[:12],
         "   cs6_d62_levels.py      sha256 %s" % hashlib.sha256(open(os.path.join(a.code, "phase2.2", "cs6_d62_levels.py"), "rb").read()).hexdigest(), ""]
    summary = []
    for kind, pb, pc, pf in PAIRS:
        L += ["=" * W, "THE %s" % kind.upper(), "=" * W, ""]
        el, XF = xyz(pf)
        nm = lambda i: el[i][0] + str(i)
        if not need(pb + "/job.inp").startswith(LINE_B):
            stop("%s/job.inp does not open with \"%s\"." % (pb, LINE_B))
        cyc, conv, norm = ended(need(pb + "/job.out"))
        if not (conv and norm):
            stop("%s is not a converged optimisation that ended normally." % pb)
        _, XB = xyz(pb + "/job.xyz")
        sb = max(math.dist(p, q) for p, q in zip(xyz(pb + "/combined.xyz")[1], XF))
        if sb > SAME:
            stop("%s did not start from %s (they differ by %.1e A)." % (pb, pf, sb))
        L.append(P("B: %s, converged in %d cycles; it started from %s (largest difference %.1e A)." % (pb, cyc, pf, sb), 3))
        if not there(pc + "/job.out"):
            L += [P("C: %s has no committed output yet. NOT COMPARED." % pc, 3), ""]
            summary.append("The %s: not compared, %s has no committed output yet." % (kind, pc))
            continue
        if not need(pc + "/job.inp").startswith(LINE_C):
            stop("%s/job.inp does not open with \"%s\"." % (pc, LINE_C))
        sc = max(math.dist(p, q) for p, q in zip(xyz(pc + "/start.xyz")[1], XF))
        if sc > SAME:
            stop("%s did not start from %s (they differ by %.1e A)." % (pc, pf, sc))
        cyc, conv, norm = ended(need(pc + "/job.out"))
        if not (cyc >= 1 and conv and norm and there(pc + "/job.xyz")):
            L += [P("C: %s did not converge (%d cycles begun; ORCA's word CONVERGED %s; normal end %s). NOT COMPARED. Its word in d62: %s." % (
                pc, cyc, "printed" if conv else "not printed", "yes" if norm else "no", words[kind]), 3), ""]
            summary.append("The %s: not compared, %s did not converge." % (kind, pc))
            continue
        _, XC = xyz(pc + "/job.xyz")
        passed = (": PASSED" in words[kind])
        L.append(P("C: %s, converged in %d cycles; it started from the same structure (largest difference %.1e A). Its word in d62: %s.%s" % (
            pc, cyc, sc, words[kind], "" if passed else " IT DID NOT PASS (or is not read yet): the numbers below are printed for the record and say little."), 3))
        L += ["", "   %-26s %10s %10s %10s %12s" % ("", "frame", "B", "C", "C minus B")]
        keep = {}
        for label, f in (("O7-C8", lambda X: d(X, BRK)), ("C0-C12", lambda X: d(X, FRM)), ("C4-O23", lambda X: d(X, FOLD)),
                         ("dihedral O7-C8-C17-O19", lambda X: dihedral(*[X[i] for i in DIH]))):
            vf, vb, vc = f(XF), f(XB), f(XC)
            dl = vc - vb
            if label.startswith("dihedral"):
                dl = (dl + 180.0) % 360.0 - 180.0
                L.append("   %-26s %+10.1f %+10.1f %+10.1f %+12.1f" % (label, vf, vb, vc, dl))
            else:
                L.append("   %-26s %10.3f %10.3f %10.3f %+12.3f" % (label, vf, vb, vc, dl))
            keep[label] = dl
        bonds = [b for b in w4.BONDS if tuple(sorted(b)) != tuple(sorted(BRK))]
        dif = sorted(((d(XC, b) - d(XB, b), b) for b in bonds), key=lambda x: -abs(x[0]))
        rms = math.sqrt(sum(x[0] ** 2 for x in dif) / len(dif))
        L += ["", P("The %d bonds of the committed list, O7-C8 apart: the three largest differences C minus B are %s; root mean square %.4f A." % (
            len(bonds), ", ".join("%s-%s %+.3f A" % (nm(b[0]), nm(b[1]), x) for x, b in dif[:3]), rms), 3)]
        fit = lambda A, B: w4.superpose([list(p) for p in A], [list(p) for p in B])[1]
        rcb, rcf, rbf = fit(XB, XC), fit(XF, XC), fit(XF, XB)
        L += [P("RMSD of the 24 atoms after the best rigid fit: C against B %.3f A; C against the frame's %.3f A; B against the frame's %.3f A." % (rcb, rcf, rbf), 3), ""]
        summary.append("The %s%s: between the two levels O7-C8 differs by %+.3f A, C0-C12 by %+.3f A and C4-O23 by %+.3f A (C minus B); the largest difference of another bond is %+.3f A (%s-%s), the root mean square over the %d bonds %.4f A; RMSD %.3f A." % (
            kind, "" if passed else " (C did not pass in d62, or is not read yet)", keep["O7-C8"], keep["C0-C12"], keep["C4-O23"], dif[0][0], nm(dif[0][1][0]), nm(dif[0][1][1]), len(bonds), rms, rcb))
    L += ["=" * W, "WHAT THIS IS NOT (the note, sections 4 and 5, in short; its own words govern)", "=" * W, "",
          P("In vacuo: it does not measure what the level does to a geometry inside the enzyme, which is where the frozen structures come from. The functional and the basis change together. Where the two levels end in different folds, C0-C12, C4-O23, the dihedral and the RMSD compare two conformers and say little about the level; bond lengths still compare like with like. One frame, no charges. Direction on any barrier or lowering: NOT KNOWN; nothing here is converted into an energy. It decides nothing, is no reading of R62.1 to R62.13, and is not quoted as a result."), "",
          P(" ".join(summary) + " This decides nothing (NOTE 1 to DIAGNOSTIC 62).")]
    with open(a.result, "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
