#!/usr/bin/env python3
"""cs6_d62z.py - reads the folder d62z/ of DIAGNOSTIC 62: AMENDMENT 1's remedy at the held control's R0 (A1.6, with A1.4's
a to c), formed under STAGE6_DIAGNOSTIC62_NOTE7_20261208.txt. The readings of the control at TightOpt stand as
committed; this reader adds no rule.

   python3 cs6_d62z.py --res <results repo> --code <code repo> --prereg <the text> --amend <AMENDMENT 1> --note <NOTE 7> --result <file> --tsv <file>

For each of Htp_R0 and Htm_R0 (Ht_R0's last geometry moved 0.10 A along its one imaginary mode, C0-C12 shorter and
longer, and re-optimised with ORCA's TightOpt thresholds):
  T1  the optimisation, read as the control at TightOpt read Ht_R0: section 4, (a) to (e), with the readings of the
      text for the control that round 1 made; the thresholds ORCA printed must be TightOpt's.
  T2  its frequency job, by A1.1: every imaginary value of the 63 by 63 block of the moving atoms, no tolerance.
  A MINIMUM: T1 PASSED and T2 none.
THE CHOICE (A1.4, c): one of the two is a minimum: that one. Both: the one with the lower dianion single point at
def2-SVPD; where they differ by less than 0.01 kcal/mol, p; both are printed. Neither: NOT RESOLVED.
P7 (A1.6), beside and never in place of B: from the minimum found, E(Ht_ts) - E(it) and dR0 = E(it) - E(Hm_rirc) at
def2-SVPD and def2-TZVPD from the dianion single points on the last geometries, with the first numbers (from Ht_R0,
which is not a minimum) beside them. NOT RESOLVED: the first numbers stay, named as from a structure that is not one.
T3's barrier is not formed and is not changed. Printed beside, deciding nothing: each re-optimisation's dianion less
Ht_R0's; how far it lies from Ht_R0 and from Hm_rirc; the load on the anchors (as R62.9).

This program is the reader of the control at TightOpt (cs6_d62t.py) with the structures exchanged: its helpers, its
gates and the routines that read a structure by T1 and count a frequency job are that program's lines, with the
exchanges NOTE 7's bundle names; the choice and P7 are written here.

GATES (a gate that fails writes nothing): the amendment, the text and NOTE 7 by sha256; every program used committed
and unmodified; d62z's inputs are what the committed cs6_d62z_prepare.py forms from the committed files of d62t, and
its in-job program is the code repository's cs6_d62_stage3.py; round 1's chains and NOTE 3's re-optimisations are
committed and read as AMENDMENT 1 has them; the control at TightOpt is committed with exactly one result, which reads
Ht_R0 PASSED by T1, THE TS HOLDS and Ht_R0 NOT A MINIMUM, and whose T4 numbers this reader forms anew from the
committed outputs and finds the same; the Hessian routine of round 1's reader reproduces ORCA's list for relax/S6-C
(0.10 cm-1); every output echoes the input beside it; every link is byte for byte; no anchor and no sphere moved and
ORCA's fixed atoms are 4, 15 and 23 alone; what this reader counts equals what the in-job program recorded. The in-job program's words decide nothing here. Helpers are loaded from the committed cs6_d62a.py and
cs6_d62b.py. Needs numpy."""
import argparse, importlib.util, os, re, subprocess, sys, textwrap

PIN_PREREG = "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"
PIN_AMEND = "726fdcea9469236950bf7e1d85aeaf08f0bf3aa9ee68ab15b2cc9eccf3951684"
PIN_NOTE = "f53c0851c08730d8c7c6d2d6d52dcfee88c533457ae04e685199e3eff0c93241"
S6REL = "phase2.2/cs_stage6"
DIR, D62T, D62, D62H = "d62z", "d62t", "d62", "d62h"
PRE = "STAGE6_DIAGNOSTIC62_20261130.txt"
AMEND = "STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt"
NOTE = "STAGE6_DIAGNOSTIC62_NOTE7_20261208.txt"
USES = ("cs6_d62z.py", "cs6_d62z_prepare.py", "cs6_d62_stage3.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d62_prepare.py",
        "cs6_d40.py", "cs6_d33b.py", "cs6_d56.py", "wp4_analyse.py", "cs5_grid.py")
NSUB = 24
R_BRK_MAX, R_FRM_MIN = 1.80, 2.40     # A, P5's distances
INTEGRITY, COLLAPSE = 0.15, 1.2       # A (section 4, d; STAGE6_CRITERIA)
HESS_TOL = 0.10                       # cm-1, as round 1's reader
MOVE_TOL = 1e-6                       # A
TIGHT = (("TolE", 1.0e-6), ("TolMAXG", 1.0e-4), ("TolRMSG", 3.0e-5), ("TolMAXD", 1.0e-3), ("TolRMSD", 6.0e-4))   # ORCA's TightOpt
CLOSE = 0.01                          # kcal/mol (A1.4, c)
BRK, FRM = (7, 8), (0, 12)
DIH = (7, 8, 17, 19)
HESS_REF = "relax/S6-C/TS_opt2"
REACT = "Hm_rirc"                     # the held control's reactant end (NOTE 3; NOTE 4, section 3)
END, TS = "Ht_R0", "Ht_ts"            # the control's R0 and TS at TightOpt (d62t)
W = 100


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def tol_values(t):
    """ORCA's convergence tolerances as it printed them: name -> value"""
    k = t.find("Convergence Tolerances:")
    out = {}
    if k >= 0:
        for l in t[k:].split("\n")[1:8]:
            m = re.match(r"^.*?\s+(Tol\w+)\s+\.+\s+(\S+)", l)
            if m:
                try:
                    out[m.group(1)] = float(m.group(2))
                except ValueError:
                    pass
    return out


def is_tight(tol):
    return all(n in tol and abs(tol[n] - v) <= 1e-12 for n, v in TIGHT)


def tol_words(tol):
    return ", ".join("%s %.1e" % (n, tol[n]) for n, _ in TIGHT if n in tol) or "not printed"


def last_convergence(t):
    """the last table of geometry convergence: item -> (value, tolerance, converged)"""
    k = t.rfind("|Geometry convergence|")
    if k < 0:
        return {}
    T = {}
    for l in t[k:].split("\n")[3:9]:
        m = re.match(r"^\s+(Energy change|RMS gradient|MAX gradient|RMS step|MAX step)\s+(-?\d\.\d+)\s+(\d\.\d+)\s+(\w+)", l)
        if m:
            T[m.group(1)] = (float(m.group(2)), float(m.group(3)), m.group(4))
    return T


def main():
    ap = argparse.ArgumentParser()
    for x in ("res", "code", "prereg", "amend", "note", "result", "tsv"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D, DT, D1, DH = (os.path.join(S6, x) for x in (DIR, D62T, D62, D62H))
    P2 = os.path.join(a.code, "phase2.2")

    # ---- gate: the programs
    for f in USES:
        q = subprocess.run(["git", "-C", a.code, "diff", "--quiet", "HEAD", "--", "phase2.2/" + f])
        r = subprocess.run(["git", "-C", a.code, "cat-file", "-e", "HEAD:phase2.2/" + f], stderr=subprocess.DEVNULL)
        if q.returncode or r.returncode:
            print("THE READER STOPPED AT A GATE: %s is not committed, or differs from its committed version.\nNothing was written." % f)
            sys.exit(1)
    a1 = load(os.path.join(P2, "cs6_d62a.py"), "a1")
    b = load(os.path.join(P2, "cs6_d62b.py"), "b")
    stop, rd, sha, dist = a1.stop, a1.rd, a1.sha, a1.dist
    if not os.path.isfile(a.prereg) or sha(a.prereg) != PIN_PREREG:
        stop("the pre-registration given is not the committed %s." % PRE)
    if not os.path.isfile(a.amend) or sha(a.amend) != PIN_AMEND:
        stop("the amendment given is not the committed %s." % AMEND)
    if not os.path.isfile(a.note) or sha(a.note) != PIN_NOTE:
        stop("the note given is not the committed %s." % NOTE)
    try:
        import numpy as np
    except ImportError:
        stop("numpy is not installed; this reader needs it.")
    prep, prept, d40, d33b, d56, w4 = (load(os.path.join(P2, f), n) for f, n in (
        ("cs6_d62_prepare.py", "prep"), ("cs6_d62z_prepare.py", "prept"), ("cs6_d40.py", "d40"), ("cs6_d33b.py", "d33b"),
        ("cs6_d56.py", "d56"), ("wp4_analyse.py", "w4")))
    H2K = d56.H2K
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL) for t in tracked if t)
    if (AMEND not in tracked) or (PRE not in tracked) or (NOTE not in tracked):
        stop("%s, %s or %s is not committed in the results repository." % (AMEND, PRE, NOTE))

    # ---- gate: d62z's inputs
    try:
        F = prept.build(S6)
    except (AssertionError, OSError) as e:
        stop("the committed cs6_d62z_prepare.py does not form d62z/ from the committed files of d62t: %s" % e)
    for p in sorted(F):
        if DIR + "/" + p not in tracked or rd(os.path.join(D, p)) != F[p]:
            stop("d62z/%s is not committed, or is not the file the committed prepare program forms from the committed files." % p)
    if a1.cmp_bytes(os.path.join(P2, prept.STAGE3), os.path.join(D, prept.STAGE3)) is False:
        stop("d62z/%s is not the in-job program of the code repository." % prept.STAGE3)

    # ---- gate: round 1's chains, committed, as read
    firsts = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_ROUND1B_RESULT_\d{8}\.txt$", t))
    if len(firsts) != 1 or D62 + "/HPC_MANIFEST.sha256" not in tracked:
        stop("round 1's chains are not committed in the results repository (their manifest and exactly one ROUND1B result).")
    r1 = rd(os.path.join(S6, firsts[0]))
    k = r1.find("THE CONTROL'S CHAIN, HELD ARM")
    flat = " ".join((r1[k:r1.find("R62.9", k)] if k >= 0 else "").split())
    ts_word = re.search(r"R62\.4: (PASSED|NO TS)", flat)
    p5_word = re.search(r"R62\.5: (PASSED|NO PATH)(?: \(P5: (passed|not passed))?", flat)
    if not ts_word or not p5_word or (ts_word.group(1), p5_word.group(1), p5_word.group(2)) != ("PASSED", "NO PATH", "passed"):
        stop("the held arm of %s does not read R62.4 PASSED and R62.5 NO PATH with P5 passed, which AMENDMENT 1 was written on." % firsts[0])

    # ---- gate: NOTE 3's reactant, committed, as read
    thirds = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_NOTE3_RESULT_\d{8}\.txt$", t))
    if len(thirds) != 1 or D62H + "/HPC_MANIFEST.sha256" not in tracked:
        stop("NOTE 3's re-optimisations are not committed in the results repository (their manifest and exactly one NOTE 3 result).")
    if "N3.1 %s: A MINIMUM" % REACT not in " ".join(rd(os.path.join(S6, thirds[0])).split()):
        stop("%s does not read %s A MINIMUM." % (thirds[0], REACT))
    for f in ("job.out", "job.xyz"):
        if "%s/%s/%s" % (D62H, REACT, f) not in tracked:
            stop("%s/%s/%s is not committed." % (D62H, REACT, f))
    t_react = rd(os.path.join(DH, REACT, "job.out"))
    if not is_tight(tol_values(t_react)):
        stop("%s/%s did not run with TightOpt's thresholds." % (D62H, REACT))
    h = b.hess_file(np, os.path.join(DH, REACT + "freq", "job.hess"))
    if h is None or len(h[1]) != NSUB:
        stop("%s/%sfreq holds no readable Hessian file of 24 atoms." % (D62H, REACT))
    w_react = b.block_wavenumbers(np, h[0], h[1], prep.MOVING)
    if any(v < 0 for v in w_react):
        stop("%s/%sfreq holds an imaginary value by the count without a tolerance." % (D62H, REACT))
    react_lowest = float(min(w_react))

    # ---- gate: the control at TightOpt, collected, committed, and read as NOTE 7 was written on
    tights = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_AMENDMENT1_CONTROL_RESULT_\d{8}\.txt$", t))
    if len(tights) != 1 or D62T + "/HPC_MANIFEST.sha256" not in tracked:
        stop("the control at TightOpt is not committed in the results repository (its manifest and exactly one result).")
    rt = " ".join(rd(os.path.join(S6, tights[0])).split())
    if "Ht_R0 PASSED" not in rt or "so THE TS HOLDS" not in rt or "so Ht_R0 is NOT A MINIMUM" not in rt:
        stop("%s does not read Ht_R0 PASSED by T1, THE TS HOLDS and Ht_R0 NOT A MINIMUM, which NOTE 7 was written on." % tights[0])
    m7 = re.search(r"dR0 = E\(Ht_R0\) - E\(%s\): (-?\d+\.\d+) kcal/mol at def2-SVPD, (-?\d+\.\d+) at def2-TZVPD\. E\(Ht_ts\) - E\(Ht_R0\): (\d+\.\d+) and (\d+\.\d+) kcal/mol" % REACT, rt)
    if not m7:
        stop("%s does not hold T4's numbers." % tights[0])
    said_dR0, said_P7 = (float(m7.group(1)), float(m7.group(2))), (float(m7.group(3)), float(m7.group(4)))
    for f in (END + "/job.xyz", END + "/job.out", TS + "/job.xyz", TS + "/job.out"):
        if "%s/%s" % (D62T, f) not in tracked:
            stop("%s/%s is not committed." % (D62T, f))

    # ---- gate: the Hessian routine on the committed control Hessian of relax/S6-C
    ref = b.hess_file(np, os.path.join(S6, HESS_REF, "job.hess"))
    lst = b.orca_list(rd(os.path.join(S6, HESS_REF, "job.out"))) if os.path.isfile(os.path.join(S6, HESS_REF, "job.out")) else None
    if ref is None or not lst:
        stop("the committed %s holds no Hessian file and printed list to test the Hessian routine on." % HESS_REF)
    mine, theirs = b.projected_wavenumbers(np, ref[0], ref[1], ref[2]), np.sort(np.array([x for x in lst if x != 0.0]))
    if len(mine) != len(theirs) or float(np.abs(mine - theirs).max()) > HESS_TOL:
        stop("the Hessian routine does not reproduce the list ORCA printed for %s (limit %.2f cm-1)." % (HESS_REF, HESS_TOL))
    hess_err = float(np.abs(mine - theirs).max())

    # ---- gate: echoes, links, the hold
    sps = list(prept.SPS)
    ST = []
    for x, J in prept.JOBS:
        ST.append(dict(step="Ht%s_R0" % x, arm="held", kind="min", src="-", job=J, way=x))
        ST.append(dict(step="Ht%s_R0freq" % x, arm="held", kind="freq", src="Ht%s_R0" % x, job=J, way=x))
    OPT = [s for s in ST if s["kind"] != "freq"]
    j = lambda s, f: os.path.join(D, s, f)
    has = lambda s: os.path.isfile(j(s, "job.out"))
    text = {s["step"]: (rd(j(s["step"], "job.out")) if has(s["step"]) else None) for s in ST}
    for s in ST:
        if a1.echo_ok(os.path.join(D, s["step"])) is False:
            stop("%s/job.out does not echo the committed job.inp beside it." % s["step"])

    def same(p, q, what):
        if not os.path.isfile(p) or not os.path.isfile(q) or a1.cmp_bytes(p, q) is False:
            stop("a link: %s." % what)

    def held_move(p, q):
        _, X, _ = a1.xyz_file(p)
        _, Y, _ = a1.xyz_file(q)
        if len(X) < NSUB + 1 or len(Y) < NSUB + 1:
            return None
        return max(dist(X[i], Y[i]) for i in list(prep.ANCHORS) + [NSUB])

    for s in ST:
        n, held = s["step"], s["arm"] == "held"
        if s["kind"] == "freq":
            if has(n):
                same(j(n, "start.xyz"), j(s["src"], "job.xyz"), "%s/start.xyz is not %s/job.xyz" % (n, s["src"]))
            continue
        mv0 = held_move(j(n, "start.xyz"), os.path.join(DT, END, "job.xyz"))     # the start itself is the file the prepare program forms (gate above)
        if mv0 is None or mv0 > MOVE_TOL:
            stop("%s/start.xyz: an anchor or the sphere is not where d62t/%s left it." % (n, END))
        for q in sps:
            d = j(n, "sp_" + q)
            if not os.path.isdir(d):
                continue
            if not os.path.isfile(os.path.join(d, "job.inp")) or rd(os.path.join(d, "job.inp")) != F["sp_templates/%s.inp" % q]:
                stop("%s/sp_%s/job.inp is not the committed sp_templates/%s.inp." % (n, q, q))
            want = None
            if os.path.isfile(j(n, "job.xyz")):
                want = "%d\n%s: the 24 atoms of its last geometry (job.xyz), lines as ORCA wrote them\n" % (NSUB, n) + "".join("%s\n" % l for l in rd(j(n, "job.xyz")).split("\n")[2:2 + NSUB])
            if want is None or not os.path.isfile(os.path.join(d, "substrate.xyz")) or rd(os.path.join(d, "substrate.xyz")) != want:
                stop("%s/sp_%s/substrate.xyz is not the 24 atoms of %s/job.xyz." % (n, q, n))
            if a1.echo_ok(d) is False:
                stop("%s/sp_%s/job.out does not echo its job.inp." % (n, q))
        if held and has(n):
            fa = b.fixed_atoms(text[n])
            if fa != list(prep.ANCHORS):
                stop("%s: ORCA's fixed atoms in the optimiser are %s, not 4, 15 and 23 alone." % (n, "not named" if fa is None else " ".join(str(y) for y in fa)))
            if os.path.isfile(j(n, "job.xyz")):
                mv = held_move(j(n, "job.xyz"), j(n, "start.xyz"))
                if mv is None or mv > MOVE_TOL:
                    stop("%s: an anchor or the sphere is not where it started (%s A; limit 1e-6)." % (n, "unreadable" if mv is None else "%.1e" % mv))

    # ---- readings
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    rows, summary = [], []
    frame = {k: a1.xyz_file(os.path.join(S6, "frame_42436", f))[1] for k, f in (("reactant", "reactant_qm.xyz"), ("ts", "transition_state_qm.xyz"), ("product", "product_qm.xyz"))}
    el = a1.xyz_file(os.path.join(S6, "frame_42436", "reactant_qm.xyz"))[0]
    nm = lambda i: el[i][0] + str(i)
    bonds = [bd for bd in w4.BONDS if tuple(sorted(bd)) not in (tuple(sorted(BRK)), tuple(sorted(FRM)))]

    def sp(folder, nel):
        r = d40.read(folder, "plain", nel, d33b)
        r["status"] = "measured" if r.get("exists") and r.get("E") is not None else ("NOT RUN" if not r.get("exists") else "NOT MEASURED")
        return r

    def points(base, s, arm=None):
        o = {}
        for n in sps:
            r = sp(os.path.join(base, s, "sp_" + n), 118 if n.endswith("di") else 117)
            o[n] = r
            if arm:
                rows.append(dict(run="%s/sp_%s" % (s, n), arm=arm, kind="single point", status=r["status"], E_Eh="" if r.get("E") is None else "%.10f" % r["E"],
                                 stability_last=(r.get("stab") or {}).get("last") or "", note="; ".join(r.get("why") or [])))
        return o

    def measured(pts):
        return all(pts[n + "_di"]["status"] == "measured" for n in ("sv", "tz"))

    def p5(X):
        br, fo = dist(X[BRK[0]], X[BRK[1]]), dist(X[FRM[0]], X[FRM[1]])
        return br, fo, ("reactant" if br <= R_BRK_MAX and fo >= R_FRM_MIN else "product" if fo <= R_BRK_MAX and br >= R_FRM_MIN else "neither")

    def structure(s, arm, kind, pts, partner=None):
        """T1: section 4 on the optimised structure of step s, as round 1's reader reads one; kind is ts, reactant or product"""
        d, t, held = os.path.join(D, s), text[s], arm == "held"
        rec = b.record(d)
        if t is None:
            rows.append(dict(run=s, arm=arm, kind=kind, status="NOT RUN"))
            return "NOT RUN", ["   NOT RUN: no output."], {}
        out_l, word, why = [], None, []
        cyc, normal, conv = t.count("GEOMETRY OPTIMIZATION CYCLE"), "ORCA TERMINATED NORMALLY" in t, "THE OPTIMIZATION HAS CONVERGED" in t
        have = os.path.isfile(os.path.join(d, "job.xyz"))
        E = re.findall(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t, re.M)
        if not (cyc >= 1 and conv and normal and have):
            word = "NOT CONVERGED"
            why.append("%d cycle(s) begun; ORCA's word CONVERGED %s; normal end %s; job.xyz %s" % (cyc, "printed" if conv else "not printed", "yes" if normal else "no", "there" if have else "missing"))
        out_l.append(P("(a) ran and converged: %d cycle(s) begun; \"THE OPTIMIZATION HAS CONVERGED\" %s; ORCA ended %s." % (cyc, "printed" if conv else "NOT printed", "normally" if normal else "NOT normally"), 3))
        tol = tol_values(t)
        tight = is_tight(tol)
        saddle = kind != "ts" or bool(re.search(r"^Following TS mode number", t, re.M))
        if word is None and not tight:
            word = "NOT AT TIGHTOPT"
        if word is None and not saddle:
            word = "NOT A SEARCH FOR A SADDLE"
        lc = last_convergence(t)
        out_l.append(P("the thresholds ORCA printed: %s. TightOpt's (A1.2): %s.%s Its last table: %s." % (
            tol_words(tol), "yes" if tight else "NO", "" if kind != "ts" else " ORCA printed that it followed a TS mode: %s." % ("yes" if saddle else "NO"),
            "; ".join("%s %.2e (tolerance %.2e, %s)" % (key, v[0], v[1], v[2]) for key, v in lc.items()) or "not printed"), 3))
        nos = [key for key, v in lc.items() if v[2] != "YES"]
        if conv and nos:
            out_l.append(P("ORCA printed its convergence message with %s reading NO in that table%s. NOTE 7, section 6, records this: converged here is by ORCA's own rule with TightOpt's thresholds." % (
                " and ".join(nos), "; before it ORCA printed \"Convergence will therefore be signaled now\"" if "Convergence will therefore be signaled now" in t else ""), 3))
        cart = "coordsys cartesian" in rd(os.path.join(d, "job.inp")) and "The optimization will be done in Cartesian displacement coordinates" in t
        dof = b.num(r"^The number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t)
        fa = b.fixed_atoms(t)
        out_l.append(P("(b) coordinates complete, the three ways of the text: moved in Cartesians: %s; ORCA's fixed atoms 4, 15, 23 with 72 degrees of freedom: %s; the system has no charges: yes. One must hold, and the third does." % (
            "yes" if cart else "no", ("yes" if fa == list(prep.ANCHORS) and dof == 72 else "no (fixed atoms %s, degrees of freedom %s)" % ("not named" if fa is None else " ".join(map(str, fa)), dof)) if held else "not a held run"), 3))
        facts = dict(E_first=float(E[0]) if E else None, E_last=float(E[-1]) if E else None, cyc=cyc)
        if have:
            els, X1, _ = a1.xyz_file(os.path.join(d, "job.xyz"))
            _, X0, _ = a1.xyz_file(os.path.join(d, "start.xyz"))
            Xs, X0s, XF = X1[:NSUB], X0[:NSUB], frame[kind]
            br, fo, k5 = p5(Xs)
            if kind == "ts":
                out_l.append(P("(c) is not asked of a TS (R62.4). Its distances: O7-C8 %.3f A, C0-C12 %.3f A." % (br, fo), 3))
            else:
                if word is None and k5 != kind:
                    word = "REACTED" if kind == "reactant" else "NOT A PRODUCT"
                out_l.append(P("(c) it is a %s by P5's distances: O7-C8 %.3f A, C0-C12 %.3f A (%s): %s." % (
                    kind, br, fo, "at most 1.80 and at least 2.40" if kind == "reactant" else "at least 2.40 and at most 1.80", "yes" if k5 == kind else "NO"), 3))
            worst, dmax = bonds[0], 0.0
            for i, q in bonds:
                c = dist(Xs[i], Xs[q]) - dist(XF[i], XF[q])
                if abs(c) > abs(dmax):
                    dmax, worst = c, (i, q)
            near = min((dist(X1[NSUB], Xs[kk]), nm(kk)) for kk in range(NSUB)) if len(X1) > NSUB else None
            if word is None and near is not None and near[0] < COLLAPSE:
                word = "COLLAPSED"
            if word is None and abs(dmax) > INTEGRITY:
                word = "BROKEN"
            out_l.append(P("(d) one molecule: the bond that changed most against the frame's %s is %s-%s, by %+.3f A (limit 0.15): %s. No sphere carries a charge%s." % (
                {"ts": "TS", "reactant": "R", "product": "product"}[kind], nm(worst[0]), nm(worst[1]), dmax, "BROKEN" if abs(dmax) > INTEGRITY else "whole",
                "" if near is None else "; the sphere of no charge stands %.2f A from the nearest atom (%s)" % near), 3))
            facts.update(X=Xs, X0=X0s, br=br, fo=fo, els=els)
        else:
            out_l.append(P("(c), (d): not read, there is no last geometry.", 3))
        bound, legs = True, []
        for lv, n in (("def2-SVPD", "sv"), ("def2-TZVPD", "tz")):
            di, mo = pts[n + "_di"], pts[n + "_mo"]
            if di["status"] == "measured" and mo["status"] == "measured":
                pd, pm = (partner[n + "_di"], partner[n + "_mo"]) if partner else (None, None)
                pair = partner is not None and pd["status"] == "measured" and pm["status"] == "measured"
                _, w5 = d56.fifth_leg({"R": pd if pair else di, "TS": di}, {"R": pm if pair else mo, "TS": mo})
                v, wd = w5["TS"]
                legs.append("%s: dianion %.10f Eh, monoanion %.10f Eh, detachment energy %+.4f eV, monoanion's last analysis %s: %s%s" % (
                    lv, di["E"], mo["E"], v, mo["stab"]["last"], wd, " (read with its reactant end, %s)" % REACT if pair else ""))
                bound = bound and wd == "BOUND"
                facts["E_" + n] = di["E"]
            else:
                legs.append("%s: not measured (dianion %s; monoanion %s)" % (lv, di["status"], mo["status"]))
                bound = False
        if word is None and not bound:
            word = "MOVED AND NOT TRUSTED"
        out_l.append(P("(e) the control's electron binding here: " + "; ".join(legs) + ".", 3))
        word = word or "PASSED"
        out_l.append(P("T1, WORD: %s%s" % (word, (" (" + "; ".join(why) + ")") if why else ""), 3))
        if have:
            c0, c1 = w4.centroid([list(p) for p in X0s]), w4.centroid([list(p) for p in Xs])
            ang, rmsd = w4.superpose([list(p) for p in X0s], [list(p) for p in Xs])
            far = max((dist(Xs[i], X0s[i]), i) for i in range(NSUB))
            facts.update(far=far, rmsd=rmsd)
            out_l.append(P("printed whatever the word, from its start, which is Ht_R0's last geometry moved 0.10 A along the mode (NOTE 7, section 4, a): the atom that moved most moved %.4f A (%s); the centroid moved %.4f A; rotation %.2f degrees; internal RMSD %.4f A; C0-C12 %.3f A (start %.3f); O7-C8 %.3f A (start %.3f); the dihedral O7-C8-C17-O19 %+.1f degrees (start %+.1f)." % (
                far[0], nm(far[1]), dist(c0, c1), ang, rmsd, fo, dist(X0s[FRM[0]], X0s[FRM[1]]), br, dist(X0s[BRK[0]], X0s[BRK[1]]),
                a1.dihedral(*[Xs[i] for i in DIH]), a1.dihedral(*[X0s[i] for i in DIH])), 3))
            G = a1.engrad(os.path.join(d, "job.engrad"))
            if G is not None and len(G) == NSUB:
                idx = list(prep.MOVING) if held else list(range(NSUB))
                nf, nt = a1.net(Xs, G, idx, [e[0] for e in els])
                out_l.append(P("ORCA's last gradient (job.engrad) on the %s: net force %.3f kcal/mol/A, net torque about their centre of mass %.3f kcal/mol, largest Cartesian component %.2e Eh/bohr. Beside them the committed cases of section 4 (b): at rest 0.005 to 0.217 kcal/mol/A; not at rest 13.056, 14.391 and 72.959." % (
                    "21 moving atoms" if held else "24 atoms", nf, nt, max(abs(c) for i in idx for c in G[i])), 3))
                if held:
                    facts["load"] = a1.anchors_load(np, Xs, G, prep.ANCHORS)
            else:
                out_l.append(P("ORCA's last gradient: job.engrad is not there or does not hold 24 atoms, so the net force, the torque and the load on the anchors are not formed for this structure.", 3))
        if E:
            out_l.append(P("its own energies: first %s Eh, last %s Eh%s." % (E[0], E[-1], "" if "E_sv" not in facts else "; the def2-SVPD single point on the last geometry less the last is %+.1e Eh" % (facts["E_sv"] - float(E[-1]))), 3))
        if rec:
            out_l.append(P("the job's own check of this step (it decides nothing here): %s%s." % (rec.get("status", "?"), (": " + rec["reason"]) if rec.get("reason") else ""), 3))
            for key, mine_v in (("xyz_sha256", sha(os.path.join(d, "job.xyz")) if have else None), ("cycles", str(cyc))):
                if key in rec and mine_v is not None and rec[key] != mine_v:
                    stop("%s: the in-job program recorded %s=%s and this reader finds %s." % (s, key, rec[key], mine_v))
        rows.append(dict(run=s, arm=arm, kind=kind, status=word, cycles=cyc, E_Eh=E[-1] if E else "", note="; ".join(why)))
        return word, out_l, facts

    def count(base, s):
        """a held frequency step by A1.1: every imaginary value of the 63 by 63 block of the moving atoms"""
        p = os.path.join(base, s, "job.out")
        t = rd(p) if os.path.isfile(p) else None
        if t is None:
            return dict(ok=False, why="NOT RUN: no output")
        if "ORCA TERMINATED NORMALLY" not in t:
            return dict(ok=False, why="ORCA did not end normally")
        own = b.orca_list(t)
        hf = b.hess_file(np, os.path.join(base, s, "job.hess"))
        if hf is None or len(hf[1]) != NSUB:
            return dict(ok=False, why="no readable Hessian file of 24 atoms")
        w = b.block_wavenumbers(np, hf[0], hf[1], prep.MOVING)
        rows_a = float(np.abs(hf[0][[3 * q + c for q in prep.ANCHORS for c in range(3)], :]).max())
        return dict(ok=True, n=len(w), imag=[float(v) for v in w if v < 0], own_imag=None if own is None else sorted(v for v in own if v < 0), rows_a=rows_a,
                    lowest_real=min([float(v) for v in w if v > 0] or [0.0]), central=bool(re.search(r"^Central differences\s+\.\.\.\s+used", t, re.M)),
                    nd=b.num(r"^Number of displacements\s+\.\.\.\s+(\d+)", t))

    def against_record(s, c):
        r = b.record(os.path.join(D, s))
        if not c.get("ok") or "imaginary_counted" not in r:
            return
        theirs = [float(v) for v in r["imaginary_counted"].split()] if r["imaginary_counted"] != "none" else []
        if len(theirs) != len(c["imag"]) or any(abs(v - y) > 0.011 for v, y in zip(sorted(theirs), sorted(c["imag"]))):
            stop("%s: this reader counts %s and the in-job program recorded %s. One of the two is wrong; nothing is written until it is understood." % (
                s, " ".join("%.2f" % v for v in c["imag"]) or "none", r["imaginary_counted"]))

    def said(s, c, want):
        """the lines of a count and whether it is the count asked for"""
        rows.append(dict(run=s, arm="held", kind="frequencies", status="counted" if c["ok"] else c["why"], counted_imaginary=" ".join("%.2f" % v for v in c.get("imag", [])) or ("none" if c["ok"] else "")))
        if not c["ok"]:
            return ["   the count is not made: %s." % c["why"]], False
        return [P("counted on the 63 by 63 block of the moving atoms, masses from the Hessian file, nothing projected out: %d values. Imaginary values, every one counted (A1.1): %s. ORCA's own printed list for this held run, shown and not counted: %s. The anchors' rows of the Hessian file hold nothing above %.1e. The lowest real value: %.2f cm-1." % (
            c["n"], " ".join("%.2f" % v for v in c["imag"]) or "none", "no list printed" if c["own_imag"] is None else (" ".join("%.2f" % v for v in c["own_imag"]) or "no imaginary value"), c["rows_a"], c["lowest_real"]), 3),
                P("central differences %s; displacements %s (the text: 126)." % ("used" if c["central"] else "NOT said to be used", c["nd"]), 3)], len(c["imag"]) == want

    # ---- what the two are set beside: Ht_R0, Ht_ts and Hm_rirc, read anew from their committed outputs
    r0_pts, ts_pts, react_pts = points(DT, END), points(DT, TS), points(DH, REACT)
    if not (measured(r0_pts) and measured(ts_pts) and measured(react_pts)):
        stop("a dianion single point of d62t/%s, d62t/%s or d62h/%s is not measured, though the control's result holds T4's numbers." % (END, TS, REACT))
    first_dR0 = [(r0_pts[n + "_di"]["E"] - react_pts[n + "_di"]["E"]) * H2K for n in ("sv", "tz")]
    first_P7 = [(ts_pts[n + "_di"]["E"] - r0_pts[n + "_di"]["E"]) * H2K for n in ("sv", "tz")]
    if not all(abs(x - y) < 6e-5 for x, y in zip(first_dR0 + first_P7, said_dR0 + said_P7)):
        stop("T4's numbers formed anew from the committed outputs of d62t and d62h (%+.4f, %+.4f; %.4f, %.4f) are not the ones %s holds (%+.4f, %+.4f; %.4f, %.4f)." % (
            first_dR0[0], first_dR0[1], first_P7[0], first_P7[1], tights[0], said_dR0[0], said_dR0[1], said_P7[0], said_P7[1]))
    XR0, XRE = a1.xyz_file(os.path.join(DT, END, "job.xyz"))[1][:NSUB], a1.xyz_file(os.path.join(DH, REACT, "job.xyz"))[1][:NSUB]

    def apart(X, Y):
        far = max((dist(X[i], Y[i]), i) for i in range(NSUB))
        _, rmsd = w4.superpose([list(p) for p in Y], [list(p) for p in X])
        return far[0], nm(far[1]), rmsd

    anchors_apart = max(dist(XR0[i], XRE[i]) for i in prep.ANCHORS)     # Ht_R0's held atoms against Hm_rirc's

    def geo(X):
        return dist(X[FRM[0]], X[FRM[1]]), dist(X[BRK[0]], X[BRK[1]]), a1.dihedral(*[X[i] for i in DIH])

    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - NOTE 7 - THE REMEDY AT THE HELD CONTROL'S R0 - RESULT",
         "Ht_R0 moved 0.10 A along its one imaginary mode, one way (p) and the other (m), and re-optimised", "=" * W, "",
         P("Read by cs6_d62z.py under %s (A1.6, with A1.4's a to c) and %s, which was committed with the inputs of d62z before either job was submitted, beside %s. The readings of the control at TightOpt stand as committed (%s): Ht_R0 PASSED by T1 and NOT A MINIMUM by T2; THE TS HOLDS. T3's B(control, held) is not formed here and is not changed." % (AMEND, NOTE, PRE, tights[0])),
         "   results repository at %s" % head[:12]]
    for f in ("cs6_d62z.py", "cs6_d62z_prepare.py", "cs6_d62_stage3.py", "cs6_d62b.py", "cs6_d62a.py"):
        L.append("   %-22s sha256 %s" % (f, sha(os.path.join(P2, f))))
    L += ["", P("THE GATES, as they held: the amendment, the pre-registration and NOTE 7 are the committed ones; the eleven programs this reader uses are the committed ones; every input of d62z is the file the committed prepare program forms from the committed files of d62t, so each start is Ht_R0's last geometry with its 21 moving atoms moved along the mode Ht_R0freq counted and its anchors and sphere where Ht_R0 left them; round 1's chains are committed and %s reads, in the held arm, R62.4 PASSED and R62.5 NO PATH with P5 passed; NOTE 3's re-optimisations are committed, %s reads %s A MINIMUM, its printed thresholds are TightOpt's and its frequencies hold no imaginary value by the count without a tolerance (lowest value %.2f cm-1); the control at TightOpt is committed and %s reads Ht_R0 PASSED by T1, THE TS HOLDS and Ht_R0 NOT A MINIMUM, and its T4 numbers are the ones this reader forms anew from the committed outputs; every output echoes the input beside it; every link is byte for byte the file the step before it left; no anchor and no sphere moved and ORCA's fixed atoms are 4, 15 and 23 alone; the Hessian routine of round 1's reader gives the list ORCA printed for %s to %.3f cm-1 (limit %.2f)." % (
        firsts[0], thirds[0], REACT, react_lowest, tights[0], HESS_REF, hess_err, HESS_TOL)), "",
        P("READINGS OF THE TEXT, as round 1 made them for the control and as the control at TightOpt was read: section 4 (d) compares bonds with the frame-42436 R; section 4 (e) asks a detachment energy above zero with the monoanion's last analysis STABLE at both levels. The count of imaginary values is A1.1's: every one, no tolerance. A MINIMUM here is T1 PASSED and no imaginary value."), ""]

    res, loads = {}, []
    for s in OPT:
        n, x = s["step"], s["way"]
        L += ["=" * W, "%s  (held arm; the R0, begun from Ht_R0's last geometry moved 0.10 A along its imaginary mode, C0-C12 %s)" % (n, "shorter" if x == "p" else "longer"), "=" * W, ""]
        pts = points(D, n, "held")
        L.append("   T1, section 4 on %s:" % n)
        word, ls, f = structure(n, "held", "reactant", pts)
        L += ls
        res[n] = dict(word=word, facts=f, pts=pts)
        if "load" in f:
            loads.append((n, f["load"]))
        if "X" in f:
            d0, dE_, g, g0, gE = apart(f["X"], XR0), apart(f["X"], XRE), geo(f["X"]), geo(XR0), geo(XRE)
            L.append(P("beside, deciding nothing: from Ht_R0's last geometry its atom that lies furthest lies %.4f A away (%s), internal RMSD %.4f A; from %s's, %.4f A (%s), internal RMSD %.4f A. C0-C12 %.3f A (Ht_R0 %.3f, %s %.3f); O7-C8 %.3f A (%.3f, %.3f); the dihedral O7-C8-C17-O19 %+.1f degrees (%+.1f, %+.1f). The three held atoms of %s stand up to %.4f A from Ht_R0's, so the distance from %s as the two lie holds that as well; the internal RMSD does not." % (
                d0[0], d0[1], d0[2], REACT, dE_[0], dE_[1], dE_[2], g[0], g0[0], REACT, gE[0], g[1], g0[1], gE[1], g[2], g0[2], gE[2], REACT, anchors_apart, REACT), 3))
        if text[n] is not None:
            if measured(pts):
                L.append(P("its dianion less Ht_R0's, on the last geometries (it decides nothing): %+.4f kcal/mol at def2-SVPD, %+.4f at def2-TZVPD." % tuple(
                    (pts[q + "_di"]["E"] - r0_pts[q + "_di"]["E"]) * H2K for q in ("sv", "tz")), 3))
            else:
                L.append(P("its dianion less Ht_R0's: not formed, a dianion single point is not measured.", 3))
        fq = n + "freq"
        c = count(D, fq)
        against_record(fq, c)
        L.append("   T2, its frequencies (%s):" % fq)
        ls, ok = said(fq, c, 0)
        L += ls
        res[n].update(c=c, counted=c["ok"], count_ok=ok, minimum=(word == "PASSED" and ok))
        t2 = "no imaginary value" if ok else ("%d imaginary value(s)" % len(c["imag"])) if c["ok"] else "not counted"
        res[n]["t2"] = t2
        L.append(P("T1 and T2 on %s: %s" % (n, "A MINIMUM" if res[n]["minimum"] else "NOT A MINIMUM (T1: %s; T2: %s)" % (word, t2)), 3))
        L.append("")

    # ---- the choice (A1.4, c)
    L += ["=" * W, "THE CHOICE (A1.4, c, with Ht_R0 in place of the end)", "=" * W, ""]
    names = [s["step"] for s in OPT]
    mins = [n for n in names if res[n]["minimum"]]
    for n in mins:
        if not measured(res[n]["pts"]):
            stop("%s reads A MINIMUM and a dianion single point of it is not measured; that is not understood." % n)
    chosen, why = None, "neither re-optimisation is a minimum"
    if len(mins) == 1:
        chosen, why = mins[0], "one of the two is a minimum: that one"
    elif len(mins) == 2:
        dpm = (res[names[0]]["pts"]["sv_di"]["E"] - res[names[1]]["pts"]["sv_di"]["E"]) * H2K
        if abs(dpm) < CLOSE:
            chosen, why = names[0], "both are minima and their dianion single points at def2-SVPD differ by %+.4f kcal/mol (p less m), which is less than 0.01: p" % dpm
        else:
            chosen, why = (names[0] if dpm < 0 else names[1]), "both are minima: the one with the lower dianion single point at def2-SVPD (p less m: %+.4f kcal/mol)" % dpm
    L.append(P("%s: %s. %s: %s." % (names[0], "A MINIMUM" if res[names[0]]["minimum"] else "NOT A MINIMUM", names[1], "A MINIMUM" if res[names[1]]["minimum"] else "NOT A MINIMUM"), 3))
    for n in names:
        if measured(res[n]["pts"]):
            L.append(P("%s's dianion single points on its last geometry: %.10f Eh at def2-SVPD, %.10f Eh at def2-TZVPD." % (n, res[n]["pts"]["sv_di"]["E"], res[n]["pts"]["tz_di"]["E"]), 3))
    L.append(P("THE CHOICE: %s (%s)." % (chosen, why) if chosen else "THE CHOICE: NOT RESOLVED (%s)." % why, 3))
    unread = [n for n in names if res[n]["word"] in ("NOT RUN", "NOT CONVERGED") or not res[n]["counted"]]
    if unread:
        L.append(P("NOT READ TO ITS END: %s. A1.4's remedy is two re-optimisations. %s counted above as not a minimum because %s not read as one; that is not a reading that %s none." % (
            "; ".join("%s (T1: %s; T2: %s)" % (n, res[n]["word"], res[n]["t2"]) for n in unread), "It is" if len(unread) == 1 else "They are", "it was" if len(unread) == 1 else "they were", "it is" if len(unread) == 1 else "they are"), 3))
    L.append("")

    # ---- P7 (A1.6)
    L += ["=" * W, "P7, BESIDE AND NEVER IN PLACE OF B (A1.6)", "=" * W, ""]
    L.append(P("The first numbers, formed anew from the committed outputs of d62t, with R0 = Ht_R0, which T2 read NOT A MINIMUM: dR0 = E(Ht_R0) - E(%s): %+.4f kcal/mol at def2-SVPD, %+.4f at def2-TZVPD. E(Ht_ts) - E(Ht_R0): %.4f and %.4f kcal/mol. They are the numbers the control's result holds (%+.4f and %+.4f; %.4f and %.4f), which this reader checked before it read anything." % (
        REACT, first_dR0[0], first_dR0[1], first_P7[0], first_P7[1], said_dR0[0], said_dR0[1], said_P7[0], said_P7[1]), 3))
    new_P7 = new_dR0 = None
    if chosen:
        cp = res[chosen]["pts"]
        new_dR0 = [(cp[q + "_di"]["E"] - react_pts[q + "_di"]["E"]) * H2K for q in ("sv", "tz")]
        new_P7 = [(ts_pts[q + "_di"]["E"] - cp[q + "_di"]["E"]) * H2K for q in ("sv", "tz")]
        L.append(P("From the minimum found, R0 = %s: dR0 = E(%s) - E(%s): %+.4f kcal/mol at def2-SVPD, %+.4f at def2-TZVPD. E(Ht_ts) - E(%s): %.4f and %.4f kcal/mol. Less the first numbers: %+.4f and %+.4f kcal/mol." % (
            chosen, chosen, REACT, new_dR0[0], new_dR0[1], chosen, new_P7[0], new_P7[1], new_P7[0] - first_P7[0], new_P7[1] - first_P7[1]), 3))
    else:
        L.append(P("NOT RESOLVED. By A1.6 P7's number stays the first, from a structure that is not a minimum: E(Ht_ts) - E(Ht_R0): %.4f and %.4f kcal/mol. A1.4: \"A finer integration grid would be the next step; it changes the level and is Jessica's to decide.\"" % (first_P7[0], first_P7[1]), 3))
    L.append(P("T3's B(control, held) is formed from Ht_ts and %s. It is not formed here, and nothing above changes it. P7 stays what the text made it: beside B, never in its place." % REACT, 3))
    L.append("")

    # ---- the load on the anchors
    L += ["=" * W, "THE LOAD ON THE ANCHORS at the two re-optimised structures (as R62.9; it decides nothing)", "=" * W, ""]
    for s, (nf, nt, tens, sides, chk) in loads:
        L.append(P("%s: net force on the three %.3f kcal/mol/A, net torque about their centroid %.3f kcal/mol; tensions %s kcal/mol/A (positive: the side would lengthen if freed). What is left after the tensions has the three's net force and torque to %.1e." % (
            s, nf, nt, "; ".join("%s-%s %+.3f" % (nm(prep.ANCHORS[i]), nm(prep.ANCHORS[q]), x) for (i, q), x in zip(sides, tens)), chk), 3))
    if not loads:
        L.append("   not formed: neither structure has a last gradient of 24 atoms.")

    summary.append("T1: %s %s, %s %s." % (names[0], res[names[0]]["word"], names[1], res[names[1]]["word"]))
    summary.append("T2: %sfreq %s; %sfreq %s." % (names[0], res[names[0]]["t2"], names[1], res[names[1]]["t2"]))
    summary.append("%s %s; %s %s." % (names[0], "A MINIMUM" if res[names[0]]["minimum"] else "NOT A MINIMUM", names[1], "A MINIMUM" if res[names[1]]["minimum"] else "NOT A MINIMUM"))
    if chosen:
        summary.append("THE CHOICE (A1.4, c): %s. P7 from it: E(Ht_ts) - E(%s) = %.4f kcal/mol at def2-SVPD and %.4f at def2-TZVPD (the first numbers, from Ht_R0, which is not a minimum: %.4f and %.4f); dR0 = %+.4f and %+.4f kcal/mol (first: %+.4f and %+.4f)." % (
            chosen, chosen, new_P7[0], new_P7[1], first_P7[0], first_P7[1], new_dR0[0], new_dR0[1], first_dR0[0], first_dR0[1]))
    else:
        summary.append("THE CHOICE (A1.4, c): NOT RESOLVED. P7 stays the first numbers, from a structure that is not a minimum: %.4f and %.4f kcal/mol." % (first_P7[0], first_P7[1]))
    if unread:
        summary.append("NOT READ TO ITS END: %s." % ", ".join(unread))
    summary.append("T3's B(control, held) is not formed here and is not changed. The control in vacuo, three atoms held; P7 beside B, never in its place; not quoted as a result.")
    rows.append(dict(run="choice", arm="held", kind="A1.4 c", status=chosen or "NOT RESOLVED", note=why))
    L += ["", "=" * W, "WHAT THIS IS NOT (the amendment's own words govern)", "=" * W, "",
          P("The control carries no charges, so nothing here says what a design does. In vacuo, one frame, three atoms held. No committed reading is changed. By R62.13 nothing here is quoted as a result, and no design is kept or dropped on it."), "",
          P(" ".join(summary))]
    with open(a.result, "w") as fh:
        fh.write("\n".join(L) + "\n")
    cols = ["run", "arm", "kind", "status", "cycles", "E_Eh", "stability_last", "counted_imaginary", "note"]
    with open(a.tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows))
    print("\n".join(L))


if __name__ == "__main__":
    main()
