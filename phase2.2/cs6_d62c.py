#!/usr/bin/env python3
"""cs6_d62c.py - reads the two re-optimisations of the held control's reactant under STAGE6_DIAGNOSTIC62_NOTE3_20261204.txt
(the folder d62h/), beside round 1 of STAGE6_DIAGNOSTIC62_20261130.txt, whose reading stands as committed.

   python3 cs6_d62c.py --res <results repo> --code <code repo> --prereg <the text> --note <NOTE 3> --result <file> --tsv <file>

N3.1  each re-optimisation (Hp_rirc, Hm_rirc) is read as R62.5 reads the reactant's end: P6, section 4 (a) to (e), with
      the readings of the text for the control that round 1 made; and P8 on its frequency job (Hp_rircfreq, Hm_rircfreq),
      counted as R62.4 counts P4 in the held arm. Both passed: A MINIMUM.
N3.2  the choice, fixed in the note: both minima, the lower dianion single point at def2-SVPD (a difference under 0.01
      kcal/mol takes Hp); one, that one; none, NOT RESOLVED and no B.
N3.3  B(N3) = E(H_ts) - E(the chosen reactant) at def2-SVPD and def2-TZVPD from the dianion single points, H_ts's read anew
      from its committed outputs; complete only where round 1 read R62.4 PASSED and P5 passed in the held arm. Beside
      round 1's NO PATH, never in its place.
N3.4  printed beside, deciding nothing: each re-optimisation less H_rirc, how far it moved from H_rirc and from H_R0, P7
      with H_R0, the load on the anchors at the chosen reactant.

GATES (a gate that fails writes nothing): the note and the text by sha256; every program used committed and unmodified;
d62h's inputs are what the committed cs6_d62c_prepare.py forms from the committed files of d62; round 1's chains are
committed, with exactly one ROUND1B result whose held arm reads R62.4 PASSED and R62.5 NO PATH with P5 passed; the
Hessian routine of round 1's reader reproduces ORCA's list for relax/S6-C (0.10 cm-1); every output echoes the input beside
it; every link is byte for byte; no anchor and no sphere moved and ORCA's fixed atoms are 4, 15 and 23 alone; what this
reader counts equals what the in-job program recorded. The in-job program's words decide nothing here.
Helpers are loaded from the committed cs6_d62a.py and cs6_d62b.py. Needs numpy."""
import argparse, importlib.util, os, re, subprocess, sys, textwrap

PIN_PREREG = "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"
PIN_NOTE = "9bdc2cb282acbb043d07ef52a5fa329530b429abe1acfd1c4667533e1b855deb"
S6REL = "phase2.2/cs_stage6"
DIR, D62 = "d62h", "d62"
PRE = "STAGE6_DIAGNOSTIC62_20261130.txt"
NOTE = "STAGE6_DIAGNOSTIC62_NOTE3_20261204.txt"
USES = ("cs6_d62c.py", "cs6_d62c_prepare.py", "cs6_d62_stage2.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d62_prepare.py",
        "cs6_d40.py", "cs6_d33b.py", "cs6_d56.py", "wp4_analyse.py", "cs5_grid.py")
NSUB = 24
R_BRK_MAX, R_FRM_MIN = 1.80, 2.40     # A, P5's distances
INTEGRITY, COLLAPSE = 0.15, 1.2       # A (section 4, d; STAGE6_CRITERIA)
COUNTED = 20.0                        # cm-1 (P4, P8)
HESS_TOL = 0.10                       # cm-1, as round 1's reader
MOVE_TOL = 1e-6                       # A
TIE = 0.01                            # kcal/mol (N3.2)
BRK, FRM = (7, 8), (0, 12)
DIH = (7, 8, 17, 19)
SWING = (0, 3, 7, 8)                  # C0-C3-O7-C8, the turn of the vinyl group (NOTE 3, section 2)
HESS_REF = "relax/S6-C/TS_opt2"
W = 100


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def tolerances(t):
    """ORCA's convergence tolerances as it printed them, one line"""
    k = t.find("Convergence Tolerances:")
    if k < 0:
        return "not printed"
    out = []
    for l in t[k:].split("\n")[1:8]:
        m = re.match(r"^(.*?)\s+(Tol\w+)\s+\.+\s+(\S+)\s*(\S*)", l)
        if m:
            out.append("%s %s%s" % (m.group(2), m.group(3), (" " + m.group(4)) if m.group(4) else ""))
    return ", ".join(out) or "not read"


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
    for x in ("res", "code", "prereg", "note", "result", "tsv"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D, D1 = os.path.join(S6, DIR), os.path.join(S6, D62)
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
    if not os.path.isfile(a.note) or sha(a.note) != PIN_NOTE:
        stop("the note given is not the committed %s." % NOTE)
    try:
        import numpy as np
    except ImportError:
        stop("numpy is not installed; this reader needs it.")
    prep, prepc, d40, d33b, d56, w4 = (load(os.path.join(P2, f), n) for f, n in (
        ("cs6_d62_prepare.py", "prep"), ("cs6_d62c_prepare.py", "prepc"), ("cs6_d40.py", "d40"), ("cs6_d33b.py", "d33b"),
        ("cs6_d56.py", "d56"), ("wp4_analyse.py", "w4")))
    H2K = d56.H2K
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL) for t in tracked if t)
    if (NOTE not in tracked) or (PRE not in tracked):
        stop("%s or %s is not committed in the results repository." % (NOTE, PRE))

    # ---- gate: d62h's inputs
    try:
        F = prepc.build(S6)
    except AssertionError as e:
        stop("the committed cs6_d62c_prepare.py does not form d62h/ from the committed files of d62: %s" % e)
    for p in sorted(F):
        if DIR + "/" + p not in tracked or rd(os.path.join(D, p)) != F[p]:
            stop("d62h/%s is not committed, or is not the file the committed prepare program forms from the committed files." % p)
    if a1.cmp_bytes(os.path.join(P2, "cs6_d62_stage2.py"), os.path.join(D, "cs6_d62_stage2.py")) is False:
        stop("d62h/cs6_d62_stage2.py is not the in-job program of the code repository.")

    # ---- gate: round 1's chains, committed, as read
    firsts = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_ROUND1B_RESULT_\d{8}\.txt$", t))
    if len(firsts) != 1 or D62 + "/HPC_MANIFEST.sha256" not in tracked:
        stop("round 1's chains are not committed in the results repository (their manifest and exactly one ROUND1B result).")
    r1 = rd(os.path.join(S6, firsts[0]))
    k = r1.find("THE CONTROL'S CHAIN, HELD ARM")
    held = r1[k:r1.find("R62.9", k)] if k >= 0 else ""
    flat = " ".join(held.split())
    ts_word = re.search(r"R62\.4: (PASSED|NO TS)", flat)
    p5_word = re.search(r"R62\.5: (PASSED|NO PATH)(?: \(P5: (passed|not passed))?", flat)
    if not ts_word or not p5_word:
        stop("the held arm of %s cannot be read for R62.4 and R62.5." % firsts[0])
    r1_ts, r1_path, r1_p5 = ts_word.group(1), p5_word.group(1), p5_word.group(2) or ("passed" if p5_word.group(1) == "PASSED" else "not read")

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
    sps = list(prepc.SPS)
    j = lambda s, f: os.path.join(D, s, f)
    has = lambda s: os.path.isfile(j(s, "job.out"))
    steps = [l.split("\t")[0] for l in F["STEPS.tsv"].split("\n")[1:] if l]
    text = {s: (rd(j(s, "job.out")) if has(s) else None) for s in steps}
    for s in steps:
        if a1.echo_ok(os.path.join(D, s)) is False:
            stop("%s/job.out does not echo the committed job.inp beside it." % s)

    def same(p, q, what):
        if not os.path.isfile(p) or not os.path.isfile(q) or a1.cmp_bytes(p, q) is False:
            stop("a link: %s." % what)

    def held_move(p, q):
        _, X, _ = a1.xyz_file(p)
        _, Y, _ = a1.xyz_file(q)
        if len(X) < NSUB + 1 or len(Y) < NSUB + 1:
            return None
        return max(dist(X[i], Y[i]) for i in list(prep.ANCHORS) + [NSUB])

    for x in ("p", "m"):
        opt, fq = "H%s_rirc" % x, "H%s_rircfreq" % x
        if has(fq):
            same(j(fq, "start.xyz"), j(opt, "job.xyz"), "%s/start.xyz is not %s/job.xyz" % (fq, opt))
        for n in sps:
            d = j(opt, "sp_" + n)
            if not os.path.isdir(d):
                continue
            if not os.path.isfile(os.path.join(d, "job.inp")) or rd(os.path.join(d, "job.inp")) != F["sp_templates/%s.inp" % n]:
                stop("%s/sp_%s/job.inp is not the committed sp_templates/%s.inp." % (opt, n, n))
            want = None
            if os.path.isfile(j(opt, "job.xyz")):
                want = "%d\n%s: the 24 atoms of its last geometry (job.xyz), lines as ORCA wrote them\n" % (NSUB, opt) + "".join("%s\n" % l for l in rd(j(opt, "job.xyz")).split("\n")[2:2 + NSUB])
            if want is None or not os.path.isfile(os.path.join(d, "substrate.xyz")) or rd(os.path.join(d, "substrate.xyz")) != want:
                stop("%s/sp_%s/substrate.xyz is not the 24 atoms of %s/job.xyz." % (opt, n, opt))
            if a1.echo_ok(d) is False:
                stop("%s/sp_%s/job.out does not echo its job.inp." % (opt, n))
        if has(opt):
            fa = b.fixed_atoms(text[opt])
            if fa != list(prep.ANCHORS):
                stop("%s: ORCA's fixed atoms in the optimiser are %s, not 4, 15 and 23 alone." % (opt, "not named" if fa is None else " ".join(str(y) for y in fa)))
            if os.path.isfile(j(opt, "job.xyz")):
                mv = held_move(j(opt, "job.xyz"), j(opt, "start.xyz"))
                if mv is None or mv > MOVE_TOL:
                    stop("%s: an anchor or the sphere is not where it started (%s A; limit 1e-6)." % (opt, "unreadable" if mv is None else "%.1e" % mv))

    # ---- readings
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    rows, summary = [], []
    frame = a1.xyz_file(os.path.join(S6, "frame_42436", "reactant_qm.xyz"))[1]
    el = a1.xyz_file(os.path.join(S6, "frame_42436", "reactant_qm.xyz"))[0]
    nm = lambda i: el[i][0] + str(i)
    bonds = [bd for bd in w4.BONDS if tuple(sorted(bd)) not in (tuple(sorted(BRK)), tuple(sorted(FRM)))]

    def sp(folder, nel):
        r = d40.read(folder, "plain", nel, d33b)
        r["status"] = "measured" if r.get("exists") and r.get("E") is not None else ("NOT RUN" if not r.get("exists") else "NOT MEASURED")
        return r

    def points(base, s, tag):
        o = {}
        for n in sps:
            r = sp(os.path.join(base, s, "sp_" + n), 118 if n.endswith("di") else 117)
            o[n] = r
            if tag:
                rows.append(dict(run="%s/sp_%s" % (s, n), kind="single point", status=r["status"], E_Eh="" if r.get("E") is None else "%.10f" % r["E"],
                                 stability_last=(r.get("stab") or {}).get("last") or "", note="; ".join(r.get("why") or [])))
        return o

    def p5(X):
        br, fo = dist(X[BRK[0]], X[BRK[1]]), dist(X[FRM[0]], X[FRM[1]])
        return br, fo, ("reactant" if br <= R_BRK_MAX and fo >= R_FRM_MIN else "product" if fo <= R_BRK_MAX and br >= R_FRM_MIN else "neither")

    def structure(s, pts):
        """section 4 on the re-optimised reactant s (held arm), as round 1's reader reads a reactant's end"""
        d, t = os.path.join(D, s), text[s]
        rec = b.record(d)
        if t is None:
            rows.append(dict(run=s, kind="reactant", status="NOT RUN"))
            return "NOT RUN", ["   NOT RUN: no output."], {}
        out_l, word, why = [], None, []
        cyc, normal, conv = t.count("GEOMETRY OPTIMIZATION CYCLE"), "ORCA TERMINATED NORMALLY" in t, "THE OPTIMIZATION HAS CONVERGED" in t
        have = os.path.isfile(os.path.join(d, "job.xyz"))
        E = re.findall(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t, re.M)
        if not (cyc >= 1 and conv and normal and have):
            word = "NOT CONVERGED"
            why.append("%d cycle(s) begun; ORCA's word CONVERGED %s; normal end %s; job.xyz %s" % (cyc, "printed" if conv else "not printed", "yes" if normal else "no", "there" if have else "missing"))
        out_l.append(P("(a) ran and converged: %d cycle(s) begun; \"THE OPTIMIZATION HAS CONVERGED\" %s; ORCA ended %s." % (cyc, "printed" if conv else "NOT printed", "normally" if normal else "NOT normally"), 3))
        lc = last_convergence(t)
        out_l.append(P("ORCA's thresholds as it printed them: %s. Its last table: %s." % (tolerances(t), "; ".join(
            "%s %.2e (tolerance %.2e, %s)" % (key, v[0], v[1], v[2]) for key, v in lc.items()) or "not printed"), 3))
        cart = "coordsys cartesian" in rd(os.path.join(d, "job.inp")) and "The optimization will be done in Cartesian displacement coordinates" in t
        dof = b.num(r"^The number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t)
        fa = b.fixed_atoms(t)
        out_l.append(P("(b) coordinates complete, the three ways of the text: moved in Cartesians: %s; ORCA's fixed atoms 4, 15, 23 with 72 degrees of freedom: %s; the system has no charges: yes. One must hold, and the third does." % (
            "yes" if cart else "no", "yes" if fa == list(prep.ANCHORS) and dof == 72 else "no (fixed atoms %s, degrees of freedom %s)" % ("not named" if fa is None else " ".join(map(str, fa)), dof)), 3))
        facts = dict(E_first=float(E[0]) if E else None, E_last=float(E[-1]) if E else None, cyc=cyc)
        if have:
            els, X1, _ = a1.xyz_file(os.path.join(d, "job.xyz"))
            _, X0, _ = a1.xyz_file(os.path.join(d, "start.xyz"))
            Xs, X0s = X1[:NSUB], X0[:NSUB]
            br, fo, k5 = p5(Xs)
            if word is None and k5 != "reactant":
                word = "REACTED"
            out_l.append(P("(c) it is a reactant by P5's distances: O7-C8 %.3f A, C0-C12 %.3f A (at most 1.80 and at least 2.40): %s." % (br, fo, "yes" if k5 == "reactant" else "NO"), 3))
            worst, dmax = bonds[0], 0.0
            for i, q in bonds:
                c = dist(Xs[i], Xs[q]) - dist(frame[i], frame[q])
                if abs(c) > abs(dmax):
                    dmax, worst = c, (i, q)
            near = min((dist(X1[NSUB], Xs[kk]), nm(kk)) for kk in range(NSUB)) if len(X1) > NSUB else None
            if word is None and near is not None and near[0] < COLLAPSE:
                word = "COLLAPSED"
            if word is None and abs(dmax) > INTEGRITY:
                word = "BROKEN"
            out_l.append(P("(d) one molecule: the bond that changed most against the frame's R is %s-%s, by %+.3f A (limit 0.15): %s. No sphere carries a charge%s." % (
                nm(worst[0]), nm(worst[1]), dmax, "BROKEN" if abs(dmax) > INTEGRITY else "whole",
                "" if near is None else "; the sphere of no charge stands %.2f A from the nearest atom (%s)" % near), 3))
            facts.update(X=Xs, X0=X0s, br=br, fo=fo, els=els)
        else:
            out_l.append(P("(c), (d): not read, there is no last geometry.", 3))
        bound, legs = True, []
        for lv, n in (("def2-SVPD", "sv"), ("def2-TZVPD", "tz")):
            di, mo = pts[n + "_di"], pts[n + "_mo"]
            if di["status"] == "measured" and mo["status"] == "measured":
                _, w5 = d56.fifth_leg({"R": di, "TS": di}, {"R": mo, "TS": mo})
                v, wd = w5["TS"]
                legs.append("%s: dianion %.10f Eh, monoanion %.10f Eh, detachment energy %+.4f eV, monoanion's last analysis %s: %s" % (lv, di["E"], mo["E"], v, mo["stab"]["last"], wd))
                bound = bound and wd == "BOUND"
                facts["E_" + n] = di["E"]
            else:
                legs.append("%s: not measured (dianion %s; monoanion %s)" % (lv, di["status"], mo["status"]))
                bound = False
        if word is None and not bound:
            word = "MOVED AND NOT TRUSTED"
        out_l.append(P("(e) the control's electron binding here: " + "; ".join(legs) + ".", 3))
        word = word or "PASSED"
        out_l.append(P("WORD: %s%s" % (word, (" (" + "; ".join(why) + ")") if why else ""), 3))
        if have:
            c0, c1 = w4.centroid([list(p) for p in X0s]), w4.centroid([list(p) for p in Xs])
            ang, rmsd = w4.superpose([list(p) for p in X0s], [list(p) for p in Xs])
            out_l.append(P("printed whatever the word, from its start: the centroid moved %.3f A; rotation %.2f degrees; internal RMSD %.3f A; C0-C12 %.3f A (start %.3f); O7-C8 %.3f A (start %.3f); the dihedral O7-C8-C17-O19 %+.1f degrees (start %+.1f); the dihedral C0-C3-O7-C8 %+.1f degrees (start %+.1f)." % (
                dist(c0, c1), ang, rmsd, fo, dist(X0s[FRM[0]], X0s[FRM[1]]), br, dist(X0s[BRK[0]], X0s[BRK[1]]),
                a1.dihedral(*[Xs[i] for i in DIH]), a1.dihedral(*[X0s[i] for i in DIH]), a1.dihedral(*[Xs[i] for i in SWING]), a1.dihedral(*[X0s[i] for i in SWING])), 3))
            G = a1.engrad(os.path.join(d, "job.engrad"))
            if G is not None and len(G) == NSUB:
                idx = list(prep.MOVING)
                nf, nt = a1.net(Xs, G, idx, [e[0] for e in els])
                out_l.append(P("ORCA's last gradient (job.engrad) on the 21 moving atoms: net force %.3f kcal/mol/A, net torque about their centre of mass %.3f kcal/mol, largest Cartesian component %.2e Eh/bohr. Beside them the committed cases of section 4 (b): at rest 0.005 to 0.217 kcal/mol/A; not at rest 13.056, 14.391 and 72.959." % (
                    nf, nt, max(abs(c) for i in idx for c in G[i])), 3))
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
        rows.append(dict(run=s, kind="reactant", status=word, cycles=cyc, E_Eh=E[-1] if E else "", note="; ".join(why)))
        return word, out_l, facts

    def count(s):
        t = text[s]
        if t is None:
            return dict(ok=False, why="NOT RUN: no output")
        if "ORCA TERMINATED NORMALLY" not in t:
            return dict(ok=False, why="ORCA did not end normally")
        own = b.orca_list(t)
        h = b.hess_file(np, j(s, "job.hess"))
        if h is None or len(h[1]) != NSUB:
            return dict(ok=False, why="no readable Hessian file of 24 atoms")
        w = b.block_wavenumbers(np, h[0], h[1], prep.MOVING)
        rows_a = float(np.abs(h[0][[3 * q + c for q in prep.ANCHORS for c in range(3)], :]).max())
        imag = [float(v) for v in w if v < 0]
        return dict(ok=True, n=len(w), imag=imag, counted=[v for v in imag if v <= -COUNTED], small=[v for v in imag if v > -COUNTED],
                    own_imag=None if own is None else sorted(v for v in own if v < 0), rows_a=rows_a, lowest_real=min([float(v) for v in w if v > 0] or [0.0]),
                    central=bool(re.search(r"^Central differences\s+\.\.\.\s+used", t, re.M)), nd=b.num(r"^Number of displacements\s+\.\.\.\s+(\d+)", t))

    def against_record(s, c):
        r = b.record(os.path.join(D, s))
        if not c.get("ok") or "imaginary_counted" not in r:
            return
        theirs = [float(v) for v in r["imaginary_counted"].split()] if r["imaginary_counted"] != "none" else []
        if len(theirs) != len(c["counted"]) or any(abs(v - y) > 0.011 for v, y in zip(sorted(theirs), sorted(c["counted"]))):
            stop("%s: this reader counts %s and the in-job program recorded %s. One of the two is wrong; nothing is written until it is understood." % (
                s, " ".join("%.2f" % v for v in c["counted"]) or "none", r["imaginary_counted"]))

    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - NOTE 3 - RESULT", "The held control's reactant, re-optimised from H_rirc one way and the other along its imaginary mode", "=" * W, "",
         P("Read by cs6_d62c.py under %s (section 5), which was committed with the inputs of d62h before any job was submitted, beside %s. Round 1's reading of the held arm stands as committed: %s." % (
             NOTE, PRE, "R62.4 %s, R62.5 %s (P5 %s), no B" % (r1_ts, r1_path, r1_p5))),
         "   results repository at %s" % head[:12]]
    for f in ("cs6_d62c.py", "cs6_d62c_prepare.py", "cs6_d62_stage2.py", "cs6_d62b.py", "cs6_d62a.py"):
        L.append("   %-22s sha256 %s" % (f, sha(os.path.join(P2, f))))
    L += ["", P("THE GATES, as they held: the note and the pre-registration are the committed ones; the eleven programs this reader uses are the committed ones; every input of d62h is the file the committed prepare program forms from the committed files of d62; round 1's chains are committed and %s reads, in the held arm, R62.4 %s and R62.5 %s with P5 %s; every output echoes the input beside it; every link is byte for byte the file the step before it left; no anchor and no sphere moved and ORCA's fixed atoms are 4, 15 and 23 alone; the Hessian routine of round 1's reader gives the list ORCA printed for %s to %.3f cm-1 (limit %.2f)." % (
        firsts[0], r1_ts, r1_path, r1_p5, HESS_REF, hess_err, HESS_TOL)), "",
        P("READINGS OF THE TEXT, as round 1 made them for the control and quoted in its result: section 4 (d) compares bonds with the frame-42436 structure of the same kind (here R); section 4 (e) asks a detachment energy above zero with the monoanion's last analysis STABLE at both levels; B is formed from the single points on the last geometries."), ""]

    ref_pts = {"H_rirc": points(D1, "H_rirc", False), "H_R0": points(D1, "H_R0", False), "H_ts": points(D1, "H_ts", False)}
    refX = {s: a1.xyz_file(os.path.join(D1, s, "job.xyz"))[1][:NSUB] for s in ("H_rirc", "H_R0")}
    res = {}
    for x in ("p", "m"):
        opt, fq = "H%s_rirc" % x, "H%s_rircfreq" % x
        L += ["=" * W, "N3.1  %s, %s" % (opt, "C0-C12 shorter at its start" if x == "p" else "C0-C12 longer at its start"), "=" * W, ""]
        pts = points(D, opt, True)
        L.append("   P6, the reactant re-optimised (%s):" % opt)
        w6, ls, fct = structure(opt, pts)
        L += ls
        c8 = count(fq)
        against_record(fq, c8)
        L.append("   P8, its frequencies (%s):" % fq)
        if not c8["ok"]:
            L.append("   the count is not made: %s." % c8["why"])
            p8 = False
        else:
            L.append(P("counted on the 63 by 63 block of the moving atoms, masses from the Hessian file, nothing projected out: %d values. Imaginary of 20 cm-1 or more: %s. Smaller imaginary values, listed and not counted: %s. ORCA's own printed list for this held run, shown and not counted: %s. The anchors' rows of the Hessian file hold nothing above %.1e. The lowest real value: %.2f cm-1." % (
                c8["n"], " ".join("%.2f" % v for v in c8["counted"]) or "none", " ".join("%.2f" % v for v in c8["small"]) or "none",
                "no list printed" if c8["own_imag"] is None else (" ".join("%.2f" % v for v in c8["own_imag"]) or "no imaginary value"), c8["rows_a"], c8["lowest_real"]), 3))
            L.append(P("central differences %s; displacements %s (the text: 126)." % ("used" if c8["central"] else "NOT said to be used", c8["nd"]), 3))
            if any(abs(abs(v) - COUNTED) <= HESS_TOL for v in c8["imag"]):
                L.append(P("NOTE: an imaginary value lies within %.2f cm-1 of the line at 20 cm-1, which is this routine's own error against ORCA's list." % HESS_TOL, 3))
            p8 = len(c8["counted"]) == 0
            L.append(P("P8 (\"a minimum has no counted imaginary mode\"): %s." % ("PASSED" if p8 else "NOT PASSED"), 3))
        rows.append(dict(run=fq, kind="frequencies", status="counted" if c8["ok"] else c8["why"], counted_imaginary=" ".join("%.2f" % v for v in c8.get("counted", [])) or ("none" if c8["ok"] else "")))
        minimum = w6 == "PASSED" and p8
        L.append(P("N3.1 %s: %s" % (opt, "A MINIMUM" if minimum else "NOT A MINIMUM (P6: %s; P8: %s)" % (w6, "passed" if p8 else "not passed" if c8["ok"] else "not counted")), 3))
        # N3.4, beside
        if "E_sv" in fct and "E_tz" in fct:
            e0 = {n: ref_pts["H_rirc"][n + "_di"] for n in ("sv", "tz")}
            if all(e0[n]["status"] == "measured" for n in ("sv", "tz")):
                L.append(P("beside it (N3.4, it decides nothing): its dianion less H_rirc's, on the last geometries: %+.4f kcal/mol at def2-SVPD, %+.4f at def2-TZVPD." % (
                    (fct["E_sv"] - e0["sv"]["E"]) * H2K, (fct["E_tz"] - e0["tz"]["E"]) * H2K), 3))
        if "X" in fct:
            for s in ("H_rirc", "H_R0"):
                ang, rmsd = w4.superpose([list(p) for p in refX[s]], [list(p) for p in fct["X"]])
                Y = refX[s]
                L.append(P("against %s's last geometry (N3.4): internal RMSD %.3f A; C0-C12 %.3f A (%s %.3f); O7-C8 %.3f A (%s %.3f); C0-C3-O7-C8 %+.1f degrees (%s %+.1f); O7-C8-C17-O19 %+.1f degrees (%s %+.1f)." % (
                    s, rmsd, fct["fo"], s, dist(Y[FRM[0]], Y[FRM[1]]), fct["br"], s, dist(Y[BRK[0]], Y[BRK[1]]),
                    a1.dihedral(*[fct["X"][i] for i in SWING]), s, a1.dihedral(*[Y[i] for i in SWING]),
                    a1.dihedral(*[fct["X"][i] for i in DIH]), s, a1.dihedral(*[Y[i] for i in DIH])), 3))
        L.append("")
        res[x] = dict(opt=opt, minimum=minimum, facts=fct, word=w6, p8=p8, c8=c8)

    # ---- N3.2, the choice
    L += ["=" * W, "N3.2  THE CHOICE (fixed in the note before any output)", "=" * W, ""]
    mins = [x for x in ("p", "m") if res[x]["minimum"] and "E_sv" in res[x]["facts"]]
    chosen = None
    if len(mins) == 2:
        dsv = (res["p"]["facts"]["E_sv"] - res["m"]["facts"]["E_sv"]) * H2K
        if abs(dsv) < TIE:
            chosen = "p"
            L.append(P("Both are minima. Their dianions at def2-SVPD differ by %+.4f kcal/mol (Hp less Hm), under %.2f, so Hp is taken, as the note says; both are printed above." % (dsv, TIE), 3))
        else:
            chosen = "p" if dsv < 0 else "m"
            L.append(P("Both are minima. Hp less Hm at def2-SVPD: %+.4f kcal/mol, so %s, the lower, is taken." % (dsv, res[chosen]["opt"]), 3))
    elif len(mins) == 1:
        chosen = mins[0]
        L.append(P("One is a minimum: %s. It is taken." % res[chosen]["opt"], 3))
    else:
        L.append(P("NOT RESOLVED: neither re-optimisation is a minimum by N3.1. No B is formed. What is done next (the note names a finer integration grid, which changes the level) is for Jessica to decide and is not set here.", 3))
    L.append("")

    # ---- N3.3, the barrier beside round 1
    L += ["=" * W, "N3.3  THE HELD BARRIER BESIDE ROUND 1", "=" * W, ""]
    ts_pts = ref_pts["H_ts"]
    if chosen is None:
        L.append(P("NO B(N3): N3.2 is NOT RESOLVED. Round 1's reading stands alone: R62.5 NO PATH, no B.", 3))
        summary.append("N3.1: Hp_rirc %s; Hm_rirc %s. N3.2: NOT RESOLVED. N3.3: no B(N3); round 1's R62.5 NO PATH and no B stand." % (
            "A MINIMUM" if res["p"]["minimum"] else "NOT A MINIMUM", "A MINIMUM" if res["m"]["minimum"] else "NOT A MINIMUM"))
    elif r1_ts != "PASSED" or r1_p5 != "passed" or not all(ts_pts[n + "_di"]["status"] == "measured" for n in ("sv", "tz")):
        L.append(P("NO B(N3): %s." % "; ".join(y for y in ("round 1 did not read R62.4 PASSED for H_ts" if r1_ts != "PASSED" else "",
                                                             "round 1 did not read P5 passed in the held arm" if r1_p5 != "passed" else "",
                                                             "a dianion single point of H_ts is not measured" if not all(ts_pts[n + "_di"]["status"] == "measured" for n in ("sv", "tz")) else "") if y), 3))
        summary.append("N3.2: %s chosen. N3.3: no B(N3) (see N3.3). Round 1's R62.5 NO PATH and no B stand." % res[chosen]["opt"])
    else:
        f = res[chosen]["facts"]
        Bv = {n: (ts_pts[n + "_di"]["E"] - f["E_" + n]) * H2K for n in ("sv", "tz")}
        L.append(P("B(N3) = E(H_ts) - E(%s), from the dianion single points on the last geometries: %.4f kcal/mol at def2-SVPD and %.4f kcal/mol at def2-TZVPD. H_ts's single points read anew from its committed outputs: %.10f and %.10f Eh." % (
            res[chosen]["opt"], Bv["sv"], Bv["tz"], ts_pts["sv_di"]["E"], ts_pts["tz_di"]["E"]), 3))
        L.append(P("the text's direction, said beside every number of this arm: \"TOWARD A LOWER BARRIER than a substrate that is free, and than any softer hold. Three fixed atoms are a hold of unlimited stiffness; a scaffold gives.\"", 3))
        L.append(P("the note's direction for its own departure: the re-optimised reactant used TightOpt where the TS used ORCA's default thresholds; TOWARD A HIGHER held barrier, size not known.", 3))
        L.append(P("Round 1's reading stands as committed: R62.5 NO PATH, no B. B(N3) is reported beside it, never in its place.", 3))
        h0 = ref_pts["H_R0"]
        if all(h0[n + "_di"]["status"] == "measured" for n in ("sv", "tz")):
            L.append(P("P7, beside and never in place of B(N3) (N3.4): R0 is H_R0 of the first part. dR0 = E(H_R0) - E(%s): %+.4f kcal/mol at def2-SVPD, %+.4f at def2-TZVPD. E(H_ts) - E(H_R0): %.4f and %.4f kcal/mol." % (
                res[chosen]["opt"], (h0["sv_di"]["E"] - f["E_sv"]) * H2K, (h0["tz_di"]["E"] - f["E_tz"]) * H2K,
                (ts_pts["sv_di"]["E"] - h0["sv_di"]["E"]) * H2K, (ts_pts["tz_di"]["E"] - h0["tz_di"]["E"]) * H2K), 3))
        if "load" in f:
            nf, nt, tens, sides, chk = f["load"]
            L.append(P("the load on the anchors at %s (as R62.9; it decides nothing): net force on the three %.3f kcal/mol/A, net torque about their centroid %.3f kcal/mol; tensions %s kcal/mol/A (positive: the side would lengthen if freed). What is left after the tensions has the three's net force and torque to %.1e." % (
                res[chosen]["opt"], nf, nt, "; ".join("%s-%s %+.3f" % (nm(prep.ANCHORS[i]), nm(prep.ANCHORS[q]), v) for (i, q), v in zip(sides, tens)), chk), 3))
        summary.append("N3.1: Hp_rirc %s; Hm_rirc %s. N3.2: %s. N3.3: B(N3) = %.4f kcal/mol at def2-SVPD and %.4f at def2-TZVPD (the control in vacuo, three atoms held; beside round 1's R62.5 NO PATH, which stands; not quoted as a result)." % (
            "A MINIMUM" if res["p"]["minimum"] else "NOT A MINIMUM", "A MINIMUM" if res["m"]["minimum"] else "NOT A MINIMUM", res[chosen]["opt"], Bv["sv"], Bv["tz"]))
    L += ["", "=" * W, "WHAT THIS IS NOT (the note, sections 5 and 6, in short; its own words govern)", "=" * W, "",
          P("The control carries no charges, so nothing here says what a design does. In vacuo, one frame, three atoms held. Round 1's reading is not changed. By R62.13 nothing here is quoted as a result, and no design is kept or dropped on it."), "",
          P(" ".join(summary))]
    with open(a.result, "w") as fh:
        fh.write("\n".join(L) + "\n")
    cols = ["run", "kind", "status", "cycles", "E_Eh", "stability_last", "counted_imaginary", "note"]
    with open(a.tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows))
    print("\n".join(L))


if __name__ == "__main__":
    main()
