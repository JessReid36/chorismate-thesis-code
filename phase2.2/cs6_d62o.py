#!/usr/bin/env python3
"""cs6_d62o.py - reads the folder d62o/ of STAGE 6, DIAGNOSTIC 62: the reactant of each design in the FREE ARM, BEGUN FROM
THE FRAME-42436 R (STAGE6_DIAGNOSTIC62_NOTE6_20261207.txt), by R62.3 and section 4 of STAGE6_DIAGNOSTIC62_20261130.txt
with A1.5 of STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt, as round 2's free reactants are read; and prints beside each
what NOTE 6, section 4, b, names. It adds no reading of its own. It is the committed reader of round 2 (cs6_d62r.py)
in everything section 4 reads: conditions (a) to (e) and their words are that reader's lines, unchanged.

   python3 cs6_d62o.py --res <results repo> --code <code repo> --prereg <the text> --amend <AMENDMENT 1> --note <NOTE 6>
                       --result <file> --tsv <file>

For each of the three reactants, section 4:
   (a) it ran and converged, with the thresholds ORCA printed being TightOpt's (A1.2)            NOT CONVERGED, NOT AT TIGHTOPT
   (b) its coordinates were complete: it moved in Cartesians                                        NOT AT REST
   (c) it is a reactant by P5's distances                                                           REACTED
   (d) no sphere within 1.2 A of an atom, and no bond but C0-C12 and O7-C8 changed by more than 0.15 A against the
       free control's reactant (A1.5: Ft_R0 where it passed T1, else round 1's F_R0)                COLLAPSED, BROKEN
   (e) the legs at both levels against the run without charges at the same geometry: no flag of D56's four legs at
       that structure, and the detachment energy above zero with the monoanion's last analysis STABLE
                                                                                                    MOVED AND NOT TRUSTED
Printed whatever the word: the displacement of the centroid, the rotation and the internal RMSD from its start, which
is the frame's R; C0-C12, O7-C8 and the dihedral O7-C8-C17-O19 beside the control's; the nearest atom to a sphere; the
net force and torque on the 24 atoms; the split of the change from the control's reactant into the field's part and
the substrate's own strain (it decides nothing). No line is drawn at a distance.
Printed beside each, deciding nothing (NOTE 6, section 4, b): the same design from item 18's start (F_<design>_R0 of
round 2): its word there, how far the two last geometries lie from one another as they lie and after the best
superposition, and which is lower; and the control from the same start (F_R0 of round 1, and Ft_R0 where it passed
T1): how far each moved from the 24 atoms both began from, and C0-C12, O7-C8, C4-C15, C4-O23 and the dihedral.

GATES (a gate that fails writes nothing): the text, the amendment and the two notes by sha256; every program used
committed and unmodified; every input of d62o is what the committed cs6_d62o_prepare.py forms from the committed
files, and its in-job program is the code repository's cs6_d62_stage4.py; the control at TightOpt is committed with
exactly one result, from which Ft_R0's word is taken; round 2 is committed with exactly one result and its table, from
which the word of each F_<design>_R0 is taken; every output echoes the input beside it; each single-point folder holds
the committed input, the 24 atoms of its optimisation's last geometry and, where it carries charges, D56's charge
file; no sphere moved; each start holds the frame's R; what this reader finds equals what the in-job program recorded.
The in-job program's words decide nothing here. Helpers are loaded from the committed cs6_d62a.py, cs6_d62b.py and
cs6_d56.py. Needs numpy."""
import argparse, importlib.util, os, re, subprocess, sys, textwrap

PIN_PREREG = "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"
PIN_AMEND = "726fdcea9469236950bf7e1d85aeaf08f0bf3aa9ee68ab15b2cc9eccf3951684"
PIN_NOTE = "119e70faeae27b20dd7e5da699739aa9177905ae0d962c7cee3f9ec7455b3bfb"
PIN_NOTE5 = "351cd7969dccf95ebabf58effc2d8377b5ee9dd1b4d572e7a4db515b6ea5b426"
S6REL = "phase2.2/cs_stage6"
DIR, D62, D62T, D62R = "d62o", "d62", "d62t", "d62r"
PRE = "STAGE6_DIAGNOSTIC62_20261130.txt"
AMEND = "STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt"
NOTE = "STAGE6_DIAGNOSTIC62_NOTE6_20261207.txt"
NOTE5 = "STAGE6_DIAGNOSTIC62_NOTE5_20261207.txt"
R2TSV = "d62r.tsv"
USES = ("cs6_d62o.py", "cs6_d62o_prepare.py", "cs6_d62_stage4.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d62_prepare.py",
        "cs6_d40.py", "cs6_d33b.py", "cs6_d56.py", "cs6_d53.py", "cs6_audit.py", "wp4_analyse.py", "cs5_grid.py")
LJ_PRMS = "05_qmmm/13_bridge/complex_solvated.ORCAFF.prms"
NSUB = 24
R_BRK_MAX, R_FRM_MIN = 1.80, 2.40     # A, P5's distances
INTEGRITY, COLLAPSE = 0.15, 1.2       # A (section 4, d; STAGE6_CRITERIA)
MOVE_TOL = 1e-6                       # A
SHELL_TOL = 0.01                      # kcal/mol: the shell formed here against ORCA's own (MM) change, as R62.1's tolerance
TIGHT = (("TolE", 1.0e-6), ("TolMAXG", 1.0e-4), ("TolRMSG", 3.0e-5), ("TolMAXD", 1.0e-3), ("TolRMSD", 6.0e-4))   # ORCA's TightOpt
BRK, FRM = (7, 8), (0, 12)
DIH = (7, 8, 17, 19)
BOHR = 0.529177210903
CTL = {"free": ("Ft_R0", "F_R0")}                                # the free control's reactant at TightOpt, and round 1's
OPEN = ((4, 15), (4, 23))                                         # C4-C15 and C4-O23, the text's distances of the opening (section 1, item 12)
W = 100
# printed in every result of this reader
LOOK = """A LOOK, DISCLOSED. NOTE 6, section 2 (b and e), says what Claude had seen when these three were decided: the shell's
energy at the starts of round 2 and at these starts, formed from committed files, and status printouts of the running
jobs. On 7 December 2026, while jobs of d62o, of round 2 and of the control at TightOpt were still running (status
printout of 20:40), Claude tested this reader in its sandbox on stand-in files: committed outputs put in the new
folders' place, each step's last geometry being its start, with stand-ins for the readings of round 2 and of the
control at TightOpt. The stand-in result showed nothing of a design but the shell at these three starts, -1.8822, -3.8537 and
-6.6377 kcal/mol, which NOTE 6 states. No output of d62o, of round 2 or of the control at TightOpt had been seen by
Claude when this reader was written and tested, and nothing in it was changed afterwards. Every reading here was
fixed in the text and in NOTE 6 before."""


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


def engrad_file(p):
    """ORCA's gradient file: (gradient in Eh/bohr, one triple for each atom; places in A, one triple for each atom);
    None if it cannot be read. Through QMMM it holds the atoms of ORCA's optimiser, which may be more than the 24."""
    try:
        L = [l.strip() for l in open(p).read().split("\n") if l.strip() and not l.strip().startswith("#")]
        n = int(L[0])
        g = [float(x) for x in L[2:2 + 3 * n]]
        rows = [l.split() for l in L[2 + 3 * n:2 + 4 * n]]
        if len(g) != 3 * n or len(rows) != n or any(len(r) != 4 for r in rows):
            return None
        return [tuple(g[3 * i:3 * i + 3]) for i in range(n)], [tuple(float(v) * BOHR for v in r[1:4]) for r in rows]
    except (OSError, ValueError, IndexError):
        return None


def main():
    ap = argparse.ArgumentParser()
    for x in ("res", "code", "prereg", "amend", "note", "result", "tsv"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D, D1, DT = os.path.join(S6, DIR), os.path.join(S6, D62), os.path.join(S6, D62T)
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
    for path, pin, name in ((a.prereg, PIN_PREREG, PRE), (a.amend, PIN_AMEND, AMEND), (os.path.join(S6, NOTE5), PIN_NOTE5, NOTE5), (a.note, PIN_NOTE, NOTE)):
        if not os.path.isfile(path) or sha(path) != pin:
            stop("the file given is not the committed %s." % name)
    try:
        import numpy as np
    except ImportError:
        stop("numpy is not installed; this reader needs it.")
    prep, prepr, d40, d33b, d56, r53, audit, w4, grid = (load(os.path.join(P2, f), n) for f, n in (
        ("cs6_d62_prepare.py", "prep"), ("cs6_d62o_prepare.py", "prepr"), ("cs6_d40.py", "d40"), ("cs6_d33b.py", "d33b"),
        ("cs6_d56.py", "d56"), ("cs6_d53.py", "r53"), ("cs6_audit.py", "audit"), ("wp4_analyse.py", "w4"), ("cs5_grid.py", "grid")))
    M = dict(d40=d40, d33b=d33b, r53=r53, audit=audit)
    H2K = d56.H2K
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL) for t in tracked if t)
    for f in (PRE, AMEND, NOTE5, NOTE):
        if f not in tracked:
            stop("%s is not committed in the results repository." % f)

    # ---- gate: d62o's inputs
    try:
        F = prepr.build(S6)
    except (AssertionError, OSError) as e:
        stop("the committed cs6_d62o_prepare.py does not form d62o/ from the committed files: %s" % e)
    for p in sorted(F):
        if DIR + "/" + p not in tracked or rd(os.path.join(D, p)) != F[p]:
            stop("d62o/%s is not committed, or is not the file the committed prepare program forms from the committed files." % p)
    if a1.cmp_bytes(os.path.join(P2, prepr.STAGE4), os.path.join(D, prepr.STAGE4)) is False:
        stop("d62o/%s is not the in-job program of the code repository." % prepr.STAGE4)

    # ---- gate: the control at TightOpt has been read (A1.5), and what it read of the free reactant
    seconds = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_AMENDMENT1_CONTROL_RESULT_\d{8}\.txt$", t))
    if len(seconds) != 1 or D62T + "/HPC_MANIFEST.sha256" not in tracked:
        stop("the control at TightOpt (d62t) is not committed with exactly one result. By A1.5 a design's reactant is read after it.")
    flat = " ".join(rd(os.path.join(S6, seconds[0])).split())
    m = re.search(r"T1: Ht_ts (.+?), Ht_pirc (.+?), Ht_R0 (.+?), Ft_R0 (.+?)\. T2:", flat)
    if not m:
        stop("%s cannot be read for T1's words on Ht_R0 and Ft_R0." % seconds[0])
    t1 = {"Ht_R0": m.group(3), "Ft_R0": m.group(4)}
    ctl = {}
    for arm, (tight, old) in CTL.items():
        use = tight if t1[tight] == "PASSED" else old
        base = DT if use == tight else D1
        rel = "%s/%s/job.xyz" % (D62T if use == tight else D62, use)
        if rel not in tracked:
            stop("%s is not committed." % rel)
        ctl[arm] = dict(step=use, base=base, tight=use == tight, word=t1[tight], X=a1.xyz_file(os.path.join(base, use, "job.xyz"))[1][:NSUB])

    # ---- gate: round 2 has been read (NOTE 6, section 4, d), and what it read of the three free reactants
    thirds = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_ROUND2_RESULT_\d{8}\.txt$", t))
    if len(thirds) != 1 or D62R + "/HPC_MANIFEST.sha256" not in tracked or R2TSV not in tracked:
        stop("round 2 (d62r) is not committed with exactly one result and its table. By NOTE 6, section 4, d62o is read after it.")
    tl = [l.split("\t") for l in rd(os.path.join(S6, R2TSV)).split("\n") if l]
    r2 = dict((r["run"], r) for r in (dict(zip(tl[0], row)) for row in tl[1:]) if r.get("kind") == "reactant")
    for tag, name in prepr.DESIGNS:
        if "F_%s_R0" % tag not in r2 or not r2["F_%s_R0" % tag].get("status"):
            stop("%s does not hold round 2's word on F_%s_R0." % (R2TSV, tag))

    # ---- gate: echoes, the single-point folders, the hold
    designs = [(tag, name) for tag, name in prepr.DESIGNS]
    ST = [dict(zip(("step", "arm", "kind", "src", "sp", "job", "tag"), l.split("\t"))) for l in F["STEPS.tsv"].split("\n")[1:] if l]
    name_of = dict(designs)
    forms = (("sv_di", "di", "q_sv_di"), ("sv_mo", "mo", "q_sv_mo"), ("sv_ctl", "ctl", "sv_ctl"), ("tz_di", "di", "q_tz_di"), ("tz_mo", "mo", "q_tz_mo"), ("tz_ctl", "ctl", "tz_ctl"))
    j = lambda s, f: os.path.join(D, s, f)
    has = lambda s: os.path.isfile(j(s, "job.out"))
    text = {s["step"]: (rd(j(s["step"], "job.out")) if has(s["step"]) else None) for s in ST}
    for s in ST:
        n, held = s["step"], s["arm"] == "held"
        if a1.echo_ok(os.path.join(D, n)) is False:
            stop("%s/job.out does not echo the committed job.inp beside it." % n)
        for form, kind, tmpl in forms:
            d = j(n, "sp_" + form)
            if not os.path.isdir(d):
                continue
            if not os.path.isfile(os.path.join(d, "job.inp")) or rd(os.path.join(d, "job.inp")) != F["sp_templates/%s.inp" % tmpl]:
                stop("%s/sp_%s/job.inp is not the committed sp_templates/%s.inp." % (n, form, tmpl))
            want = None
            if os.path.isfile(j(n, "job.xyz")):
                want = "%d\n%s: the 24 atoms of its last geometry (job.xyz), lines as ORCA wrote them\n" % (NSUB, n) + "".join("%s\n" % l for l in rd(j(n, "job.xyz")).split("\n")[2:2 + NSUB])
            if want is None or not os.path.isfile(os.path.join(d, "substrate.xyz")) or rd(os.path.join(d, "substrate.xyz")) != want:
                stop("%s/sp_%s/substrate.xyz is not the 24 atoms of %s/job.xyz." % (n, form, n))
            pcp = os.path.join(d, "pc.pc")
            if kind != "ctl" and (not os.path.isfile(pcp) or rd(pcp) != F["charges/%s.pc" % s["tag"]]):
                stop("%s/sp_%s/pc.pc is not D56's committed charge file of %s." % (n, form, name_of[s["tag"]]))
            if kind == "ctl" and os.path.exists(pcp):
                stop("%s/sp_%s holds a charge file; it is the run without charges." % (n, form))
            if a1.echo_ok(d) is False:
                stop("%s/sp_%s/job.out does not echo its job.inp." % (n, form))
        if has(n) and os.path.isfile(j(n, "job.xyz")):
            _, X1, _ = a1.xyz_file(j(n, "job.xyz"))
            _, X0, _ = a1.xyz_file(j(n, "start.xyz"))
            if len(X1) != len(X0):
                stop("%s/job.xyz does not hold the atoms of its start." % n)
            mv = max(dist(X1[i], X0[i]) for i in (list(prep.ANCHORS) if held else []) + list(range(NSUB, len(X0))))
            if mv > MOVE_TOL:
                stop("%s: %s is not where it started (%.1e A; limit 1e-6)." % (n, "an anchor or a sphere" if held else "a sphere", mv))
        if held and has(n):
            fa = b.fixed_atoms(text[n])
            if fa != list(prep.ANCHORS):
                stop("%s: ORCA's fixed atoms in the optimiser are %s, not 4, 15 and 23 alone." % (n, "not named" if fa is None else " ".join(str(y) for y in fa)))

    # ---- readings
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    rows, summary = [], []
    els, XR, _ = a1.xyz_file(os.path.join(S6, "frame_42436", "reactant_qm.xyz"))
    if [x[0] for x in els] != [x[0] for x in w4.NAMES]:
        stop("the frame's atoms are not in wp4_analyse.py's order.")
    nm = lambda i: els[i][0] + str(i)
    if [nm(i) for pr in OPEN for i in pr] != ["C4", "C15", "C4", "O23"]:
        stop("atoms 4, 15 and 23 are not C4, C15 and O23.")
    for s in ST:
        _, X0, _ = a1.xyz_file(j(s["step"], "start.xyz"))
        if max(dist(X0[i], XR[i]) for i in range(NSUB)) > 1e-9:
            stop("%s/start.xyz does not hold the frame's R (frame_42436/reactant_qm.xyz)." % s["step"])
    opening = lambda X: tuple(dist(X[i], X[q]) for i, q in OPEN)
    bonds = [bd for bd in w4.BONDS if tuple(sorted(bd)) not in (tuple(sorted(BRK)), tuple(sorted(FRM)))]
    eps, rmin = grid.load_lj(os.path.join(a.res, LJ_PRMS))
    shell = lambda Q, X: float(grid.lj_energy(np.array(Q), np.array(X), eps, rmin).sum())      # kcal/mol
    T4 = (audit.D_LW, audit.R_DIP, audit.GAP_ABS, audit.R_GAP)

    def plain(folder, nel):
        r = d40.read(folder, "plain", nel, d33b)
        r["status"] = "measured" if r.get("exists") and r.get("E") is not None else ("NOT RUN" if not r.get("exists") else "NOT MEASURED")
        return r

    def geo(X):
        return dist(X[BRK[0]], X[BRK[1]]), dist(X[FRM[0]], X[FRM[1]]), a1.dihedral(*[X[i] for i in DIH])

    def against(X0, X1):
        """centroid displacement, rotation, internal RMSD, the atom that moved most"""
        c0, c1 = w4.centroid([list(p) for p in X0]), w4.centroid([list(p) for p in X1])
        ang, rmsd = w4.superpose([list(p) for p in X0], [list(p) for p in X1])
        far = max((dist(X1[i], X0[i]), i) for i in range(NSUB))
        return dist(c0, c1), ang, rmsd, far

    def nearest(Q, X):
        return min((dist(p, X[k]), nm(k), q) for q, p in Q for k in range(NSUB))

    # the control's own dianion at its own structure, at both levels, read from its committed single points
    ctl_E = {}
    for arm in CTL:
        c = ctl[arm]
        ctl_E[arm] = {lv: plain(os.path.join(c["base"], c["step"], "sp_%s_di" % lv), 118) for lv in ("sv", "tz")}

    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - NOTE 6 - RESULT",
         "The three designs' free reactants begun from the frame's R, relaxed with ORCA's TightOpt thresholds", "=" * W, "",
         P("Read by cs6_d62o.py under %s (section 4 and R62.3), %s (A1.2, A1.5) and %s (section 4), after the control at TightOpt (%s) and round 2 (%s) were read." % (PRE, AMEND, NOTE, seconds[0], thirds[0])),
         "   results repository at %s" % head[:12]]
    for f in ("cs6_d62o.py", "cs6_d62o_prepare.py", "cs6_d62_stage4.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d56.py"):
        L.append("   %-22s sha256 %s" % (f, sha(os.path.join(P2, f))))
    L += ["", P("THE GATES, as they held: the text, the amendment and the two notes are the committed ones; the thirteen programs this reader uses are the committed ones; every input of d62o is the file the committed prepare program forms from the committed files; the control at TightOpt is committed and %s reads T1 %s for Ft_R0; round 2 is committed and %s holds its words on the three free reactants; every output echoes the input beside it; each single-point folder holds the committed input, the 24 atoms of its optimisation's last geometry and, where it carries charges, D56's charge file; no sphere moved; each start holds the frame's R." % (
        seconds[0], t1["Ft_R0"], R2TSV)), "",
        P("THE CONTROL'S STRUCTURE A DESIGN IS SET BESIDE (A1.5): %s." % (
            "%s/%s%s" % (D62T if ctl["free"]["tight"] else D62, ctl["free"]["step"], "" if ctl["free"]["tight"] else " OF ROUND 1, AT THE DEFAULT THRESHOLDS, because %s did not pass T1 (%s)" % (CTL["free"][0], ctl["free"]["word"])))), "",
        P("SAID BESIDE THIS START (NOTE 6, section 5). Item 18 named what it mixes when it left it: \"one job had to take up the control's own change in vacuo (the reactant opens, items 3 and 12) and the charges' together\". The control from the same start is set against it below. Two starts are two chances for a free reactant to pass, so this start opens no path. The partner without charges is not one run at one setting: F_R0 ran from this start at ORCA's default thresholds and Ft_R0 was relaxed on from F_R0's last geometry at TightOpt; the control ran as a plain job, a design through QMMM. No line is drawn at a distance (the text, section 4)."), "",
        P(LOOK), "",
        P("WHAT THESE THREE DECIDE (NOTE 6, section 4, c): NOTHING IN THE TEXT. 2c is run for a design whose free reactant OF ROUND 2 passed section 4. A reactant of d62o is not an end of 2c's path and not an end of any B."), ""]

    loads = []
    for s in ST:
        n, arm, tag = s["step"], s["arm"], s["tag"]
        held, name, c = arm == "held", name_of[tag], ctl[arm]
        d, t = os.path.join(D, n), text[n]
        pc = prep.read_pc(F["charges/%s.pc" % tag])
        Q = [p for q, p in pc]
        old = "F_%s_R0" % tag
        ro, do = r2[old], os.path.join(S6, D62R, old)
        L += ["=" * W, "%s  (%s, %d charges, %s arm; begun from the frame-42436 R, the start of the free control)" % (n, name, len(pc), arm), "=" * W, ""]
        if t is None:
            L += ["   NOT RUN: no output.", ""]
            rows.append(dict(run=n, arm=arm, design=name, kind="reactant", status="NOT RUN"))
            summary.append("%s NOT RUN (round 2's %s: %s)." % (n, old, ro["status"]))
            continue
        rec = b.record(d)
        word, why = None, []
        cyc, normal, conv = t.count("GEOMETRY OPTIMIZATION CYCLE"), "ORCA TERMINATED NORMALLY" in t, "THE OPTIMIZATION HAS CONVERGED" in t
        have = os.path.isfile(os.path.join(d, "job.xyz"))
        E = re.findall(r"^FINAL SINGLE POINT ENERGY \(QM/MM\)\s+(-?\d+\.\d+)", t, re.M)
        MM = re.findall(r"^FINAL SINGLE POINT ENERGY \(MM\)\s+(-?\d+\.\d+)", t, re.M)
        if not (cyc >= 1 and conv and normal and have):
            word = "NOT CONVERGED"
            why.append("%d cycle(s) begun; ORCA's word CONVERGED %s; normal end %s; job.xyz %s" % (cyc, "printed" if conv else "not printed", "yes" if normal else "no", "there" if have else "missing"))
        L.append(P("(a) ran and converged: %d cycle(s) begun; \"THE OPTIMIZATION HAS CONVERGED\" %s; ORCA ended %s." % (cyc, "printed" if conv else "NOT printed", "normally" if normal else "NOT normally"), 3))
        tol = tol_values(t)
        if word is None and not is_tight(tol):
            word = "NOT AT TIGHTOPT"
        L.append(P("the thresholds ORCA printed: %s. TightOpt's (A1.2): %s." % (", ".join("%s %.1e" % (k, tol[k]) for k, _ in TIGHT if k in tol) or "not printed", "yes" if is_tight(tol) else "NO"), 3))
        cart = "coordsys cartesian" in rd(os.path.join(d, "job.inp")) and "The optimization will be done in Cartesian displacement coordinates" in t
        dof = b.num(r"^The number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t)
        fa = b.fixed_atoms(t)
        reg = b.num(r"^Size of region for optimizer\s+\.\.\.\s+(\d+)", t)
        second = held and fa == list(prep.ANCHORS) and dof == 72
        if word is None and not (cart or second):
            word = "NOT AT REST"
        L.append(P("(b) coordinates complete, the ways of the text: moved in Cartesians: %s; ORCA's fixed atoms 4, 15, 23 with 72 degrees of freedom: %s. A design carries charges, so one of these two must hold: %s. ORCA's own words: fixed atoms used in its optimiser %s; its region %s atoms.%s" % (
            "yes" if cart else "no", "yes" if second else "no", "it does" if (cart or second) else "NEITHER DOES",
            "none named" if fa is None else " ".join(map(str, fa)), reg,
            "" if held else " In the free arm a sphere ORCA takes in by its distance rule stands still and has no freedom (NOTE 5, section 4)."), 3))
        facts = {}
        if have:
            _, X1, _ = a1.xyz_file(os.path.join(d, "job.xyz"))
            _, X0, _ = a1.xyz_file(os.path.join(d, "start.xyz"))
            Xs, X0s, XC = X1[:NSUB], X0[:NSUB], c["X"]
            br, fo, dh = geo(Xs)
            reactant = br <= R_BRK_MAX and fo >= R_FRM_MIN
            if word is None and not reactant:
                word = "REACTED"
            L.append(P("(c) it is a reactant by P5's distances: O7-C8 %.3f A (at most 1.80), C0-C12 %.3f A (at least 2.40): %s." % (br, fo, "yes" if reactant else "NO"), 3))
            near1, near0 = nearest(pc, Xs), nearest(pc, X0s)
            worst, dmax = bonds[0], 0.0
            for i, q in bonds:
                ch = dist(Xs[i], Xs[q]) - dist(XC[i], XC[q])
                if abs(ch) > abs(dmax):
                    dmax, worst = ch, (i, q)
            if word is None and near1[0] < COLLAPSE:
                word = "COLLAPSED"
            if word is None and abs(dmax) > INTEGRITY:
                word = "BROKEN"
            L.append(P("(d) no collapse and one molecule: the nearest sphere stands %.3f A from an atom (%s; its charge %+.2f e; limit 1.2): %s. The bond that changed most against the control's %s is %s-%s, by %+.3f A (limit 0.15): %s." % (
                near1[0], near1[1], near1[2], "COLLAPSED" if near1[0] < COLLAPSE else "no collapse", c["step"], nm(worst[0]), nm(worst[1]), dmax, "BROKEN" if abs(dmax) > INTEGRITY else "whole"), 3))
            facts.update(X=Xs, X0=X0s, br=br, fo=fo, dh=dh, near1=near1, near0=near0)
        else:
            L.append(P("(c), (d): not read, there is no last geometry.", 3))
        # (e) the legs, at both levels, against the run without charges at the same geometry
        atoms = [(els[i][0],) + tuple(facts["X"][i]) for i in range(NSUB)] if have else None
        legs_ok, lines, en, edi = True, [], {}, {}
        for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
            di = d56.read_run(M, os.path.join(d, "sp_%s_di" % lv), "di")
            mo = d56.read_run(M, os.path.join(d, "sp_%s_mo" % lv), "mo")
            c0 = d56.read_run(M, os.path.join(d, "sp_%s_ctl" % lv), "ctl")
            for form, r in (("di", di), ("mo", mo), ("ctl", c0)):
                rows.append(dict(run="%s/sp_%s_%s" % (n, lv, form), arm=arm, design=name, kind="single point", status=r["status"], E_Eh="" if r.get("E") is None else "%.10f" % r["E"],
                                 stability_last=(r.get("stab") or {}).get("last") or "", note="; ".join(r.get("why") or [])))
            z = r53.legs(di, c0, atoms, pc, T4) if atoms is not None and c0["status"] == "measured" and di["status"] in ("measured", "DID NOT CONVERGE") else dict(r53.NOZ)
            _, w5 = d56.fifth_leg({"R": di, "TS": di}, {"R": mo, "TS": mo})
            v, wd = w5["R"]
            ok = di["status"] == "measured" and c0["status"] == "measured" and not z["flags"] and wd == "BOUND"
            legs_ok = legs_ok and ok
            lines.append("%s: the dianion with the charges %s, the monoanion with them %s, the dianion without them %s. Flags of the four legs: %s%s.%s Detachment energy %s, the monoanion's last analysis %s: %s" % (
                lvn, di["status"], mo["status"], c0["status"], "; ".join(z["flags"]) or "none",
                ("; withheld: " + "; ".join(z["held"])) if z["held"] else "",
                "" if z["rise"] is None else " Loewdin rise %+.4f e, dipole %s of the control's, gap %s." % (z["rise"], "not formed" if z["ratio"] is None else "%.2f" % z["ratio"], "withheld" if not z["gap_read"] else "%.4f eV" % z["gap"]),
                "not formed" if v is None else "%+.4f eV" % v, (mo.get("stab") or {}).get("last") or "not read", wd))
            if di["status"] == "measured" and c0["status"] == "measured":
                en[lv] = (di["E"], c0["E"])
            if di["status"] == "measured":
                edi[lv] = di["E"]
        if word is None and not legs_ok:
            word = "MOVED AND NOT TRUSTED"
        for x in lines:
            L.append(P("(e) " + x, 3))
        word = word or "PASSED"
        L.append(P("R62.3, WORD: %s%s" % (word, (" (" + "; ".join(why) + ")") if why else ""), 3))
        if have:
            Xs, X0s, XC = facts["X"], facts["X0"], c["X"]
            cs, an_s, rm_s, far_s = against(X0s, Xs)
            L.append(P("printed whatever the word. From its start, the frame's R, where the lowering was measured: the centroid moved %.3f A; rotation %.2f degrees; internal RMSD %.3f A; the atom that moved most moved %.3f A (%s)." % (
                cs, an_s, rm_s, far_s[0], nm(far_s[1])), 3))
            g0, gc = geo(X0s), geo(XC)
            L.append(P("C0-C12 %.3f A (its start, the frame's R, %.3f; the control's %s %.3f). O7-C8 %.3f A (%.3f; %.3f). The dihedral O7-C8-C17-O19 %+.1f degrees (%+.1f; %+.1f)." % (
                facts["fo"], g0[1], c["step"], gc[1], facts["br"], g0[0], gc[0], facts["dh"], g0[2], gc[2]), 3))
            L.append(P("the nearest atom to a sphere: %.3f A (%s; charge %+.2f e); at its start %.3f A (%s; %+.2f e)." % (facts["near1"] + facts["near0"]), 3))
            if held:
                idx = list(prep.MOVING)
                dd = [dist(Xs[i], XC[i]) for i in idx]
                rms = (sum(x * x for x in dd) / len(dd)) ** 0.5
                big = max(zip(dd, idx))
                facts.update(rms=rms, big=big)
                L.append(P("against the control's %s, in the frame the three anchors share: the 21 moving atoms differ by %.3f A (RMS) and by %.3f A at most (%s). They are what the charges did to the shape (the text, section 4)." % (c["step"], rms, big[0], nm(big[1])), 3))
            else:
                _, _, rm_c, _ = against(XC, Xs)
                facts.update(cs=cs, an=an_s)
                L.append(P("against the control's %s: internal RMSD %.3f A. Places are not compared in the free arm (the text, section 4)." % (c["step"], rm_c), 3))
            eg = engrad_file(os.path.join(d, "job.engrad"))
            if eg is not None and len(eg[0]) >= NSUB and max(dist(eg[1][i], Xs[i]) for i in range(NSUB)) < 1e-5:
                G = eg[0][:NSUB]
                idx = list(prep.MOVING) if held else list(range(NSUB))
                nf, nt = a1.net(Xs, G, idx, [e[0] for e in els])
                L.append(P("ORCA's last gradient (job.engrad%s) on the %s: net force %.3f kcal/mol/A, net torque about their centre of mass %.3f kcal/mol, largest Cartesian component %.2e Eh/bohr. Beside them the committed cases of section 4 (b): at rest 0.005 to 0.217 kcal/mol/A; not at rest 13.056, 14.391 and 72.959." % (
                    "" if len(eg[0]) == NSUB else "; it holds %d atoms, the 24 and the sphere(s) in ORCA's optimiser" % len(eg[0]), "21 moving atoms" if held else "24 atoms", nf, nt, max(abs(x) for i in idx for x in G[i])), 3))
                if held:
                    loads.append((n, a1.anchors_load(np, Xs, G, prep.ANCHORS)))
            else:
                L.append(P("ORCA's last gradient: job.engrad is not there, or its first 24 atoms are not the last geometry's; the net force, the torque and the load on the anchors are not formed for this structure.", 3))
            # the shell, and the split of the change from the control's reactant
            sh1, sh0 = shell(Q, Xs), shell(Q, X0s)
            if len(MM) >= 2:
                dmm = (float(MM[-1]) - float(MM[0])) * H2K
                L.append(P("the shell (the Lennard-Jones energy of the spheres with the 24 atoms, formed here from the committed parameters): %+.4f kcal/mol at its last geometry, %+.4f at its start; the change %+.4f. ORCA's own (MM) energy changed by %+.4f from its first to its last: %s (%.2f kcal/mol)." % (
                    sh1, sh0, sh1 - sh0, dmm, "THEY AGREE" if abs(dmm - (sh1 - sh0)) <= SHELL_TOL else "THEY DIFFER, and the energies with the shell below carry that", SHELL_TOL), 3))
            else:
                L.append(P("the shell formed here: %+.4f kcal/mol at its last geometry, %+.4f at its start. ORCA's own (MM) energies were not read, so it is not checked against them." % (sh1, sh0), 3))
            parts = []
            for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                ce = ctl_E[arm][lv]
                if lv in en and ce["status"] == "measured":
                    field = (en[lv][0] - en[lv][1]) * H2K + sh1
                    strain = (en[lv][1] - ce["E"]) * H2K
                    parts.append("%s: the field's part %+.4f kcal/mol (the energy with the charges and the shell less the energy without them, at this geometry), the substrate's own strain %+.4f (the energy without charges here less the control's at %s), together %+.4f" % (lvn, field, strain, c["step"], field + strain))
                    facts["leg_" + lv] = field + strain
                else:
                    parts.append("%s: not formed (a single point is not measured)" % lvn)
            L.append(P("the change from the control's reactant, split (the text, section 2; it decides nothing): " + "; ".join(parts) + ".", 3))
            # ---- NOTE 6, section 4, b: beside the same design from item 18's start, and beside the control from the same start
            bes = ["BESIDE, DECIDING NOTHING (%s, section 4, b). THE SAME DESIGN FROM ITEM 18'S START, %s of round 2: its word there is %s." % (NOTE, old, ro["status"])]
            if "%s/%s/job.xyz" % (D62R, old) in tracked:
                _, Xo, _ = a1.xyz_file(os.path.join(do, "job.xyz"))
                if len(Xo) != len(X1) or max(dist(Xo[i], X1[i]) for i in range(NSUB, len(X1))) > MOVE_TOL:
                    stop("%s and %s do not hold their spheres at the same places." % (n, old))
                Xo = Xo[:NSUB]
                dd = [dist(Xs[i], Xo[i]) for i in range(NSUB)]
                big = max(zip(dd, range(NSUB)))
                _, rm_o = w4.superpose([list(p) for p in Xo], [list(p) for p in Xs])
                bes.append("As they lie (the spheres stand at the same places in both), the two last geometries differ by %.3f A (RMS over the 24 atoms) and by %.3f A at most (%s); after the best superposition the internal RMSD is %.3f A." % (
                    (sum(x * x for x in dd) / NSUB) ** 0.5, big[0], nm(big[1]), rm_o))
                Eo = re.findall(r"^FINAL SINGLE POINT ENERGY \(QM/MM\)\s+(-?\d+\.\d+)", rd(os.path.join(do, "job.out")), re.M) if "%s/%s/job.out" % (D62R, old) in tracked else []
                sho = shell(Q, Xo)
                ep = ["their own last energies through QMMM at the working level %s" % ("%+.4f kcal/mol" % ((float(E[-1]) - float(Eo[-1])) * H2K) if E and Eo else "not formed")]
                for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                    dio = d56.read_run(M, os.path.join(do, "sp_%s_di" % lv), "di")
                    ep.append("%s, the dianion with the charges plus the shell, %s" % (lvn, "%+.4f kcal/mol" % ((edi[lv] - dio["E"]) * H2K + sh1 - sho) if lv in edi and dio["status"] == "measured" else "not formed (a single point is not measured)"))
                bes.append("Which is lower, this start's reactant less that one's (negative: this one is lower): " + "; ".join(ep) + ".")
            else:
                bes.append("%s has no committed last geometry, so the two are not set beside one another." % old)
            L.append(P(" ".join(bes), 3))
            line = lambda X: "the centroid moved %.3f A; rotation %.2f degrees; internal RMSD %.3f A; the atom that moved most %.3f A (%s); C0-C12 %.3f, O7-C8 %.3f, C4-C15 %.3f, C4-O23 %.3f A, the dihedral %+.1f degrees" % (
                against(X0s, X)[:3] + (against(X0s, X)[3][0], nm(against(X0s, X)[3][1]), geo(X)[1], geo(X)[0]) + opening(X) + (geo(X)[2],))
            cp = []
            for cn, cb, crel, said in (("F_R0", D1, D62, "at ORCA's default thresholds"), ("Ft_R0", DT, D62T, "relaxed on from F_R0's last geometry at TightOpt")):
                if cn == "Ft_R0" and not c["tight"]:
                    cp.append("Ft_R0 did not pass T1 (%s) and is not set beside" % c["word"])
                    continue
                if "%s/%s/job.xyz" % (crel, cn) not in tracked:
                    stop("%s/%s/job.xyz is not committed." % (crel, cn))
                cp.append("the control's %s (%s): %s" % (cn, said, line(a1.xyz_file(os.path.join(cb, cn, "job.xyz"))[1][:NSUB])))
            L.append(P("THE CONTROL FROM THE SAME START. At the 24 atoms both began from: C0-C12 %.3f, O7-C8 %.3f, C4-C15 %.3f, C4-O23 %.3f A, the dihedral %+.1f degrees. Without charges, %s. With the charges of %s, this reactant: %s. The control's own part is its opening in vacuo (the text, section 1, items 3 and 12); what a design does beyond it, from the same start, is the charges'." % (
                (g0[1], g0[0]) + opening(X0s) + (g0[2], "; ".join(cp), name, line(Xs))), 3))
        if not have:
            L.append(P("BESIDE, DECIDING NOTHING (%s, section 4, b): the same design from item 18's start, %s of round 2, has the word %s there. This step has no last geometry, so no structure is set beside another." % (NOTE, old, ro["status"]), 3))
        if E:
            L.append(P("its own energies through QMMM (with ORCA's MM term): first %s Eh, last %s Eh." % (E[0], E[-1]), 3))
        if rec:
            L.append(P("the job's own check of this step (it decides nothing here): %s%s." % (rec.get("status", "?"), (": " + rec["reason"]) if rec.get("reason") else ""), 3))
            for key, mine_v in (("xyz_sha256", sha(os.path.join(d, "job.xyz")) if have else None), ("cycles", str(cyc))):
                if key in rec and mine_v is not None and rec[key] != mine_v:
                    stop("%s: the in-job program recorded %s=%s and this reader finds %s." % (n, key, rec[key], mine_v))
        rows.append(dict(run=n, arm=arm, design=name, kind="reactant", status=word, cycles=cyc, E_Eh=E[-1] if E else "", note="; ".join(why)))
        if held:
            summary.append("%s %s%s." % (n, word, "" if "rms" not in facts else " (the 21 moving atoms %.3f A RMS from the control's)" % facts["rms"]))
        else:
            summary.append("%s %s%s; round 2's %s: %s." % (n, word, "" if "cs" not in facts else " (centroid %.3f A and %.2f degrees from its start, the frame's R)" % (facts["cs"], facts["an"]), old, ro["status"]))
        L.append("")

    L += ["=" * W, "WHAT THIS IS, AND WHAT IT IS NOT (the text's and NOTE 6's own words govern)", "=" * W, "",
          P("These three are reactants only, and they decide nothing in the text (NOTE 6, section 4, c): 2c is run for a design whose free reactant OF ROUND 2 passed section 4, from the ends the text names; a reactant of d62o is not an end of 2c's path and not an end of any B. Where the two starts end at different structures, or get different words, that is reported above as it was found; whether anything further is run from a reactant of d62o is Jessica's to say, by a dated note committed before it runs. No barrier, no lowering and no fraction left is formed here. In vacuo, one frame. By R62.13 nothing here is quoted as a result, and no design is kept or dropped on it."), "",
          P("NOTE 6, section 4: " + " ".join(summary) + " They decide nothing in the text. Not quoted as a result.")]
    with open(a.result, "w") as fh:
        fh.write("\n".join(L) + "\n")
    cols = ["run", "arm", "design", "kind", "status", "cycles", "E_Eh", "stability_last", "note"]
    with open(a.tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(str(r.get(k, "")) for k in cols) + "\n" for r in rows))
    print("\n".join(L))


if __name__ == "__main__":
    main()
