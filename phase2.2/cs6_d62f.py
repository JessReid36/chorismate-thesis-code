#!/usr/bin/env python3
"""cs6_d62f.py - reads ROUND 3, PART 2c, ITS FIRST PART, of STAGE 6, DIAGNOSTIC 62 (the folder d62f/): the free control's
chain brought to ORCA's TightOpt thresholds, and each design's two free ends, by STAGE6_DIAGNOSTIC62_20261130.txt
(section 3, 2c; section 4), its AMENDMENT 1 (A1.1, A1.2, A1.3 e, A1.5) and AMENDMENT 2 (A2.2, A2.4, A2.5), and
STAGE6_DIAGNOSTIC62_NOTE12_20261216.txt, whose section 5 says how it is read. It adds no reading of its own.

   python3 cs6_d62f.py --res <results repo> --code <code repo> --prereg <the text> --amend1 <AMENDMENT 1>
                       --amend2 <AMENDMENT 2> --note <NOTE 12> --result <file> --tsv <file>

THE FREE CONTROL AT TIGHTOPT, as cs6_d62t.py read the held one under A1.3 f:
   T1  each optimisation (Ft_ts, Ft_rirc, Ft_pirc) by section 4, (a) to (e), as round 1 read the control's structure of
       its kind; (c) is not asked of a TS. The thresholds ORCA printed must be TightOpt's. The routine is cs6_d62t.py's,
       line for line.
   T2  the counts by A1.1, in the free arm on ORCA's own printed list, every imaginary value, no tolerance: Ft_tsfreq
       exactly one (THE TS HOLDS, else NO TS); Ft_rircfreq none (A MINIMUM, else NOT A MINIMUM).
   T3  B(control, free) = E(Ft_ts) - E(Ft_rirc) at def2-SVPD and def2-TZVPD from the dianion single points on the last
       geometries; formed only where Ft_ts passed T1 and T2, Ft_rirc passed T1 and T2 and Ft_pirc passed T1. Beside it
       round 1's B at the default thresholds, formed anew, and round 1's R62.5, which stands (the IRC is not run again).
   T4  P7, beside and never in place of B: E(Ft_ts) - E(Ft_R0) and dR0 = E(Ft_R0) - E(Ft_rirc), with d62t's Ft_R0.
   T5  beside, deciding nothing: each new structure against the one of d62 it replaces.
EACH DESIGN'S TWO FREE ENDS, section 4, as cs6_d62o.py (round 2's lines) read a design's free reactant:
   (a) it ran and converged, with the thresholds ORCA printed being TightOpt's (A1.2)            NOT CONVERGED, NOT AT TIGHTOPT
   (b) its coordinates were complete: it moved in Cartesians                                        NOT AT REST
   (c) an end named rirc is a reactant and one named pirc a product by P5's distances               REACTED, NOT A PRODUCT
   (d) no sphere within 1.2 A of an atom, and no bond but C0-C12 and O7-C8 changed by more than 0.15 A against the
       free control's structure of the same kind at the same setting (Ft_rirc, Ft_pirc where each passed T1, else
       round 1's F_rirc, F_pirc, named)                                                             COLLAPSED, BROKEN
   (e) the legs at both levels against the run without charges at the same geometry: no flag of D56's four legs at
       that structure, and the detachment energy above zero with the monoanion's last analysis STABLE
                                                                                                    MOVED AND NOT TRUSTED
Printed whatever the word (the text: "THERE IS NO TEST OF PLACE"): the displacement of the centroid, the rotation and
the internal RMSD from its start; C0-C12, O7-C8 and the dihedral beside the control's; the nearest atom to a sphere;
the net force and torque on the 24 atoms; any item of ORCA's last table that reads NO (A2.4); the shell as the full
term and with ORCA's switch beside ORCA's own (MM) energy (A2.5); the split of the change from the control's
structure into the field's part and the substrate's own strain. Beside each reactant end, deciding nothing: that
design's free reactant of round 2 and of NOTE 6. Then, by the text, "if both pass, the band": which designs have both
ends PASSED is said; no band is formed or read here.
What cannot be formed is said in capitals and nothing is put in its place.

GATES (a gate that fails writes nothing): the text, the two amendments and the note by sha256; every program used
committed and unmodified; every input of d62f is what the committed cs6_d62f_prepare.py forms from the committed files,
and its in-job program is the code repository's cs6_d62_stage4.py; round 1's chains are committed with exactly one
result whose free arm reads R62.4 PASSED and R62.5 PASSED; the control at TightOpt (d62t) is committed with exactly one
result, from which Ft_R0's word is taken; round 2 and NOTE 6 are committed with exactly one result and their tables,
from which the word of each design's free reactant is taken; every output echoes the input beside it; every link is
byte for byte; each single-point folder holds the committed input, the 24 atoms of its optimisation's last geometry
and, where it carries charges, D56's charge file; no sphere moved; what this reader finds and counts equals what the
in-job program recorded. The in-job program's words decide nothing here.
Helpers are loaded from the committed cs6_d62a.py, cs6_d62b.py, cs6_d56.py and the programs they use. Needs numpy."""
import argparse, importlib.util, os, re, subprocess, sys, textwrap

PIN_PREREG = "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"
PIN_AMEND1 = "726fdcea9469236950bf7e1d85aeaf08f0bf3aa9ee68ab15b2cc9eccf3951684"
PIN_AMEND2 = "5e111fbce304f77e981acf9ca32a3c330e858c1e9d5e71c348706f22a7b786f0"
PIN_NOTE = "46fe3cd8898cb5c9a5ce67f2cf1e77e3cb2896d3c8e10722153e2ef5e1d67276"
S6REL = "phase2.2/cs_stage6"
DIR, D62, D62T, D62R, D62O = "d62f", "d62", "d62t", "d62r", "d62o"
PRE = "STAGE6_DIAGNOSTIC62_20261130.txt"
AMEND1 = "STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt"
AMEND2 = "STAGE6_DIAGNOSTIC62_AMENDMENT2_20261209.txt"
NOTE = "STAGE6_DIAGNOSTIC62_NOTE12_20261216.txt"
R2TSV, R6TSV = "d62r.tsv", "d62o.tsv"
USES = ("cs6_d62f.py", "cs6_d62f_prepare.py", "cs6_d62_stage4.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d62_prepare.py",
        "cs6_d40.py", "cs6_d33b.py", "cs6_d56.py", "cs6_d53.py", "cs6_audit.py", "wp4_analyse.py", "cs5_grid.py")
LJ_PRMS = "05_qmmm/13_bridge/complex_solvated.ORCAFF.prms"
NSUB = 24
BOHR = 0.529177210903
R_BRK_MAX, R_FRM_MIN = 1.80, 2.40     # A, P5's distances
INTEGRITY, COLLAPSE = 0.15, 1.2       # A (section 4, d; STAGE6_CRITERIA)
MOVE_TOL = 1e-6                       # A
SWITCH = (10.0, 12.0)                 # A: ORCA's force switching of the Lennard-Jones term (A2.5)
TIGHT = (("TolE", 1.0e-6), ("TolMAXG", 1.0e-4), ("TolRMSG", 3.0e-5), ("TolMAXD", 1.0e-3), ("TolRMSD", 6.0e-4))   # ORCA's TightOpt
BRK, FRM = (7, 8), (0, 12)
DIH = (7, 8, 17, 19)
REACT = "Ft_rirc"                     # the free control's reactant end at TightOpt
R1_B = (46.8715, 46.1757)             # kcal/mol: round 1's B(control, free) at the default thresholds, as A1.3 e quotes it
KIND = {"ts": "ts", "rirc": "reactant", "pirc": "product"}
ENDWORD = {"reactant": "reactant end", "product": "product end"}
W = 100
LOOK = """A LOOK, DISCLOSED. When this reader was written, on 16 December 2026, the nine jobs of d62f had just been
submitted (12:31), and Claude had seen of them only Jessica's printout of that submission: nine job numbers. No
output, no energy, no geometry and no frequency of d62f had been seen. The reader was tested in Claude's sandbox on
stand-ins: committed outputs of earlier rounds put in the new folder's place by the committed job scripts and the
committed in-job program. For the control these were round 1's free TS, product end and frequencies (their printed
thresholds rewritten to TightOpt's) and d62t's Ft_R0; for a design's reactant end, that design's free reactant of
round 2; for a design's product end, the same output with the 24 atoms of round 1's free product end put in as its
last geometry, which is no structure that was ever computed. So the stand-in result showed numbers that are committed
already, and for the product ends numbers that mean nothing. Beyond those it showed three things formed from committed
files: the shell at the six starts of the designs' ends (-1.3960, -1.7523, +11.9840, -3.4046, +34.7425 and -5.5454
kcal/mol for F_n03_rirc, F_n03_pirc, F_n06_rirc, F_n06_pirc, F_n10_rirc and F_n10_pirc; at round 2's free starts it
was -0.7776, +18.7560 and +53.6318); how far round 2's free reactants lie from the new reactant starts; and for the
control E(F_ts) less E(Ft_R0) of d62t, 46.8751 and 46.1771 kcal/mol, a difference of committed single points. Every
reading was fixed before, in the text, its amendments and NOTE 12."""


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
    for x in ("res", "code", "prereg", "amend1", "amend2", "note", "result", "tsv"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D, D1, DT, DR, DO = (os.path.join(S6, x) for x in (DIR, D62, D62T, D62R, D62O))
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
    for path, pin, name in ((a.prereg, PIN_PREREG, PRE), (a.amend1, PIN_AMEND1, AMEND1), (a.amend2, PIN_AMEND2, AMEND2), (a.note, PIN_NOTE, NOTE)):
        if not os.path.isfile(path) or sha(path) != pin:
            stop("the file given is not the committed %s." % name)
    try:
        import numpy as np
    except ImportError:
        stop("numpy is not installed; this reader needs it.")
    prep, prepf, d40, d33b, d56, r53, audit, w4, grid = (load(os.path.join(P2, f), n) for f, n in (
        ("cs6_d62_prepare.py", "prep"), ("cs6_d62f_prepare.py", "prepf"), ("cs6_d40.py", "d40"), ("cs6_d33b.py", "d33b"),
        ("cs6_d56.py", "d56"), ("cs6_d53.py", "r53"), ("cs6_audit.py", "audit"), ("wp4_analyse.py", "w4"), ("cs5_grid.py", "grid")))
    M = dict(d40=d40, d33b=d33b, r53=r53, audit=audit)
    H2K = d56.H2K
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL) for t in tracked if t)
    for f in (PRE, AMEND1, AMEND2, NOTE):
        if f not in tracked:
            stop("%s is not committed in the results repository." % f)

    # ---- gate: d62f's inputs
    try:
        F = prepf.build(S6)
    except (AssertionError, OSError) as e:
        stop("the committed cs6_d62f_prepare.py does not form d62f/ from the committed files: %s" % e)
    for p in sorted(F):
        if DIR + "/" + p not in tracked or rd(os.path.join(D, p)) != F[p]:
            stop("d62f/%s is not committed, or is not the file the committed prepare program forms from the committed files." % p)
    if a1.cmp_bytes(os.path.join(P2, prepf.STAGE4), os.path.join(D, prepf.STAGE4)) is False:
        stop("d62f/%s is not the in-job program of the code repository." % prepf.STAGE4)

    # ---- gate: round 1's free chain, committed, as read
    firsts = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_ROUND1B_RESULT_\d{8}\.txt$", t))
    if len(firsts) != 1 or D62 + "/HPC_MANIFEST.sha256" not in tracked:
        stop("round 1's chains are not committed in the results repository (their manifest and exactly one ROUND1B result).")
    r1 = rd(os.path.join(S6, firsts[0]))
    k = r1.find("THE CONTROL'S CHAIN, FREE ARM")
    k2 = r1.find("THE CONTROL'S CHAIN, HELD ARM", k) if k >= 0 else -1
    flat = " ".join((r1[k:k2 if k2 > k else r1.find("R62.9", k)] if k >= 0 else "").split())
    ts_word = re.search(r"R62\.4: (PASSED|NO TS)", flat)
    p5_word = re.search(r"R62\.5: (PASSED|NO PATH)", flat)
    if not ts_word or not p5_word or (ts_word.group(1), p5_word.group(1)) != ("PASSED", "PASSED") or "P5 PASSED" not in flat:
        stop("the free arm of %s does not read R62.4 PASSED and R62.5 PASSED with P5 passed, which NOTE 12 was written on." % firsts[0])

    # ---- gate: the control at TightOpt (d62t) has been read, and what it read of the free reactant
    seconds = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_AMENDMENT1_CONTROL_RESULT_\d{8}\.txt$", t))
    if len(seconds) != 1 or D62T + "/HPC_MANIFEST.sha256" not in tracked:
        stop("the control at TightOpt (d62t) is not committed with exactly one result.")
    m = re.search(r"T1: Ht_ts (.+?), Ht_pirc (.+?), Ht_R0 (.+?), Ft_R0 (.+?)\. T2:", " ".join(rd(os.path.join(S6, seconds[0])).split()))
    if not m:
        stop("%s cannot be read for T1's word on Ft_R0." % seconds[0])
    r0_word = m.group(4)
    for f in ("job.out", "job.xyz"):
        if "%s/Ft_R0/%s" % (D62T, f) not in tracked:
            stop("%s/Ft_R0/%s is not committed." % (D62T, f))

    # ---- gate: round 2 and NOTE 6 have been read, and what they read of each design's free reactant
    designs = [(tag, name) for tag, name in prepf.DESIGNS]
    name_of = dict(designs)
    before = {}
    for label, pat, folder, tsv, step in (("round 2", r"^STAGE6_DIAGNOSTIC62_ROUND2_RESULT_\d{8}\.txt$", D62R, R2TSV, "F_%s_R0"),
                                          ("NOTE 6", r"^STAGE6_DIAGNOSTIC62_NOTE6_RESULT_\d{8}\.txt$", D62O, R6TSV, "Fo_%s_R0")):
        got = sorted(t for t in tracked if re.match(pat, t))
        if len(got) != 1 or folder + "/HPC_MANIFEST.sha256" not in tracked or tsv not in tracked:
            stop("%s (%s) is not committed with exactly one result and its table." % (label, folder))
        tl = [l.split("\t") for l in rd(os.path.join(S6, tsv)).split("\n") if l]
        tb = dict((r["run"], r) for r in (dict(zip(tl[0], row)) for row in tl[1:]) if r.get("kind") == "reactant")
        for tag, name in designs:
            if step % tag not in tb or not tb[step % tag].get("status"):
                stop("%s does not hold %s's word on %s." % (tsv, label, step % tag))
            before[(label, tag)] = dict(step=step % tag, folder=folder, word=tb[step % tag]["status"], result=got[0])

    # ---- gate: echoes, links, the single-point folders, the spheres
    ST = [dict(zip(("step", "arm", "kind", "src", "sp", "job", "tag"), l.split("\t"))) for l in F["STEPS.tsv"].split("\n")[1:] if l]
    if any(s["arm"] != "free" for s in ST):
        stop("a step of d62f is not in the free arm.")
    sps = list(prepf.CTL_SPS)
    forms = (("sv_di", "di", "q_sv_di"), ("sv_mo", "mo", "q_sv_mo"), ("sv_ctl", "ctl", "sv_ctl"), ("tz_di", "di", "q_tz_di"), ("tz_mo", "mo", "q_tz_mo"), ("tz_ctl", "ctl", "tz_ctl"))
    j = lambda s, f: os.path.join(D, s, f)
    has = lambda s: os.path.isfile(j(s, "job.out"))
    text = {s["step"]: (rd(j(s["step"], "job.out")) if has(s["step"]) else None) for s in ST}

    def same(p, q, what):
        if not os.path.isfile(p) or not os.path.isfile(q) or a1.cmp_bytes(p, q) is False:
            stop("a link: %s." % what)

    for s in ST:
        n, tag = s["step"], s["tag"]
        if a1.echo_ok(os.path.join(D, n)) is False:
            stop("%s/job.out does not echo the committed job.inp beside it." % n)
        if s["kind"] == "freq":
            if has(n):
                same(j(n, "start.xyz"), j(s["src"], "job.xyz"), "%s/start.xyz is not %s/job.xyz" % (n, s["src"]))
            continue
        for form, kind, tmpl in ([(q, "ctl", q) for q in sps] if tag == "-" else forms):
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
            if kind != "ctl" and (not os.path.isfile(pcp) or rd(pcp) != F["charges/%s.pc" % tag]):
                stop("%s/sp_%s/pc.pc is not D56's committed charge file of %s." % (n, form, name_of[tag]))
            if kind == "ctl" and os.path.exists(pcp):
                stop("%s/sp_%s holds a charge file; it is a run without charges." % (n, form))
            if a1.echo_ok(d) is False:
                stop("%s/sp_%s/job.out does not echo its job.inp." % (n, form))
        if has(n) and os.path.isfile(j(n, "job.xyz")):
            _, X1, _ = a1.xyz_file(j(n, "job.xyz"))
            _, X0, _ = a1.xyz_file(j(n, "start.xyz"))
            if len(X1) != len(X0):
                stop("%s/job.xyz does not hold the atoms of its start." % n)
            if len(X0) > NSUB and max(dist(X1[i], X0[i]) for i in range(NSUB, len(X0))) > MOVE_TOL:
                stop("%s: a sphere is not where it started (limit 1e-6 A)." % n)

    # ---- readings
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    rows, summary = [], []
    frame = {k: a1.xyz_file(os.path.join(S6, "frame_42436", f))[1] for k, f in (("reactant", "reactant_qm.xyz"), ("ts", "transition_state_qm.xyz"), ("product", "product_qm.xyz"))}
    els = a1.xyz_file(os.path.join(S6, "frame_42436", "reactant_qm.xyz"))[0]
    if [x[0] for x in els] != [x[0] for x in w4.NAMES]:
        stop("the frame's atoms are not in wp4_analyse.py's order.")
    el = els
    nm = lambda i: el[i][0] + str(i)
    bonds = [bd for bd in w4.BONDS if tuple(sorted(bd)) not in (tuple(sorted(BRK)), tuple(sorted(FRM)))]
    eps, rmin = grid.load_lj(os.path.join(a.res, LJ_PRMS))
    shell = lambda Q, X: float(grid.lj_energy(np.array(Q), np.array(X), eps, rmin).sum())      # kcal/mol, the full term
    T4 = (audit.D_LW, audit.R_DIP, audit.GAP_ABS, audit.R_GAP)

    def shell_switched(Q, X):
        """the same term with ORCA's force switching between 10 and 12 A (A2.5)"""
        ron, roff = SWITCH
        Rij = 0.5 * (2 * grid.SPHERE_RSTAR + rmin)
        eij = np.sqrt(grid.SPHERE_EPS * eps)
        e = 0.0
        for q in Q:
            for kk in range(NSUB):
                r = dist(q, X[kk])
                Aa, Bc = eij[kk] * Rij[kk] ** 12, 2.0 * eij[kk] * Rij[kk] ** 6
                if r <= ron:
                    e += Aa * (r ** -12 - (ron * roff) ** -6) - Bc * (r ** -6 - (ron * roff) ** -3)
                elif r < roff:
                    e += Aa * roff ** 6 / (roff ** 6 - ron ** 6) * (r ** -6 - roff ** -6) ** 2 - Bc * roff ** 3 / (roff ** 3 - ron ** 3) * (r ** -3 - roff ** -3) ** 2
        return float(e)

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
            out_l.append(P("printed whatever the word, from its start, which is the last geometry of the structure it replaces (T5): the atom that moved most moved %.4f A (%s); the centroid moved %.4f A; rotation %.2f degrees; internal RMSD %.4f A; C0-C12 %.3f A (start %.3f); O7-C8 %.3f A (start %.3f); the dihedral O7-C8-C17-O19 %+.1f degrees (start %+.1f)." % (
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
        """a free frequency step by A1.1: every imaginary value of ORCA's own printed list"""
        p = os.path.join(base, s, "job.out")
        t = rd(p) if os.path.isfile(p) else None
        if t is None:
            return dict(ok=False, why="NOT RUN: no output")
        if "ORCA TERMINATED NORMALLY" not in t:
            return dict(ok=False, why="ORCA did not end normally")
        own = b.orca_list(t)
        if not own:
            return dict(ok=False, why="ORCA printed no list of frequencies")
        return dict(ok=True, n=len([v for v in own if v != 0.0]), zeros=len([v for v in own if v == 0.0]), imag=sorted(float(v) for v in own if v < 0),
                    lowest_real=min([float(v) for v in own if v > 0] or [0.0]), central=bool(re.search(r"^Central differences\s+\.\.\.\s+used", t, re.M)),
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
        rows.append(dict(run=s, arm="free", kind="frequencies", status="counted" if c["ok"] else c["why"], counted_imaginary=" ".join("%.2f" % v for v in c.get("imag", [])) or ("none" if c["ok"] else "")))
        if not c["ok"]:
            return ["   the count is not made: %s." % c["why"]], False
        return [P("counted on ORCA's own printed list for this free run (A1.1), every imaginary value, no tolerance: %d values that are not zero and %d zeros. Imaginary values: %s. The lowest real value %.2f cm-1." % (
            c["n"], c["zeros"], " ".join("%.2f" % v for v in c["imag"]) or "none", c["lowest_real"]), 3),
                P("central differences %s; displacements %s (the text: 144)." % ("used" if c["central"] else "NOT said to be used", c["nd"]), 3)], len(c["imag"]) == want

    def versus(new, f, old, opts):
        """T5: the new structure's dianion less the old one's, on the last geometries"""
        if "E_sv" in f and "E_tz" in f and measured(opts):
            return P("against d62/%s, which it replaces (T5, it decides nothing): its dianion less %s's, on the last geometries: %+.4f kcal/mol at def2-SVPD, %+.4f at def2-TZVPD.%s" % (
                old, old, (f["E_sv"] - opts["sv_di"]["E"]) * H2K, (f["E_tz"] - opts["tz_di"]["E"]) * H2K,
                "" if f.get("E_first") is None or old_last.get(old) is None else " Its first energy less %s's last, the same geometry: %+.1e Eh." % (old, f["E_first"] - old_last[old])), 3)
        return P("against d62/%s (T5): not formed, a dianion single point is not measured." % old, 3)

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

    COPT = [s for s in ST if s["tag"] == "-" and s["kind"] != "freq"]
    OLD = dict((x[0], x[5]) for x in prepf.CONTROL)
    old_last = {}
    for s in COPT:
        mm = re.findall(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", rd(os.path.join(D1, OLD[s["step"]], "job.out")), re.M)
        old_last[OLD[s["step"]]] = float(mm[-1]) if mm else None
    old_pts = {OLD[s["step"]]: points(D1, OLD[s["step"]]) for s in COPT}
    react_pts = points(D, REACT)
    r0_pts = points(DT, "Ft_R0")

    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - ROUND 3, PART 2c, FIRST PART - RESULT",
         "The free control's chain at ORCA's TightOpt thresholds, and each design's two free ends", "=" * W, "",
         P("Read by cs6_d62f.py under %s (section 3, 2c; section 4), %s (A1.1, A1.2, A1.3 e, A1.5), %s (A2.2, A2.4, A2.5) and %s (section 5), which was committed with the inputs of d62f before any job was submitted." % (PRE, AMEND1, AMEND2, NOTE)),
         "   results repository at %s" % head[:12]]
    for f in ("cs6_d62f.py", "cs6_d62f_prepare.py", "cs6_d62_stage4.py", "cs6_d62b.py", "cs6_d62a.py", "cs6_d56.py"):
        L.append("   %-22s sha256 %s" % (f, sha(os.path.join(P2, f))))
    L += ["", P("THE GATES, as they held: the text, the two amendments and NOTE 12 are the committed ones; the thirteen programs this reader uses are the committed ones; every input of d62f is the file the committed cs6_d62f_prepare.py forms from the committed files, and its in-job program is the code repository's; %s is committed and its free arm reads R62.4 PASSED and R62.5 PASSED with P5 passed; %s is committed and reads Ft_R0 as %s; round 2 (%s) and NOTE 6 (%s) are committed with their tables; every output echoes the input beside it; every link is byte for byte; each single-point folder holds the committed input, the 24 atoms of its optimisation's last geometry and, where it carries charges, D56's charge file; no sphere moved; what this reader finds and counts is what the in-job program recorded." % (
        firsts[0], seconds[0], r0_word, before[("round 2", designs[0][0])]["result"], before[("NOTE 6", designs[0][0])]["result"])), "",
        P("HOW THE TEXT IS READ HERE, as NOTE 12, section 5, has it and no further. The control is read as cs6_d62t.py read the held control under A1.3 f, with that reader's routine for a structure, line for line: section 4 (d) compares the control's bonds with the frame-42436 structure of the same kind, and section 4 (e) asks the control's electron binding, as round 1 read them. In the free arm A1.1 counts on ORCA's own printed list. A design's end is read as cs6_d62o.py read a design's free reactant, which are round 2's lines, with the kind of the end put into (c) and the control's structure of that kind into (d). ONE WAY IS CLAUDE'S, where the text leaves it open, named so that a reader can undo it: the legs of section 4 (e) are read on each end by itself, as part 2b read a product end, because an end of 2c has no TS beside it until a band has run."), "",
        P("THE IRC IS NOT RUN AGAIN (NOTE 12, section 4 b): P5 stands as round 1 read it from F_ts. How far Ft_ts lies from F_ts is printed below."), "",
        P(LOOK), ""]

    # ================= the free control at TightOpt
    res = {}
    for s in COPT:
        n, kind, old = s["step"], KIND[s["step"].rsplit("_", 1)[1]], OLD[s["step"]]
        L += ["=" * W, "%s  (free arm; the control's %s; it replaces d62/%s)" % (n, {"ts": "TS", "product": "product end", "reactant": "reactant end"}[kind], old), "=" * W, ""]
        pts = points(D, n, "free")
        L.append("   T1, section 4 on %s:" % n)
        word, ls, f = structure(n, "free", kind, pts, partner=react_pts if kind == "ts" else None)
        L += ls
        if text[n] is not None:
            L.append(versus(n, f, old, old_pts[old]))
        res[n] = dict(word=word, facts=f, pts=pts, kind=kind)
        fq = {"Ft_ts": "Ft_tsfreq", "Ft_rirc": "Ft_rircfreq"}.get(n)
        if fq:
            c = count(D, fq)
            against_record(fq, c)
            want = 1 if kind == "ts" else 0
            L.append("   T2, its frequencies (%s):" % fq)
            ls, ok = said(fq, c, want)
            L += ls
            res[n].update(c=c, counted=c["ok"], count_ok=ok)
            co = count(D1, OLD[fq])
            if c["ok"] and co["ok"]:
                L.append(P("beside it (it decides nothing): the imaginary values of d62/%s, at d62/%s, counted the same way: %s." % (OLD[fq], old, " ".join("%.2f" % v for v in co["imag"]) or "none"), 3))
            if kind == "ts":
                res[n]["holds"] = word == "PASSED" and ok
                L.append(P("T1 and T2 on %s: %s" % (n, "THE TS HOLDS" if res[n]["holds"] else "NO TS (T1: %s; T2: %s)" % (
                    word, "exactly one imaginary value" if ok else ("%d imaginary values, not one" % len(c["imag"])) if c["ok"] else "not counted")), 3))
            else:
                res[n]["minimum"] = ok
                L.append(P("T2 on %s: %s" % (n, "A MINIMUM" if ok else ("NOT A MINIMUM (%d imaginary value(s))" % len(c["imag"])) if c["ok"] else "NOT COUNTED"), 3))
        L.append("")
    ts, ri, pi = res["Ft_ts"], res["Ft_rirc"], res["Ft_pirc"]

    # ---- T3, the free barrier at the one setting
    L += ["=" * W, "T3  THE FREE CONTROL'S BARRIER WITH EVERY STRUCTURE AT TIGHTOPT", "=" * W, ""]
    if measured(old_pts["F_ts"]) and measured(old_pts["F_rirc"]):
        b0 = [(old_pts["F_ts"][q + "_di"]["E"] - old_pts["F_rirc"][q + "_di"]["E"]) * H2K for q in ("sv", "tz")]
        L.append(P("Beside what follows, formed anew from committed outputs: E(F_ts) - E(F_rirc), both at the default thresholds: %.4f kcal/mol at def2-SVPD and %.4f at def2-TZVPD (A1.3 e quotes round 1's result: %.4f and %.4f%s)." % (
            b0[0], b0[1], R1_B[0], R1_B[1], "" if all(abs(x - y) < 6e-5 for x, y in zip(b0, R1_B)) else "; THEY DIFFER, which is not understood"), 3))
    ri_word = "A MINIMUM" if ri.get("minimum") else ("NOT A MINIMUM" if ri.get("counted") else "NOT COUNTED")
    why_not = [y for y in ("Ft_ts does not hold (T1, T2)" if not ts.get("holds") else "",
                           "Ft_rirc did not pass T1 (%s)" % ri["word"] if ri["word"] != "PASSED" else "",
                           "Ft_rirc is %s by T2" % ri_word if ri["word"] == "PASSED" and not ri.get("minimum") else "",
                           "Ft_pirc did not pass T1 (%s)" % pi["word"] if pi["word"] != "PASSED" else "",
                           "a dianion single point of Ft_ts is not measured" if ts.get("holds") and not measured(ts["pts"]) else "",
                           "a dianion single point of Ft_rirc is not measured" if ri["word"] == "PASSED" and not measured(ri["pts"]) else "") if y]
    Bv = None
    if why_not:
        L.append(P("NO B(control, free) AT TIGHTOPT: %s. Round 1's reading stands as committed. By NOTE 12, section 5, a dated note settles what follows before a band is read against the control; A1.4's remedy is not applied here." % "; ".join(why_not), 3))
    else:
        Bv = {q: (ts["pts"][q + "_di"]["E"] - ri["pts"][q + "_di"]["E"]) * H2K for q in ("sv", "tz")}
        L.append(P("B(control, free) = E(Ft_ts) - E(Ft_rirc), from the dianion single points on the last geometries: %.4f kcal/mol at def2-SVPD and %.4f kcal/mol at def2-TZVPD." % (Bv["sv"], Bv["tz"]), 3))
        L.append(P("The path is round 1's: the IRC was run from F_ts and was not run again from Ft_ts (NOTE 12, section 4 b). Round 1's reading stands as committed: R62.4 PASSED, R62.5 PASSED. The control carries no charges and is in vacuo, with nothing held.", 3))
    L.append("")

    # ---- T4, P7
    L += ["=" * W, "T4  P7, BESIDE AND NEVER IN PLACE OF B", "=" * W, ""]
    if measured(r0_pts) and measured(ri["pts"]) and measured(ts["pts"]):
        L.append(P("R0 is d62t's Ft_R0 (T1 there: %s; no frequencies were run at it). dR0 = E(Ft_R0) - E(Ft_rirc): %+.4f kcal/mol at def2-SVPD, %+.4f at def2-TZVPD. E(Ft_ts) - E(Ft_R0): %.4f and %.4f kcal/mol%s. Ft_rirc: T1 %s, T2 %s." % (
            r0_word, (r0_pts["sv_di"]["E"] - ri["pts"]["sv_di"]["E"]) * H2K, (r0_pts["tz_di"]["E"] - ri["pts"]["tz_di"]["E"]) * H2K,
            (ts["pts"]["sv_di"]["E"] - r0_pts["sv_di"]["E"]) * H2K, (ts["pts"]["tz_di"]["E"] - r0_pts["tz_di"]["E"]) * H2K,
            "" if ts.get("holds") else " (Ft_ts does not hold, so this is a difference of energies and no more)", ri["word"], ri_word), 3))
    else:
        L.append(P("P7 is not formed: a dianion single point of Ft_R0, of Ft_ts or of Ft_rirc is not measured. Ft_R0: T1 %s. Ft_rirc: T1 %s, T2 %s." % (r0_word, ri["word"], ri_word), 3))
    L.append("")

    def moved(n):
        f = res[n]["facts"]
        return "not read" if "far" not in f else "%.4f A (%s), internal RMSD %.4f A" % (f["far"][0], nm(f["far"][1]), f["rmsd"])

    summary.append("THE FREE CONTROL AT TIGHTOPT. T1: Ft_ts %s, Ft_rirc %s, Ft_pirc %s." % (ts["word"], ri["word"], pi["word"]))
    summary.append("T2: Ft_tsfreq %s, so %s; Ft_rircfreq %s, so Ft_rirc is %s." % (
        ("%d imaginary value(s)%s" % (len(ts["c"]["imag"]), (" (" + " ".join("%.2f" % v for v in ts["c"]["imag"]) + " cm-1)") if ts["c"]["imag"] else "")) if ts.get("counted") else "not counted",
        "THE TS HOLDS" if ts.get("holds") else "NO TS",
        ("%d imaginary value(s)" % len(ri["c"]["imag"])) if ri.get("counted") else "not counted", ri_word))
    summary.append("Ft_ts against F_ts: the atom that moved most %s." % moved("Ft_ts"))
    summary.append(("T3: B(control, free) with every structure at TightOpt = %.4f kcal/mol at def2-SVPD and %.4f at def2-TZVPD (round 1, at the default thresholds: %.4f and %.4f)." % (Bv["sv"], Bv["tz"], R1_B[0], R1_B[1])) if Bv else "T3: no B(control, free) at TightOpt; round 1's reading stands.")

    # ================= each design's two free ends
    ctl, ctl_E = {}, {}
    for kind, tight, old in (("reactant", "Ft_rirc", "F_rirc"), ("product", "Ft_pirc", "F_pirc")):
        use = tight if res[tight]["word"] == "PASSED" else old
        base = D if use == tight else D1
        if "%s/%s/job.xyz" % (D62, old) not in tracked:
            stop("%s/%s/job.xyz is not committed." % (D62, old))
        ctl[kind] = dict(step=use, base=base, tight=use == tight, word=res[tight]["word"], old=old, X=a1.xyz_file(os.path.join(base, use, "job.xyz"))[1][:NSUB])
        ctl_E[kind] = {lv: plain(os.path.join(base, use, "sp_%s_di" % lv), 118) for lv in ("sv", "tz")}
    L += ["=" * W, "EACH DESIGN'S TWO FREE ENDS", "=" * W, "",
          P("THE CONTROL'S STRUCTURE AN END IS SET BESIDE (section 4 d; A1.5's \"the one at the same setting\"): " + "; ".join(
              "a %s: %s/%s%s" % (ENDWORD[kd], DIR if ctl[kd]["tight"] else D62, ctl[kd]["step"], "" if ctl[kd]["tight"] else " OF ROUND 1, AT THE DEFAULT THRESHOLDS, because %s did not pass T1 (%s)" % (
                  {"reactant": "Ft_rirc", "product": "Ft_pirc"}[kd], ctl[kd]["word"])) for kd in ("reactant", "product")) + "."), ""]
    ends = {}
    for s in ST:
        if s["tag"] == "-":
            continue
        n, arm, tag = s["step"], s["arm"], s["tag"]
        kind = KIND[n.rsplit("_", 1)[1]]
        held, name, c = False, name_of[tag], ctl[kind]
        d, t = os.path.join(D, n), text[n]
        pc = prep.read_pc(F["charges/%s.pc" % tag])
        Q = [p for q, p in pc]
        L += ["-" * W, "%s  (%s, %d charges, free arm; its %s, begun from d62/%s with the spheres round it)" % (n, name, len(pc), ENDWORD[kind], c["old"]), "-" * W, ""]
        ends[(tag, kind)] = "NOT RUN"
        if t is None:
            L += ["   NOT RUN: no output.", ""]
            rows.append(dict(run=n, arm=arm, design=name, kind=kind, status="NOT RUN"))
            summary.append("%s NOT RUN." % n)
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
        lc = last_convergence(t)
        L.append(P("Items of ORCA's last table that read NO (A2.4): %s." % ("; ".join("%s %.2e (tolerance %.2e)" % (key, v[0], v[1]) for key, v in lc.items() if v[2] != "YES") or ("none" if lc else "the table is not printed")), 3))
        facts = {}
        if have:
            _, X1, _ = a1.xyz_file(os.path.join(d, "job.xyz"))
            _, X0, _ = a1.xyz_file(os.path.join(d, "start.xyz"))
            Xs, X0s, XC = X1[:NSUB], X0[:NSUB], c["X"]
            br, fo, dh = geo(Xs)
            k5 = "reactant" if br <= R_BRK_MAX and fo >= R_FRM_MIN else "product" if fo <= R_BRK_MAX and br >= R_FRM_MIN else "neither"
            if word is None and k5 != kind:
                word = "REACTED" if kind == "reactant" else "NOT A PRODUCT"
            L.append(P("(c) it is a %s by P5's distances: O7-C8 %.3f A, C0-C12 %.3f A (%s): %s." % (
                kind, br, fo, "at most 1.80 and at least 2.40" if kind == "reactant" else "at least 2.40 and at most 1.80", "yes" if k5 == kind else "NO"), 3))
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
        ends[(tag, kind)] = word
        L.append(P("SECTION 4, WORD: %s%s" % (word, (" (" + "; ".join(why) + ")") if why else ""), 3))
        if have:
            Xs, X0s, XC = facts["X"], facts["X0"], c["X"]
            cs, an_s, rm_s, far_s = against(X0s, Xs)
            L.append(P("printed whatever the word. From its start: the centroid moved %.3f A; rotation %.2f degrees; internal RMSD %.3f A; the atom that moved most moved %.3f A (%s)." % (cs, an_s, rm_s, far_s[0], nm(far_s[1])), 3))
            g0, gc = geo(X0s), geo(XC)
            L.append(P("C0-C12 %.3f A (its start %.3f; the control's %s %.3f). O7-C8 %.3f A (%.3f; %.3f). The dihedral O7-C8-C17-O19 %+.1f degrees (%+.1f; %+.1f)." % (
                facts["fo"], g0[1], c["step"], gc[1], facts["br"], g0[0], gc[0], facts["dh"], g0[2], gc[2]), 3))
            L.append(P("the nearest atom to a sphere: %.3f A (%s; charge %+.2f e); at its start %.3f A (%s; %+.2f e)." % (facts["near1"] + facts["near0"]), 3))
            _, _, rm_c, _ = against(XC, Xs)
            facts.update(cs=cs, an=an_s)
            L.append(P("against the control's %s: internal RMSD %.3f A. Places are not compared in the free arm (the text, section 4)." % (c["step"], rm_c), 3))
            eg = engrad_file(os.path.join(d, "job.engrad"))
            if eg is not None and len(eg[0]) >= NSUB and max(dist(eg[1][i], Xs[i]) for i in range(NSUB)) < 1e-5:
                G = eg[0][:NSUB]
                idx = list(range(NSUB))
                nf, nt = a1.net(Xs, G, idx, [e[0] for e in els])
                L.append(P("ORCA's last gradient (job.engrad%s) on the 24 atoms: net force %.3f kcal/mol/A, net torque about their centre of mass %.3f kcal/mol, largest Cartesian component %.2e Eh/bohr. Beside them the committed cases of section 4 (b): at rest 0.005 to 0.217 kcal/mol/A; not at rest 13.056, 14.391 and 72.959." % (
                    "" if len(eg[0]) == NSUB else "; it holds %d atoms, the 24 and the sphere(s) in ORCA's optimiser" % len(eg[0]), nf, nt, max(abs(x) for i in idx for x in G[i])), 3))
            else:
                L.append(P("ORCA's last gradient: job.engrad is not there, or its first 24 atoms are not the last geometry's; the net force and the torque are not formed for this structure.", 3))
            sh1, sw1 = shell(Q, Xs), shell_switched(Q, Xs)
            L.append(P("the shell at its last geometry (the Lennard-Jones energy of the spheres with the 24 atoms): %+.4f kcal/mol as the full term, which the energies below carry (A2.5); %+.4f with ORCA's switch between 10 and 12 A; ORCA's own last (MM) energy %s, which also holds what does not change between structures of one design. At its start the full term is %+.4f." % (
                sh1, sw1, "%+.4f kcal/mol" % (float(MM[-1]) * H2K) if MM else "not read", shell(Q, X0s)), 3))
            parts = []
            for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                ce = ctl_E[kind][lv]
                if lv in en and ce["status"] == "measured":
                    field = (en[lv][0] - en[lv][1]) * H2K + sh1
                    strain = (en[lv][1] - ce["E"]) * H2K
                    parts.append("%s: the field's part %+.4f kcal/mol (the energy with the charges and the shell less the energy without them, at this geometry), the substrate's own strain %+.4f (the energy without charges here less the control's at %s), together %+.4f" % (lvn, field, strain, c["step"], field + strain))
                else:
                    parts.append("%s: not formed (a single point is not measured)" % lvn)
            L.append(P("the change from the control's %s, split (the text, section 2; it decides nothing): " % ENDWORD[kind] + "; ".join(parts) + ".", 3))
            if kind == "reactant":
                for label in ("round 2", "NOTE 6"):
                    o = before[(label, tag)]
                    do = os.path.join(S6, o["folder"], o["step"])
                    bes = ["BESIDE, DECIDING NOTHING (NOTE 12, section 5). THE SAME DESIGN'S FREE REACTANT OF %s, %s/%s: its word there is %s." % (label.upper(), o["folder"], o["step"], o["word"])]
                    if "%s/%s/job.xyz" % (o["folder"], o["step"]) in tracked:
                        _, Xo, _ = a1.xyz_file(os.path.join(do, "job.xyz"))
                        if len(Xo) != len(X1) or max(dist(Xo[i], X1[i]) for i in range(NSUB, len(X1))) > MOVE_TOL:
                            stop("%s and %s do not hold their spheres at the same places." % (n, o["step"]))
                        Xo = Xo[:NSUB]
                        dd = [dist(Xs[i], Xo[i]) for i in range(NSUB)]
                        big = max(zip(dd, range(NSUB)))
                        _, rm_o = w4.superpose([list(p) for p in Xo], [list(p) for p in Xs])
                        bes.append("As they lie (the spheres stand at the same places in both), the two last geometries differ by %.3f A (RMS over the 24 atoms) and by %.3f A at most (%s); after the best superposition the internal RMSD is %.3f A." % (
                            (sum(x * x for x in dd) / NSUB) ** 0.5, big[0], nm(big[1]), rm_o))
                        sho, ep = shell(Q, Xo), []
                        for lv, lvn in (("sv", "def2-SVPD"), ("tz", "def2-TZVPD")):
                            dio = d56.read_run(M, os.path.join(do, "sp_%s_di" % lv), "di")
                            ep.append("%s %s" % (lvn, "%+.4f kcal/mol" % ((edi[lv] - dio["E"]) * H2K + sh1 - sho) if lv in edi and dio["status"] == "measured" else "not formed (a single point is not measured)"))
                        bes.append("This end less that reactant, the dianion with the charges plus the shell (negative: this one is lower): " + "; ".join(ep) + ".")
                    else:
                        bes.append("It has no committed last geometry, so the two are not set beside one another.")
                    L.append(P(" ".join(bes), 3))
        if E:
            L.append(P("its own energies through QMMM (with ORCA's MM term): first %s Eh, last %s Eh." % (E[0], E[-1]), 3))
        if rec:
            L.append(P("the job's own check of this step (it decides nothing here): %s%s." % (rec.get("status", "?"), (": " + rec["reason"]) if rec.get("reason") else ""), 3))
            for key, mine_v in (("xyz_sha256", sha(os.path.join(d, "job.xyz")) if have else None), ("cycles", str(cyc))):
                if key in rec and mine_v is not None and rec[key] != mine_v:
                    stop("%s: the in-job program recorded %s=%s and this reader finds %s." % (n, key, rec[key], mine_v))
        rows.append(dict(run=n, arm=arm, design=name, kind=kind, status=word, cycles=cyc, E_Eh=E[-1] if E else "", note="; ".join(why)))
        summary.append("%s %s%s." % (n, word, "" if "cs" not in facts else " (centroid %.3f A and %.2f degrees from its start)" % (facts["cs"], facts["an"])))
        L.append("")

    # ---- which designs have both ends
    L += ["=" * W, "THE TEXT'S \"if both pass, the band\"", "=" * W, ""]
    both = []
    for tag, name in designs:
        wr, wp = ends.get((tag, "reactant"), "NOT RUN"), ends.get((tag, "product"), "NOT RUN")
        ok = wr == "PASSED" and wp == "PASSED"
        both.append("%s: its reactant end %s, its product end %s: %s" % (name, wr, wp, "BOTH ENDS PASSED" if ok else "NOT BOTH"))
        rows.append(dict(run="ends_%s" % tag, arm="free", design=name, kind="both ends", status="BOTH ENDS PASSED" if ok else "NOT BOTH"))
    L.append(P("; ".join(both) + ". A band's input and its first-job check are formed for a design whose two ends passed, after this result is committed and before a band runs; the first band goes alone (the text, section 3; NOTE 12, section 6). No band is formed or read here.", 3))
    summary.append("THE DESIGNS' ENDS. " + "; ".join(both) + ".")
    L += ["", "=" * W, "WHAT THIS IS NOT (the text's and NOTE 12's own words govern)", "=" * W, "",
          P("An end is not a barrier and not a lowering. In vacuo, one frame, nothing held: the free arm, which the text has as the less favourable to a design. No committed reading is changed. By R62.13 nothing here is quoted as a result on a design, and no design is kept or dropped."), "",
          P(" ".join(summary))]
    with open(a.result, "w") as fh:
        fh.write("\n".join(L) + "\n")
    cols = ["run", "arm", "design", "kind", "status", "cycles", "E_Eh", "stability_last", "counted_imaginary", "note"]
    with open(a.tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(str(r.get(k, "")) for k in cols) + "\n" for r in rows))
    print("\n".join(L))


if __name__ == "__main__":
    main()
