#!/usr/bin/env python3
"""cs6_d62q.py - THE READER OF ONE BAND of d62q (STAGE 6, DIAGNOSTIC 62, round 3, part 2c, the bands; second set of
inputs, STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt). It is written and committed before any band is collected, and before
any energy of a geometry of a band has been read (STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt, section 5: "The reader of the
bands is written and committed before any band is collected, as every reader has been."). It reads one band at a time,
as that band's job has left it. It changes nothing and decides nothing but its own words.

   python3 cs6_d62q.py --s6 <results repository>/phase2.2/cs_stage6 --band 03|06|10 --result <file> --tsv <file>

WHAT IT READS, AND FROM WHICH OF ORCA'S FILES (found on a committed band of this record before this was written; no
output of d62q was seen for it). Phase 1's committed band 05_qmmm/22_c5_nebci/frame_20000 (ORCA 6.0.1, converged in its
round 23) shows how ORCA 6.0.1 writes a band's files, checked by Claude on 25 December 2026 on its committed files:
  - job.interp holds every round, the converging one too: for each, the ten geometries' distance along the path and
    energy less the reactant end's, to eight decimals of a hartree. job.final.interp repeats the last.
  - job.NEB.log stops one round before the converging round.
  - job_MEP_trj.xyz, the path, is written after each round's step: it holds the geometry the step led to, and in its
    comment lines the energies of the round before that step. On that band its climbing image is the geometry of
    job_NEB-CI_converged.xyz within 1.0e-6 A while its energy labels are round 22's.
SO: energies are taken from job.interp (the last whole round in it), never from the labels of a path file. Geometries
are taken from job_MEP_trj.xyz. Which round the labels belong to, and whether the climbing image of the path is the
converged file's geometry, is formed again on every band and printed; nothing is assumed from Phase 1.

THE RULES IT READS BY are committed and are not this program's: STAGE6_DIAGNOSTIC62_20261130.txt ("the text"; section 2,
section 3 2c, section 4, R62.12, R62.13), NOTE 13 (section 4, K1 to K3; section 5), NOTE 14 and
STAGE6_DIAGNOSTIC62_NOTE15_20261224.txt (sections 4 a and 5). Where they leave room, these are Claude's choices, fixed
here before a band is read, and named in the result:
  a. A band is CONVERGED only by NOTE 15, 4 a: ORCA's lines "THE NEB OPTIMIZATION HAS CONVERGED" and "ORCA TERMINATED
     NORMALLY" are both in its output. Anything else is NOT CONVERGED and no barrier is formed from it.
  b. K1, K2 (b) and K3 of NOTE 13 were made on the first band alone. Here they are made again on the band that is read,
     on all it has written, with their committed limits; and one more by the same limit: the two ends of every path
     ORCA wrote are the committed ends as they lie (1.0e-5 A). If one does not hold, no barrier is formed.
  c. "every other barrier on the band" (R62.12): going from the reactant end to the product end, every stretch on which
     the energy rises from a geometry lower than both its neighbours (or from the reactant end) to the next geometry
     higher than both its neighbours (or to the product end). Each is listed with its two geometries.
  d. "the lowest free reactant of that design on record" (NOTE 13, section 5, 1) is taken on the band's own energy: the
     last energy through QMMM of round 2's reactant (d62r), NOTE 6's (d62o) and the band's reactant end (d62f), each of
     which ran this level with this file of sphere parameters; the lowest of the three.
  e. The control beside it (R62.12: "the control's E(TS) less the lower of its R_IRC and R0") is taken on the control's
     own last energies of its optimisations at TightOpt (d62f/Ft_ts, d62f/Ft_rirc, d62t/Ft_R0), which is the same kind
     of energy as a band's.
WHAT IT IS NOT: R62.12's reading. The top of a band is here as the band left it, at ORCA's default thresholds for a
band; it has not been brought to TightOpt's two force thresholds (NOTE 15), not tested by frequencies (R62.12: "The top
of the band: section 4's (a), (b), (d), (e) and P4's count over all its modes, none projected out. If it does not hold,
NO FREE PATH."), and the text reads its energies from single points at two levels, which are a later part. R62.13:
nothing here is quoted as a result on a design, and no design is kept or dropped.

Python 3.6, standard library.
"""
import argparse
import hashlib
import os
import re
import sys
import textwrap

KCAL = 627.5094740631
PINS = (("STAGE6_DIAGNOSTIC62_20261130.txt", "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"),
        ("STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt", "726fdcea9469236950bf7e1d85aeaf08f0bf3aa9ee68ab15b2cc9eccf3951684"),
        ("STAGE6_DIAGNOSTIC62_AMENDMENT2_20261209.txt", "5e111fbce304f77e981acf9ca32a3c330e858c1e9d5e71c348706f22a7b786f0"),
        ("STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt", "bdd0b43268f72616bf08052b350cd98cb9f5b4c599ec2ed8736dd9bb3e55f4ca"),
        ("STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt", "d396c36e66ca1f0995d1ba581172b84fbc2b9320ca4805f82381e29562aaa5f1"),
        ("STAGE6_DIAGNOSTIC62_NOTE15_20261224.txt", "53b5736bccce4509797c62dfeb2012342d24067142160afb33c97da07e41c295"),
        ("STAGE6_DIAGNOSTIC62_ROUND3_2C_PART1_RESULT_20261222.txt", "2bd63330c91b67c59db3638b26f732a6fb02af9b75e4770adc515e5c47a3d3c2"),
        ("STAGE6_DIAGNOSTIC62_NOTE14_FIRSTJOB_RESULT_20261223.txt", "72d665ba035700730f3cfc3af2bc62346156a014bc7c6b13101d13e5f5cc90c1"),
        (os.path.join("d62q", "INPUT_CHECKSUMS.sha256"), "ce0cfb44ae679f761fd512096d9a6b2064de196ed9476415d24a2b0134bafcfe"))
R2C1 = "STAGE6_DIAGNOSTIC62_ROUND3_2C_PART1_RESULT_20261222.txt"
NSPH = {"03": 3, "06": 6, "10": 10}
B_CONTROL = ("B(control, free) = E(Ft_ts) - E(Ft_rirc), from the dianion single points on the last geometries: 46.8719 "
             "kcal/mol at def2-SVPD and 46.1815 kcal/mol at def2-TZVPD.")
TOL_SPHERE = 1.0e-5      # A        NOTE 13, K1
TOL_E = 2.0e-6           # Eh       NOTE 13, K2 (b)
TOL_F = 1.0e-4           # Eh/Bohr  NOTE 13, K2 (b)
TOL_PLACE = 1.0e-5       # A        NOTE 13, K3 (b)
LINES_K3 = (("Remove external force", "false"), ("Center fixed to origin", "false"),
            ("Minimization of RMSD: Rotation", "never"))
# how closely two of ORCA's own printings of one number must agree, by the decimals each is printed with
TOL_ROW = 1.0e-6         # Eh: a round's line prints six decimals
TOL_INTERP = 2.0e-8      # Eh: job.interp and job.final.interp print eight
TOL_SUMMARY = 1.1e-5     # Eh: the path summary prints five
TOL_SUMMARY_KCAL = 0.006  # kcal/mol: the path summary prints two
TOL_LOG = 3.0e-8         # Eh: job.NEB.log prints eight, as absolute energies
ROW = re.compile(r"^\s+(LBFGS|VPO|FIRE|BFGS)\s+(\d+)\s+(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)"
                 r"(?:\s+(\d+\.\d+)\s+(\d+\.\d+))?\s*$")
OUT = []


def say(text=""):
    """one line of the result; a line over 100 characters is folded, its later lines set in by three more"""
    if len(text) <= 100:
        OUT.append(text)
        return
    lead = len(text) - len(text.lstrip(" "))
    OUT.extend(textwrap.wrap(text, width=100, subsequent_indent=" " * (lead + 3), break_long_words=False,
                             break_on_hyphens=False))


def para(text, indent=0, width=100):
    pad = " " * indent
    for line in textwrap.wrap(text, width=width - indent, break_long_words=False, break_on_hyphens=False):
        OUT.append(pad + line)


def stop(msg):
    sys.stderr.write("STOPPED AT A GATE: " + msg + "\n")
    sys.exit(1)


def sha_of(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def norm(text):
    return re.sub(r"\s+", " ", text)


def rd(path):
    with open(path, errors="replace") as f:
        return f.read()


def dist(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def centroid(xyz):
    n = float(len(xyz))
    return (sum(p[0] for p in xyz) / n, sum(p[1] for p in xyz) / n, sum(p[2] for p in xyz) / n)


def frames(path):
    """the complete geometries of a many-geometry xyz or allxyz file: (elements, places, label energy or None);
    and how many lines were left over"""
    lines = [l for l in rd(path).splitlines() if l.strip() != ">"]
    out, i = [], 0
    while i < len(lines):
        try:
            n = int(lines[i].split()[0])
        except (ValueError, IndexError):
            break
        block = lines[i + 2:i + 2 + n]
        if len(block) < n:
            break
        try:
            xyz = [tuple(float(v) for v in l.split()[1:4]) for l in block]
        except ValueError:
            break
        if any(len(p) != 3 for p in xyz):
            break
        m = re.search(r"\bE\s+(-?\d+\.\d+)\s*$", lines[i + 1])
        out.append(([l.split()[0] for l in block], xyz, float(m.group(1)) if m else None))
        i += n + 2
    return out, len(lines) - i


def echo_value(head, label):
    vals = []
    for line in head:
        if line.strip().startswith(label) and "...." in line:
            vals.append(line.split("....", 1)[1].strip())
    return vals


def after_heading(head, heading, label):
    """the value of the first line 'label .... value' after a heading line"""
    on = False
    for line in head:
        s = line.strip()
        if s.startswith(heading):
            on = True
            continue
        if on and s.startswith(label) and "...." in s:
            return s.split("....", 1)[1].strip()
    return None


def end_points(head):
    got, who = {}, None
    for line in head:
        s = line.strip()
        if s in ("Reactant:", "Product:"):
            who = s[:-1]
            got[who] = {}
            continue
        if who and "...." in s:
            key, val = [p.strip() for p in s.split("....", 1)]
            if key in ("E", "RMS(F)", "MAX(|F|)") and key not in got[who]:
                try:
                    got[who][key] = float(val.split()[0])
                except ValueError:
                    pass
            if len(got[who]) == 3:
                who = None
    return got


def interp_blocks(path):
    """job.interp: {round: [(distance in Bohr, energy less the reactant end's in Eh), ...]} for every whole block"""
    blocks, cur, rows, on = {}, None, [], False
    for line in rd(path).splitlines():
        s = line.strip()
        m = re.match(r"^Iteration:\s*(-?\d+)\s*$", s)
        if m:
            cur, rows, on = int(m.group(1)), [], False
            continue
        if s.startswith("Images:"):
            on = True
            continue
        if on:
            f = s.split()
            if len(f) == 3:
                try:
                    rows.append((float(f[1]), float(f[2])))
                    continue
                except ValueError:
                    pass
            on = False
            if cur is not None and len(rows) == 10:
                blocks[cur] = rows
    if on and cur is not None and len(rows) == 10:
        blocks[cur] = rows
    return blocks


def log_blocks(path):
    """job.NEB.log: {round: {"energy": [...], "angle": [...]}} for every block that holds ten energies"""
    blocks, cur = {}, None
    for line in rd(path).splitlines():
        m = re.match(r"^iteration\s*:\s*(\d+)\s*$", line.strip())
        if m:
            cur = int(m.group(1))
            blocks[cur] = {}
            continue
        if cur is None or ":" not in line:
            continue
        key, val = line.split(":", 1)
        key = key.strip()
        if key in ("energy", "angle (deg.)", "max(|FNEB|)"):
            try:
                blocks[cur][key] = [float(v) for v in val.split()]
            except ValueError:
                pass
    return dict((k, v) for k, v in blocks.items() if len(v.get("energy", [])) == 10)


def last_energy(path, qmmm):
    pat = r"^FINAL SINGLE POINT ENERGY \(QM/MM\)\s+(-?\d+\.\d+)" if qmmm else r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)"
    t = rd(path)
    e = re.findall(pat, t, re.M)
    return (e[-1] if e else None), t.count("THE OPTIMIZATION HAS CONVERGED")


def method_line(path):
    for line in rd(path).splitlines():
        if line.strip().startswith("!"):
            return norm(line).strip()
    return ""


def rises_of(e):
    out, i, n = [], 0, len(e)
    while i < n - 1:
        if e[i + 1] > e[i]:
            j = i
            while j < n - 1 and e[j + 1] > e[j]:
                j += 1
            out.append((i, j, e[j] - e[i]))
            i = j
        else:
            i += 1
    return out


def agree(flag):
    return "agree" if flag else "DO NOT AGREE"


def main():
    ap = argparse.ArgumentParser()
    for x in ("s6", "band", "result", "tsv"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6, TAG = a.s6, a.band
    if TAG not in NSPH:
        stop("--band is 03, 06 or 10")
    nsph, nat = NSPH[TAG], 24 + NSPH[TAG]
    design, step, job = "S_n%s_k1" % TAG, "Q_n%s_band" % TAG, "QB%s" % TAG
    band = os.path.join(S6, "d62q", step)

    # ---------------------------------------------------------------- gates: the committed texts and inputs
    for name, pin in PINS:
        p = os.path.join(S6, name)
        if not os.path.isfile(p) or sha_of(p) != pin:
            stop("%s is not the committed file this reader was written for" % name)
    listed = {}
    for line in rd(os.path.join(S6, "d62q", "INPUT_CHECKSUMS.sha256")).splitlines():
        if "  " in line:
            listed[line.split("  ", 1)[1]] = line.split("  ", 1)[0]
    for name in ("job.inp", "start.xyz", "end.xyz", "site.ORCAFF.prms"):
        key = "%s/%s" % (step, name)
        if key not in listed or not os.path.isfile(os.path.join(band, name)) or sha_of(os.path.join(band, name)) != listed[key]:
            stop("%s is not the committed input of the band" % key)
    r2c1 = norm(rd(os.path.join(S6, R2C1)))
    ends_word = "%s: its reactant end PASSED, its product end PASSED: BOTH ENDS PASSED" % design
    if ends_word not in r2c1 or B_CONTROL not in r2c1:
        stop("the committed result of 2c's first part does not hold the passages this reader stands on")

    frs = frames(os.path.join(band, "start.xyz"))[0]
    fre = frames(os.path.join(band, "end.xyz"))[0]
    if len(frs) != 1 or len(fre) != 1 or len(frs[0][1]) != nat or len(fre[0][1]) != nat or frs[0][0] != fre[0][0]:
        stop("the committed ends of the band do not hold 24 atoms and %d spheres in the same order" % nsph)
    el, start, end = frs[0][0], frs[0][1], fre[0][1]
    if [el[i] for i in (0, 7, 8, 12)] != ["C", "O", "C", "C"]:
        stop("atoms 0, 7, 8 and 12 of the band are not C, O, C and C")
    pc = rd(os.path.join(S6, "d62f", "charges", "n%s.pc" % TAG)).splitlines()
    places = [tuple(float(v) for v in l.split()[1:4]) for l in pc[1:1 + nsph]]
    charges = [float(l.split()[0]) for l in pc[1:1 + nsph]]
    if len(places) != nsph or max(dist(start[24 + k], places[k]) for k in range(nsph)) > TOL_SPHERE:
        stop("the committed reactant end's spheres are not at D56's places")

    # the two ends' own last energies through QMMM, from their committed outputs, and the committed result's words
    e_end = {}
    for who, d in (("Reactant", "F_n%s_rirc" % TAG), ("Product", "F_n%s_pirc" % TAG)):
        es, nconv = last_energy(os.path.join(S6, "d62f", d, "job.out"), True)
        if es is None or nconv < 1 or ("last %s Eh" % es) not in r2c1:
            stop("the last energy of d62f/%s is not the one the committed result of 2c's first part prints" % d)
        e_end[who] = (d, es, float(es))
    # the free reactants of this design on record, on the band's own energy (choice d)
    band_method = method_line(os.path.join(band, "job.inp"))
    prms = sha_of(os.path.join(band, "site.ORCAFF.prms"))
    reactants = []
    for label, d in (("round 2's free reactant", os.path.join("d62r", "F_n%s_R0" % TAG)),
                     ("NOTE 6's free reactant", os.path.join("d62o", "Fo_n%s_R0" % TAG)),
                     ("the reactant end of 2c, from which the band starts", os.path.join("d62f", "F_n%s_rirc" % TAG))):
        folder = os.path.join(S6, d)
        if not d.startswith("d62f") and ("%s: its word there is PASSED" % d.replace(os.sep, "/")) not in r2c1:
            stop("the committed result of 2c's first part does not say that %s PASSED" % d)
        if method_line(os.path.join(folder, "job.inp")).replace("TightOpt", "NEB-CI") != band_method \
                or sha_of(os.path.join(folder, "site.ORCAFF.prms")) != prms:
            stop("%s did not run the band's level with the band's file of sphere parameters" % d)
        es, nconv = last_energy(os.path.join(folder, "job.out"), True)
        if es is None or nconv < 1:
            stop("%s holds no converged optimisation" % d)
        reactants.append((label, d.replace(os.sep, "/"), es, float(es)))
    lowest = min(reactants, key=lambda r: r[3])
    # the control on its own optimisation energies at TightOpt (choice e)
    ctl = {}
    for key, d in (("ts", os.path.join("d62f", "Ft_ts")), ("rirc", os.path.join("d62f", "Ft_rirc")), ("r0", os.path.join("d62t", "Ft_R0"))):
        es, nconv = last_energy(os.path.join(S6, d, "job.out"), False)
        if es is None or nconv < 1:
            stop("%s holds no converged optimisation" % d)
        ctl[key] = (d.replace(os.sep, "/"), es, float(es))
    fts = frames(os.path.join(S6, "d62f", "Ft_ts", "job.xyz"))[0]
    if len(fts) != 1 or len(fts[0][1]) != 24:
        stop("d62f/Ft_ts/job.xyz does not hold 24 atoms")
    ts_xyz = fts[0][1]

    # ---------------------------------------------------------------- the band's own files
    # the last gate: with no output there is nothing to read (every gate above has then held on the committed files)
    if not os.path.isfile(os.path.join(band, "job.out")):
        stop("%s holds no job.out: there is nothing to read" % step)
    out_text = rd(os.path.join(band, "job.out"))
    out_lines = out_text.splitlines()
    cut = next((i for i, l in enumerate(out_lines) if l.strip().startswith("Starting iterations")), None)
    head = out_lines if cut is None else out_lines[:cut]
    n_norm = out_text.count("ORCA TERMINATED NORMALLY")
    n_conv = out_text.count("THE NEB OPTIMIZATION HAS CONVERGED")
    n_err = len(re.findall(r"ORCA finished by error termination|aborting the run", out_text))
    rounds = []
    for line in out_lines:
        m = ROW.match(line)
        if m:
            rounds.append((int(m.group(2)), int(m.group(3)), float(m.group(4)), float(m.group(5)), float(m.group(6)),
                           float(m.group(7)), float(m.group(8)) if m.group(8) else None,
                           float(m.group(9)) if m.group(9) else None))
    converged = n_conv >= 1 and n_norm >= 1
    if converged:
        ended = "CONVERGED BY ORCA'S DEFAULT FOR A BAND"
    elif n_norm >= 1 or n_err >= 1:
        ended = "NOT CONVERGED: THE BAND ENDED WITHOUT ORCA'S LINE OF CONVERGENCE"
    else:
        ended = "NOT CONVERGED: THE BAND DID NOT END (ITS OUTPUT STOPS)"

    def have(name):
        return os.path.isfile(os.path.join(band, name))

    def shaline(name):
        return "   %-25s %s" % (name, sha_of(os.path.join(band, name)) if have(name) else "not there")

    title = "STAGE 6 - DIAGNOSTIC 62 - ROUND 3, PART 2c - THE BAND OF %s (%s), AS ITS JOB LEFT IT" % (design, step)
    say(title)
    say("=" * 100)
    say()
    para("Made by cs6_d62q.py, which was committed before any band was collected and before any energy of a geometry "
         "of a band had been read. It reads under STAGE6_DIAGNOSTIC62_20261130.txt (\"the text\": section 2; section 3, "
         "2c; section 4; R62.12; R62.13), STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt (section 4, K1 to K3; section 5), "
         "STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt and STAGE6_DIAGNOSTIC62_NOTE15_20261224.txt (sections 4 a and 5). "
         "%s: %d charges, free arm, in vacuo, one frame, nothing held; job %s." % (design, nsph, job))
    say()
    say("WHAT THIS IS NOT")
    para("It is not R62.12's reading. The top of the band is here as the band left it, at ORCA's default thresholds "
         "for a band. It has not been brought to TightOpt's two force thresholds (NOTE 15). It has not been tested: "
         "R62.12 has \"The top of the band: section 4's (a), (b), (d), (e) and P4's count over all its modes, none "
         "projected out. If it does not hold, NO FREE PATH.\" The text reads its energies from single points at two "
         "levels; those are a later part. Every energy below is the band's own: CAM-B3LYP-D3BJ/def2-SVPD through "
         "QMMM, with ORCA's MM term, the energy its two ends were relaxed on. By R62.13 nothing here is quoted as a "
         "result on a design, and no design is kept or dropped.", 3)
    say()
    say("THE FILES READ (sha256)")
    for name in ("job.out", "job.interp", "job.final.interp", "job.NEB.log", "job_MEP_trj.xyz", "job_MEP.allxyz",
                 "job_MEP_ALL_trj.xyz", "job_initial_path_trj.xyz", "job_NEB-CI_converged.xyz", "STAGE_RESULT.txt"):
        say(shaline(name))
    say()

    # ---------------------------------------------------------------- 1. how the band ended
    say("1. HOW THE BAND ENDED (ORCA's own words, counted)")
    say("   rounds printed in the output: %d%s" % (len(rounds), (" (the last is round %d)" % rounds[-1][0]) if rounds else ""))
    say("   \"THE NEB OPTIMIZATION HAS CONVERGED\": %d;  \"ORCA TERMINATED NORMALLY\": %d;  lines of an error ending: %d"
        % (n_conv, n_norm, n_err))
    mx = echo_value(head, "Max. iterations")
    say("   ORCA's limit of rounds, as it printed it: %s" % ("; ".join(sorted(set(mx))) if mx else "(not printed)"))
    if have("STAGE_RESULT.txt"):
        sr = [l.strip() for l in rd(os.path.join(band, "STAGE_RESULT.txt")).splitlines() if l.strip()]
        say("   the job's own record (STAGE_RESULT.txt; counted words, no reading): " + "; ".join(l for l in sr if not l.startswith("last_round")))
    else:
        say("   the job's own record (STAGE_RESULT.txt): not there, so the job script did not reach its end")
    pbs = os.path.join(S6, "d62q", "job_%s.pbs.out" % job)
    if os.path.isfile(pbs):
        fin = [l.strip() for l in rd(pbs).splitlines() if l.startswith("finished: ")]
        say("   the job's log: " + (fin[-1] if fin else "it holds no line \"finished:\", which the job script writes when it ends"))
    else:
        say("   the job's log (job_%s.pbs.out): not there" % job)
    warn = sorted(set(norm(l).strip() for l in out_lines if re.search(r"warning", l, re.I) and len(norm(l).strip()) > 12))
    para("lines of the output that hold the word warning: " + (" | ".join(w[:110] for w in warn) if warn else "none"), 3)
    conv_rows = []
    if "CI-NEB convergence" in out_text or "NEB convergence" in out_text:
        for line in out_lines:
            m = re.match(r"^\s+(RMS\(Fp\)|MAX\(\|Fp\|\)|RMS\(FCI\)|MAX\(\|FCI\|\))\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(YES|NO)\s*$", line)
            if m:
                conv_rows.append(m.groups())
    if conv_rows:
        say("   ORCA's table of convergence (item, value, tolerance, its word; Eh/Bohr):")
        for r in conv_rows[-4:]:
            say("      %-11s %s   %s   %s" % r)
    th = [after_heading(head, "Convergence parameters for regular images", "Max(|Fp|)"),
          after_heading(head, "Convergence parameters for regular images", "RMS(Fp)"),
          after_heading(head, "Convergence parameters for climbing image", "Max(|F|)"),
          after_heading(head, "Convergence parameters for climbing image", "RMS(F)")]
    para("ORCA's thresholds, as it printed them: other geometries Max(|Fp|) %s, RMS(Fp) %s; climbing image Max(|F|) %s, "
         "RMS(F) %s. TightOpt's two force thresholds are 1.0e-04 and 3.0e-05 Eh/Bohr (AMENDMENT 1, A1.2; NOTE 15)."
         % tuple(t if t else "(not printed)" for t in th), 3)
    if rounds:
        say("   the last rounds, as printed (round; ORCA's highest or climbing geometry; max|Fp|, RMS(Fp); max|FCI|, RMS(FCI)):")
        for r in rounds[-3:]:
            say("      %4d   %d   %.6f %.6f   %s" % (r[0], r[1], r[3], r[4], ("%.6f %.6f" % (r[6], r[7])) if r[6] is not None else "climbing image not on"))
    say("   SO: %s" % ended)
    say()

    # ---------------------------------------------------------------- 2. the conditions of NOTE 13, on this band
    say("2. IS IT A BAND OF THIS SET-UP BETWEEN THE COMMITTED ENDS? (NOTE 13, section 4, made on this band; choice b)")
    paths = {}
    for name in ("job_initial_path_trj.xyz", "job_MEP_trj.xyz", "job_MEP.allxyz", "job_MEP_ALL_trj.xyz"):
        if have(name):
            paths[name] = frames(os.path.join(band, name))
    ims = {}
    for k in range(10):
        if have("job_im%d.xyz" % k):
            f = frames(os.path.join(band, "job_im%d.xyz" % k))[0]
            if len(f) == 1:
                ims[k] = f[0]
    # the output is of the committed input
    echo = []
    for line in head:
        m = re.match(r"^\|\s*\d+>\s?(.*)$", line)
        if m:
            if "****END OF INPUT****" in m.group(1):
                break
            echo.append(m.group(1).rstrip())
    while echo and not echo[-1]:
        echo.pop()
    inp = [l.rstrip() for l in rd(os.path.join(band, "job.inp")).splitlines()]
    while inp and not inp[-1]:
        inp.pop()
    kin = bool(echo) and echo == inp
    say("   THE OUTPUT IS OF THE COMMITTED INPUT: ORCA's echo of its input, %d lines, against the committed job.inp: %s"
        % (len(echo), "the same" if kin else "NOT THE SAME"))
    # K1
    k1, seen = True, 0
    say("   K1  THE SPHERES HAVE NOT MOVED (every geometry ORCA wrote that holds them; D56's places; limit %.1e A)" % TOL_SPHERE)
    for name in ("job_initial_path_trj.xyz", "job_MEP_trj.xyz", "job_MEP.allxyz", "job_MEP_ALL_trj.xyz"):
        if name not in paths:
            say("       %s: not there" % name)
            continue
        fr, left = paths[name]
        full = [g for g in fr if len(g[1]) == nat]
        if not full:
            say("       %s: %d geometries, none holds the %d spheres" % (name, len(fr), nsph))
            continue
        worst = max(dist(g[1][24 + k], places[k]) for g in full for k in range(nsph))
        seen += len(full)
        k1 = k1 and worst <= TOL_SPHERE and len(full) == len(fr)
        say("       %s: %d whole geometries of %d atoms%s; the sphere furthest from its place: %.1e A"
            % (name, len(full), nat, (" (%d line(s) of a geometry that is not whole, left out)" % left) if left else "", worst))
    if ims:
        full = [g for g in ims.values() if len(g[1]) == nat]
        if full:
            worst = max(dist(g[1][24 + k], places[k]) for g in full for k in range(nsph))
            seen += len(full)
            k1 = k1 and worst <= TOL_SPHERE
            say("       job_im<k>.xyz: %d files of %d atoms; the sphere furthest from its place: %.1e A" % (len(full), nat, worst))
    if seen == 0:
        k1 = False
        say("       no geometry of the band holds the spheres: not shown")
    say("       K1: %s" % ("HOLDS" if k1 else "DOES NOT HOLD"))
    # K2 (b)
    say("   K2 (b)  THE ENDS ARE AT REST, by ORCA's lines for its two end points in this band's output (limits: energy "
        "within %.1e Eh of the end's own last energy through QMMM; MAX(|F|) no more than %.1e Eh/Bohr)" % (TOL_E, TOL_F))
    ends = end_points(head)
    k2 = True
    for who in ("Reactant", "Product"):
        g = ends.get(who, {})
        if len(g) != 3:
            k2 = False
            say("       %s: ORCA's three lines were not found" % who)
            continue
        de = g["E"] - e_end[who][2]
        ok = abs(de) <= TOL_E and g["MAX(|F|)"] <= TOL_F
        k2 = k2 and ok
        say("       %-9s E %.6f Eh (d62f/%s's last %s; difference %+.2e Eh: %s); RMS(F) %.6f; MAX(|F|) %.6f (%s)"
            % (who + ":", g["E"], e_end[who][0], e_end[who][1], de, "within" if abs(de) <= TOL_E else "OUTSIDE", g["RMS(F)"],
               g["MAX(|F|)"], "within" if g["MAX(|F|)"] <= TOL_F else "OVER"))
    say("       K2 (b): %s" % ("HOLDS" if k2 else "DOES NOT HOLD"))
    # K3
    say("   K3  WHOLE-BODY MOTION HAS NOT BEEN TAKEN OUT")
    k3 = True
    for label, want in LINES_K3:
        vals = sorted(set(echo_value(head, label)))
        ok = bool(vals) and all(v == want for v in vals)
        k3 = k3 and ok
        say("       (a) \"%s .... %s\": %s (printed: %s)" % (label, want, "yes" if ok else "NO", "; ".join(vals) if vals else "nothing"))
    for label in ("Remove global transl. and rot.", "Generation of initial path", "Number of intermediate images"):
        vals = sorted(set(echo_value(head, label)))
        say("           printed beside, no condition: \"%s\": %s" % (label, "; ".join(vals) if vals else "nothing"))
    ini = paths.get("job_initial_path_trj.xyz", ([], 0))[0]
    if len(ini) >= 2 and len(ini[0][1]) >= 24 and len(ini[-1][1]) >= 24:
        d0 = max(dist(p, q) for p, q in zip(ini[0][1][:24], start[:24]))
        d9 = max(dist(p, q) for p, q in zip(ini[-1][1][:24], end[:24]))
        ok = d0 <= TOL_PLACE and d9 <= TOL_PLACE
        k3 = k3 and ok
        say("       (b) the first and the last geometry of the starting path against the committed ends as they lie (limit"
            " %.1e A):" % TOL_PLACE)
        say("           the atom furthest from its place %.6f A and %.6f A: %s" % (d0, d9, "in place" if ok else "NOT IN PLACE"))
    else:
        k3 = False
        say("       (b) the starting path is not there with two whole geometries: not shown")
    say("       K3: %s" % ("HOLDS" if k3 else "DOES NOT HOLD"))
    # the ends of every path ORCA wrote
    say("   THE ENDS OF EVERY PATH ORCA WROTE ARE THE COMMITTED ENDS AS THEY LIE (choice b; limit %.1e A)" % TOL_PLACE)
    k4, any4 = True, False
    for name in ("job_MEP_trj.xyz", "job_MEP.allxyz", "job_MEP_ALL_trj.xyz"):
        if name not in paths:
            say("       %s: not there" % name)
            continue
        fr = [g for g in paths[name][0] if len(g[1]) == nat]
        if len(fr) < 10 or len(fr) % 10:
            k4 = False
            say("       %s: %d whole geometries, which is not a number of paths of ten: not shown" % (name, len(fr)))
            continue
        any4 = True
        w0 = max(dist(p, q) for b in range(0, len(fr), 10) for p, q in zip(fr[b][1][:24], start[:24]))
        w9 = max(dist(p, q) for b in range(0, len(fr), 10) for p, q in zip(fr[b + 9][1][:24], end[:24]))
        ok = w0 <= TOL_PLACE and w9 <= TOL_PLACE
        k4 = k4 and ok
        say("       %s: %d path(s); the atom furthest from its place at a reactant end %.6f A, at a product end %.6f A: %s"
            % (name, len(fr) // 10, w0, w9, "in place" if ok else "NOT IN PLACE"))
    k4 = k4 and any4
    say("       the ends stayed: %s" % ("HOLDS" if k4 else "DOES NOT HOLD"))
    setup = kin and k1 and k2 and k3 and k4
    say("   SO: %s" % ("IT IS A BAND OF THIS SET-UP BETWEEN THE COMMITTED ENDS" if setup else
                       "IT IS NOT SHOWN TO BE A BAND OF THIS SET-UP BETWEEN THE COMMITTED ENDS; no barrier is formed"))
    say()

    # ---------------------------------------------------------------- 3. which round, and do ORCA's files agree
    say("3. THE ROUND THAT IS READ, AND WHETHER ORCA'S FILES AGREE ON IT")
    ib = interp_blocks(os.path.join(band, "job.interp")) if have("job.interp") else {}
    lb = log_blocks(os.path.join(band, "job.NEB.log")) if have("job.NEB.log") else {}
    nr = max(ib) if ib else None
    hang = True
    e = None
    if nr is None:
        hang = False
        say("   job.interp holds no whole round: no energy of the path can be read")
    else:
        e = [row[1] for row in ib[nr]]
        dbohr = [row[0] for row in ib[nr]]
        last_out = rounds[-1][0] if rounds else None
        say("   energies: job.interp, its last whole round, which is round %d (the output's last printed round: %s)."
            % (nr, last_out if last_out is not None else "none"))
        if abs(e[0]) > 0.0:
            hang = False
            say("   the reactant end's energy in that round is not zero in job.interp: NOT AS EXPECTED")
        row = [r for r in rounds if r[0] == nr]
        if row:
            d = abs(row[-1][2] - e[row[-1][1]])
            ok = d <= TOL_ROW
            hang = hang and ok
            say("   the output's line for round %d (geometry %d, %.6f Eh above the reactant end) against job.interp: they %s"
                " (difference %.1e Eh)" % (nr, row[-1][1], row[-1][2], agree(ok), d))
        else:
            hang = False
            say("   the output prints no line for round %d: NOT AS EXPECTED" % nr)
        if converged and last_out is not None and nr != last_out:
            hang = False
            say("   the band converged in round %d but job.interp's last whole round is %d: NOT AS EXPECTED" % (last_out, nr))
        if have("job.final.interp"):
            fb = interp_blocks(os.path.join(band, "job.final.interp"))
            if len(fb) == 1:
                fe = [r_[1] for r_ in list(fb.values())[0]]
                d = max(abs(x - y) for x, y in zip(fe, e))
                ok = d <= TOL_INTERP
                hang = hang and ok
                say("   job.final.interp against it: they %s (largest difference %.1e Eh)" % (agree(ok), d))
            else:
                hang = False
                say("   job.final.interp does not hold one whole round: NOT AS EXPECTED")
        elif converged:
            hang = False
            say("   job.final.interp is not there though the band converged: NOT AS EXPECTED")
        # the path summary and the saddle point, where ORCA printed them
        summ = []
        if "PATH SUMMARY" in out_text:
            on = False
            for line in out_lines:
                if "PATH SUMMARY" in line:
                    on, summ = True, []
                    continue
                if on:
                    m = re.match(r"^\s*(\d+)\s+(\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)(\s+<= CI)?\s*$", line)
                    if m:
                        summ.append((int(m.group(1)), float(m.group(3)), float(m.group(4)), bool(m.group(7))))
                    elif summ and not line.strip():
                        on = False
        if summ:
            if len(summ) == 10:
                d1 = max(abs((s[1] - summ[0][1]) - x) for s, x in zip(summ, e))
                d2 = max(abs(s[2] - x * KCAL) for s, x in zip(summ, e))
                ok = d1 <= TOL_SUMMARY and d2 <= TOL_SUMMARY_KCAL
                hang = hang and ok
                say("   ORCA's path summary in the output against it: they %s (largest difference %.1e Eh in its energies, "
                    "%.4f kcal/mol in its differences)" % (agree(ok), d1, d2))
            else:
                hang = False
                say("   ORCA's path summary holds %d geometries, not ten: NOT AS EXPECTED" % len(summ))
        elif converged:
            hang = False
            say("   the output holds no path summary though the band converged: NOT AS EXPECTED")
        mlog = max(lb) if lb else None
        if mlog is not None:
            say("   job.NEB.log: its last whole round is round %d." % mlog)
            if mlog in ib:
                d = max(abs((x - lb[mlog]["energy"][0]) - y[1]) for x, y in zip(lb[mlog]["energy"], ib[mlog]))
                ok = d <= TOL_LOG
                hang = hang and ok
                say("   job.NEB.log's round %d against job.interp's round %d: they %s (largest difference %.1e Eh)" % (mlog, mlog, agree(ok), d))
        else:
            say("   job.NEB.log: not there, or it holds no whole round")
    # absolute energy of the reactant end, as the band has it
    mep = [g for g in paths.get("job_MEP_trj.xyz", ([], 0))[0] if len(g[1]) == nat]
    e0, e0_from = None, None
    labels = [g[2] for g in mep] if len(mep) == 10 else []
    mlog = max(lb) if lb else None
    if mlog is not None:
        e0, e0_from = lb[mlog]["energy"][0], "job.NEB.log (eight decimals)"
    if labels and all(x is not None for x in labels):
        if e0 is None or abs(labels[0] - e0) <= 1.0e-8:
            e0, e0_from = labels[0], "the label of the reactant end in job_MEP_trj.xyz (twelve decimals)"
    if e0 is None and "Reactant" in ends and "E" in ends["Reactant"]:
        e0, e0_from = ends["Reactant"]["E"], "ORCA's line for its reactant end point (six decimals)"
    if e0 is not None:
        say("   the reactant end's energy as the band has it: %.12f Eh, from %s; d62f/%s's own last: %s Eh (difference %+.2e Eh)."
            % (e0, e0_from, e_end["Reactant"][0], e_end["Reactant"][1], e0 - e_end["Reactant"][2]))
    # which round the path file's labels are, and the climbing image
    label_round = None
    if labels and all(x is not None for x in labels) and lb:
        for r_ in sorted(lb, reverse=True):
            if max(abs(x - y) for x, y in zip(labels, lb[r_]["energy"])) <= 1.0e-8:
                label_round = r_
                break
        if label_round is not None:
            say("   the energy labels in job_MEP_trj.xyz are those of round %d in job.NEB.log (within 1.0e-8 Eh)%s."
                % (label_round, "" if nr is None or label_round == nr else
                   ": not the round that is read. A path file holds the geometry a round's step led to with the labels"
                   " of that round, as on Phase 1's committed band; its labels are not read"))
        else:
            say("   the energy labels in job_MEP_trj.xyz are those of no round in job.NEB.log; they are not read.")
    elif labels:
        say("   job_MEP_trj.xyz carries no energy labels this reader knows; none is read from it.")
    ci_geo, ci_same = None, None
    orca_ci = None
    saddle = out_text.split("INFORMATION ABOUT SADDLE POINT", 1)[1] if "INFORMATION ABOUT SADDLE POINT" in out_text else ""
    m = re.search(r"^Climbing image\s+\.\.\.\.\s+(\d+)", saddle, re.M)
    if m:
        orca_ci = int(m.group(1))
    elif rounds and rounds[-1][6] is not None:
        orca_ci = rounds[-1][1]
    if have("job_NEB-CI_converged.xyz"):
        f = frames(os.path.join(band, "job_NEB-CI_converged.xyz"))[0]
        if len(f) == 1 and len(f[0][1]) >= 24:
            ci_geo = f[0][1]
    if ci_geo is not None and len(mep) == 10:
        dd = [max(dist(p, q) for p, q in zip(g[1][:24], ci_geo[:24])) for g in mep]
        kbest = dd.index(min(dd))
        ci_same = dd[kbest] <= TOL_PLACE and (orca_ci is None or kbest == orca_ci)
        hang = hang and ci_same
        say("   job_NEB-CI_converged.xyz against the path in job_MEP_trj.xyz: it is nearest to geometry %d (the atom furthest "
            "from its place %.6f A); ORCA names geometry %s its climbing image: %s."
            % (kbest, dd[kbest], orca_ci if orca_ci is not None else "(not printed)",
               "the same geometry, so the path file is the converged path" if ci_same else "NOT THE SAME GEOMETRY"))
    elif converged:
        hang = False
        say("   job_NEB-CI_converged.xyz is not there with a whole geometry though the band converged: NOT AS EXPECTED")
    se = re.search(r"^Energy\s+\.\.\.\.\s+(-?\d+\.\d+)\s+Eh", saddle, re.M)
    if se and e is not None and e0 is not None and orca_ci is not None:
        d = abs((float(se.group(1)) - e0) - e[orca_ci])
        ok = d <= (TOL_ROW if "six decimals" in e0_from else TOL_LOG)
        hang = hang and ok
        say("   ORCA's own line for the saddle point's energy (%s Eh) against it: they %s (difference %.1e Eh)" % (se.group(1), agree(ok), d))
    for name in ("job_MEP.allxyz",):
        fr = [g for g in paths.get(name, ([], 0))[0] if len(g[1]) == nat]
        if len(fr) == 10 and len(mep) == 10:
            d = max(dist(p, q) for g, h in zip(fr, mep) for p, q in zip(g[1], h[1]))
            say("   %s against job_MEP_trj.xyz: the atom furthest from its place %.6f A (%s)." % (name, d, "the same path" if d <= TOL_PLACE else "NOT THE SAME PATH"))
    if ims and len(mep) == 10:
        d = max(dist(p, q) for k, g in ims.items() if len(g[1]) == nat for p, q in zip(g[1], mep[k][1]))
        say("   job_im<k>.xyz against job_MEP_trj.xyz: the atom furthest from its place %.6f A (%s)." % (d, "the same path" if d <= TOL_PLACE else "not the same path; printed, no condition"))
    if len(mep) != 10:
        hang = False
        say("   job_MEP_trj.xyz does not hold ten whole geometries of %d atoms: the geometries of the path are not read" % nat)
    say("   SO: %s" % ("ORCA'S FILES AGREE ON THE ROUND THAT IS READ" if hang else "ORCA'S FILES DO NOT AGREE, OR ONE IS MISSING; no barrier is formed"))
    say()

    # ---------------------------------------------------------------- 4. the path
    read_ok = converged and setup and hang
    tsv = []
    say("4. THE PATH AS THE BAND LEFT IT%s" % ("" if converged else " (NOT A CONVERGED PATH: what the band had reached)"))
    if e is None or len(mep) != 10:
        say("   not printed: the energies or the geometries of a whole path are not there.")
        top = None
    else:
        para("First, for each geometry: its number as ORCA counts (0 the reactant end, 9 the product end); its energy "
             "less the reactant end's in round %d, kcal/mol; ORCA's distance along the path, Bohr; O7-C8 and C0-C12, A." % nr, 3)
        bonds = [(i, j) for i in range(24) for j in range(i) if (i, j) not in ((8, 7), (12, 0))
                 and dist(start[i], start[j]) < (1.25 if "H" in (el[i], el[j]) else 1.75)]
        c0 = centroid(start[:24])
        top = max(range(10), key=lambda k: e[k])
        beside = []
        say("      %8s  %19s  %9s  %6s  %6s" % ("geometry", "E - E(reactant end)", "distance", "O7-C8", "C0-C12"))
        for k in range(10):
            xyz = mep[k][1]
            o, c = dist(xyz[7], xyz[8]), dist(xyz[0], xyz[12])
            near = min((dist(p, xyz[24 + s]), i, s) for i, p in enumerate(xyz[:24]) for s in range(nsph))
            short = min((dist(xyz[i], xyz[j]), i, j) for i in range(24) for j in range(i))
            ch = max((abs(dist(xyz[i], xyz[j]) - dist(start[i], start[j])), i, j) for i, j in bonds)
            sign = dist(xyz[ch[1]], xyz[ch[2]]) - dist(start[ch[1]], start[ch[2]])
            marks = []
            if k == top:
                marks.append("highest")
            if orca_ci is not None and k == orca_ci:
                marks.append("ORCA's climbing image")
            say("      %8d  %+19.4f  %9.4f  %6.3f  %6.3f%s"
                % (k, e[k] * KCAL, dbohr[k], o, c, ("  <= " + "; ".join(marks)) if marks else ""))
            beside.append("      %8d  %8.3f  %7.3f (%-3s %+.2f e)  %7.3f (%-7s)  %-7s %+.3f"
                          % (k, dist(centroid(xyz[:24]), c0), near[0], "%s%d" % (el[near[1]], near[1]), charges[near[2]], short[0],
                             "%s%d-%s%d" % (el[short[1]], short[1], el[short[2]], short[2]),
                             "%s%d-%s%d" % (el[ch[1]], ch[1], el[ch[2]], ch[2]), sign))
            tsv.append([step, design, ended, str(nr), str(k), "reactant end" if k == 0 else ("product end" if k == 9 else "inner"),
                        "1" if k == top else "0", "1" if (orca_ci is not None and k == orca_ci) else "0", "%.8f" % e[k],
                        "%.4f" % (e[k] * KCAL), ("%.8f" % (e0 + e[k])) if e0 is not None else "", "%.8f" % dbohr[k], "%.4f" % o, "%.4f" % c,
                        "%.4f" % dist(centroid(xyz[:24]), c0), "%.4f" % near[0], "%.4f" % short[0]])
        para("Beside, deciding nothing, for each geometry: how far its centroid lies from the reactant end's, A; its "
             "nearest sphere, A, with the atom and the sphere's charge; the shortest distance between two of its atoms, "
             "A; and the bond that changed most against the reactant end, O7-C8 and C0-C12 left out, A.", 3)
        say("      %8s  %8s  %-21s  %-17s  %s" % ("geometry", "centroid", " nearest sphere", "  shortest", "bond changed most"))
        for line in beside:
            say(line)
        if mlog is not None and "angle (deg.)" in lb[mlog] and len(lb[mlog]["angle (deg.)"]) == 8:
            ang = lb[mlog]["angle (deg.)"]
            say("   the angles between the path's steps at its inner geometries, as job.NEB.log has them for round %d, degrees: %s"
                % (mlog, " ".join("%.1f" % x for x in ang)))
            say("   the largest is %.1f degrees." % max(ang))
        para("the control's TS at TightOpt (d62f/Ft_ts), printed beside: O7-C8 %.3f A, C0-C12 %.3f A."
             % (dist(ts_xyz[7], ts_xyz[8]), dist(ts_xyz[0], ts_xyz[12])), 3)
        if not converged:
            para("The band did not converge, so ORCA wrote no converged file to tie its last path to a round. The "
                 "energies above are round %d's. The geometries are the last path ORCA wrote; on Phase 1's committed band a "
                 "path file holds the geometry a round's step led to, and if that holds here the geometries are one step "
                 "later than the energies beside them." % nr, 3)
    say()

    # ---------------------------------------------------------------- 5. what R62.12 will read from, on the band's own energy
    say("5. THE HIGHEST ENERGY ON THE BAND, AND EVERY OTHER BARRIER ON IT (R62.12), ON THE BAND'S OWN ENERGY")
    last_para = ""
    if not read_ok or e is None or top is None or e0 is None:
        why = []
        if not converged:
            why.append("the band is not converged (%s)" % ended)
        if not setup:
            why.append("section 2 does not hold")
        if not hang or e is None or e0 is None:
            why.append("section 3 does not hold")
        say("   NO BARRIER IS FORMED: " + "; ".join(why) + ".")
        if e is not None and top is not None and not converged:
            para("What the band had reached in round %d, which is not a barrier: its highest energy lay %.4f kcal/mol above "
                 "its reactant end, at geometry %d." % (nr, e[top] * KCAL, top), 3)
            para("NOTE 13, section 5 (2): \"A band that has not converged by 20 January 2027 is reported as not converged, "
                 "with what it had reached, and is not run further without a dated note.\"", 3)
        last_para = ("%s (%s), read by cs6_d62q.py as its job left it. %s. %sNO BARRIER IS FORMED. "
                     % (step, design, ended, "" if setup else "It is not shown to be a band of this set-up between the committed ends. ")
                     + ("In round %d its highest energy lay %.4f kcal/mol above its reactant end, at geometry %d, on the band's own "
                        "energy; that is what it had reached and is not a barrier. " % (nr, e[top] * KCAL, top) if (e is not None and top is not None) else "")
                     + "By R62.13 nothing here is quoted as a result on a design, and no design is kept or dropped.")
    else:
        own = e[top] * KCAL
        from_low = (e0 + e[top] - lowest[3]) * KCAL
        off = (e0 - lowest[3]) * KCAL
        say("   THE FREE REACTANTS OF %s ON RECORD, each PASSED, on the band's own energy (choice d):" % design)
        for r_ in reactants:
            say("      %s, %s:" % (r_[0], r_[1]))
            say("         last %s Eh  (%+.4f kcal/mol against the lowest)" % (r_[2], (r_[3] - lowest[3]) * KCAL))
        say("      the lowest: %s." % lowest[1])
        para("the band's reactant end, as the band has it, lies %+.4f kcal/mol against that lowest reactant." % off, 6)
        say()
        if top in (0, 9):
            para("THE HIGHEST ENERGY ON THE BAND IS AT ITS %s END (geometry %d). No geometry between the ends lies above "
                 "it. That is printed as it is; it is not a barrier of a path." % ("REACTANT" if top == 0 else "PRODUCT", top), 3)
        xyz = mep[top][1]
        say("   THE HIGHEST ENERGY ON THE BAND: geometry %d (O7-C8 %.3f A, C0-C12 %.3f A)%s." % (
            top, dist(xyz[7], xyz[8]), dist(xyz[0], xyz[12]),
            "" if orca_ci is None else ("; ORCA's climbing image is geometry %d" % orca_ci)))
        if orca_ci is not None and orca_ci != top:
            para("THE HIGHEST ENERGY IS NOT AT ORCA'S CLIMBING IMAGE: geometry %d lies %+.4f kcal/mol against the reactant "
                 "end. The highest is what R62.12 names; both are printed." % (orca_ci, e[orca_ci] * KCAL), 6)
        say("      less the band's own reactant end:               %+.4f kcal/mol" % own)
        say("      less the lowest free reactant on record:        %+.4f kcal/mol   <= the design's" % from_low)
        para("NOTE 13, section 5 (1): \"both are printed; wherever one is stated the other is stated beside it, and the "
             "one from the lowest reactant is the design's.\"", 6)
        rs = rises_of(e)
        say("   EVERY BARRIER ON THE BAND, from the reactant end to the product end (choice c; kcal/mol):")
        if not rs:
            say("      none: the energy does not rise anywhere on the band.")
        for i, j, d in rs:
            say("      from geometry %d to geometry %d: %+.4f%s" % (i, j, d * KCAL, "   <= ends at the highest energy on the band" if j == top else ""))
        say("      the product end less the reactant end: %+.4f" % (e[9] * KCAL))
        say()
        b_rirc = (ctl["ts"][2] - ctl["rirc"][2]) * KCAL
        b_r0 = (ctl["ts"][2] - ctl["r0"][2]) * KCAL
        b_ctl = max(b_rirc, b_r0)
        say("   THE CONTROL, BESIDE (R62.12: \"Against the control: the control's E(TS) less the lower of its R_IRC and R0.\")")
        para("On its own last energies of its optimisations at TightOpt, in vacuo, no charges (choice e): E(%s) %s Eh; "
             "less E(%s) %s Eh: %.4f kcal/mol; less E(%s) %s Eh: %.4f kcal/mol. The lower of the two reactants gives %.4f."
             % (ctl["ts"][0], ctl["ts"][1], ctl["rirc"][0], ctl["rirc"][1], b_rirc, ctl["r0"][0], ctl["r0"][1], b_r0, b_ctl), 6)
        para("Committed, from single points (the first part of 2c): \"%s\"" % B_CONTROL, 6)
        para("The band's highest energy less the lowest free reactant, less the control's %.4f: %+.4f kcal/mol (negative: "
             "the band's is the lower). With the band's own reactant end in the place of the lowest reactant: %+.4f."
             % (b_ctl, from_low - b_ctl, own - b_ctl), 6)
        para("THIS IS NOT A LOWERING AND NOT R62.12's READING. The top is at ORCA's default thresholds for a band and is "
             "not tested; NOTE 15's step, the frequencies at the top and the single points at two levels come first. "
             "R62.12: \"It is read beside the held arm's fraction and never joined to it.\"", 6)
        last_para = ("%s (%s), read by cs6_d62q.py as its job left it. %s, in round %d; it is a band of this set-up between the "
                     "committed ends, and ORCA's files agree on the round that is read. On the band's own energy (def2-SVPD "
                     "through QMMM), the top as the band left it, not yet at TightOpt's two force thresholds and not tested: "
                     "the highest energy on the band, at geometry %d (O7-C8 %.3f A, C0-C12 %.3f A), lies %+.4f kcal/mol above "
                     "the band's own reactant end and %+.4f above the lowest free reactant of the design on record (%s); the "
                     "second is the design's. %d barrier(s) on the band are listed. Beside: the free control's E(TS) less the "
                     "lower of its R_IRC and R0, on its own optimisation energies at TightOpt, %.4f kcal/mol. This is not "
                     "R62.12's reading: NOTE 15's step, the frequencies at the top and the single points come first. By R62.13 "
                     "nothing here is quoted as a result on a design, and no design is kept or dropped."
                     % (step, design, ended, nr, top, dist(xyz[7], xyz[8]), dist(xyz[0], xyz[12]), own, from_low, lowest[1], len(rs), b_ctl))
    say()
    say("6. WHAT COMES NEXT, AS COMMITTED")
    if converged:
        para("NOTE 15, 4 a: \"Every band of d62q whose output holds ORCA's lines \"THE NEB OPTIMIZATION HAS CONVERGED\" and "
             "\"ORCA TERMINATED NORMALLY\", whatever its energies, each in the same way.\" This band's output holds both. "
             "The step's inputs are built from this band's committed path and committed before they run (NOTE 15, 4 f).", 3)
    else:
        para("NOTE 15, 4 a: \"A band that does not converge gets no step; NOTE 13, section 5, 2, stands for it.\" NOTE 13, "
             "section 5: a band that the scheduler stops at its 168 hours, or that ends at ORCA's limit of rounds "
             "unconverged, can be taken up again from its last written path; \"that would be a dated note of its own, with "
             "its inputs committed before it runs.\"", 3)
    say()
    para(last_para)

    with open(a.result, "w") as f:
        f.write("\n".join(OUT) + "\n")
    with open(a.tsv, "w") as f:
        f.write("\t".join(["step", "design", "ended", "round_read", "geometry", "kind", "highest", "orca_climbing_image",
                           "e_less_reactant_end_Eh", "e_less_reactant_end_kcal", "e_Eh", "distance_Bohr", "O7_C8_A", "C0_C12_A",
                           "centroid_from_reactant_end_A", "nearest_sphere_A", "shortest_distance_A"]) + "\n")
        for row in tsv:
            f.write("\t".join(row) + "\n")
    print("\n".join(OUT))


if __name__ == "__main__":
    main()
