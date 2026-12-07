#!/usr/bin/env python3
"""cs6_d62r_prepare.py - forms the inputs of ROUND 2 of STAGE 6, DIAGNOSTIC 62 (the folder d62r/): the reactant of each
design in each arm, begun from the control's relaxed reactant of that arm (STAGE6_DIAGNOSTIC62_20261130.txt, section 3,
2r, and section 0, item 18), with ORCA's TightOpt thresholds (STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt, A1.2).
Described in STAGE6_DIAGNOSTIC62_NOTE5_20261207.txt.

   python3 cs6_d62r_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6, designs=DESIGNS) -> {path relative to d62r/: text}

Python 3.6, standard library, deterministic. It forms no number: every geometry, sphere, charge and protocol line is
taken from a committed file, and a design is named by its tag and D56's name alone, so that another design D56 holds
(one of the second search) goes through unchanged if its 1a files are committed (the text, section 11).

   held arm  H_<tag>_R0  job.inp is d62/H_R0/job.inp with "QMMM Opt" made "QMMM TightOpt" (the control's own form, the
                         anchors 4, 15 and 23 named to ORCA's optimiser); start.xyz is the 24 atoms of d62/H_R0/job.xyz
                         as ORCA wrote them, then the design's spheres
   free arm  F_<tag>_R0  job.inp is the committed relax/S6-10/R_opt/job.inp (a free reactant with spheres, moved in
                         Cartesians, every atom active) with its level made the working level, "Opt" made "TightOpt"
                         and its geometry file named start.xyz; start.xyz is the 24 atoms of d62/F_R0/job.xyz as ORCA
                         wrote them, as they lie, then the design's spheres
   the spheres           where D56 has them: the sphere lines of the committed d62/A_<tag>_R/combined.xyz, which ran in
                         1a, and its site.ORCAFF.prms; both must agree with D56's pc.pc for that design
   single points         after each optimisation, six (the text, section 2): D56's committed inputs for the dianion and
                         the monoanion with the charges (sp_templates/q_*.inp, with charges/<tag>.pc) and for the
                         dianion without them (sp_templates/*_ctl.inp), at both levels
The job scripts are d62's job_HRI.pbs with the job's name, log, folder, in-job program and steps exchanged; the in-job
program is cs6_d62_stage4.py, read from beside this file and required to be the one pinned here.

Every committed file read is first checked: d62/INPUT_CHECKSUMS.sha256, d56/INPUT_CHECKSUMS.sha256 and
relax/INPUT_CHECKSUMS.sha256 for the inputs; each last geometry against the sha256 its in-job record holds, and that
record must say PASS.
"""
import hashlib, os, sys

NOTE = "STAGE6_DIAGNOSTIC62_NOTE5_20261207.txt"
DIR = "d62r"
PIN_STAGE4 = "e806d24eb7c436738e602686c509a2fc687051edc558795e111bc63038e30275"
STAGE4 = "cs6_d62_stage4.py"
W_HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
NSUB = 24
WORKING = "! CAM-B3LYP D3BJ def2-SVPD def2/J RIJCOSX TightSCF"
DESIGNS = (("n03", "S_n03_k1"), ("n06", "S_n06_k1"), ("n10", "S_n10_k1"))       # tag, D56's name
ARMS = (("F", "free", "F_R0"), ("H", "held", "H_R0"))                            # letter, arm, the control's reactant in d62
# the single points of a design: name in sp_templates/, D56's committed input it is (design name put in for %s)
SP_TEMPLATES = (("q_sv_di", "SV_%s_di_R"), ("q_sv_mo", "SV_%s_mo_R"), ("q_tz_di", "TZ_%s_di_R"), ("q_tz_mo", "TZ_%s_mo_R"),
                ("sv_ctl", "SV_C_ctl_R"), ("tz_ctl", "TZ_C_ctl_R"))
FREE_FORM = "relax/S6-10/R_opt/job.inp"


def sha_b(b):
    return hashlib.sha256(b).hexdigest()


def rd(p):
    with open(p, "rb") as f:
        return f.read().decode()


def once(text, old, new, n=1):
    assert text.count(old) == n, "expected %d of %r, found %d" % (n, old, text.count(old))
    return text.replace(old, new)


def record(path):
    return dict(l.split("=", 1) for l in rd(path).split("\n") if "=" in l)


def sums(path):
    return dict((l.split()[1], l.split()[0]) for l in rd(path).split("\n") if l.strip())


def read_pc(text):
    L = [l.split() for l in text.split("\n") if l.strip()]
    n = int(L[0][0])
    assert len(L) == n + 1 and all(len(r) == 4 for r in L[1:]), "a charge file is not in D56's form"
    return [(float(r[0]), (float(r[1]), float(r[2]), float(r[3]))) for r in L[1:]]


def sphere_line(p):
    return "N%17.8f%15.8f%15.8f" % p               # as cs6_d62_prepare.py wrote the spheres of 1a


def dist(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def job_name(J):
    n = "cm62%s_%s" % (J[0].lower(), J[1:].lower())
    assert len(n) <= 10, n
    return n


def build(S6, designs=DESIGNS, facts=None):
    D, D56, RX = os.path.join(S6, "d62"), os.path.join(S6, "d56"), os.path.join(S6, "relax")
    want = {"d62": sums(os.path.join(D, "INPUT_CHECKSUMS.sha256")), "d56": sums(os.path.join(D56, "INPUT_CHECKSUMS.sha256")),
            "relax": sums(os.path.join(RX, "INPUT_CHECKSUMS.sha256"))}

    def committed(folder, rel):
        t = rd(os.path.join(S6, folder, rel))
        assert want[folder].get(rel) == sha_b(t.encode()), "%s/%s is not the committed input (INPUT_CHECKSUMS.sha256)" % (folder, rel)
        return t

    def last_atoms(step):
        """the 24 atom lines of the control's relaxed reactant, as ORCA wrote them"""
        t = rd(os.path.join(D, step, "job.xyz"))
        r = record(os.path.join(D, step, "STAGE_RESULT.txt"))
        assert r.get("status") == "PASS" and r.get("xyz_sha256") == sha_b(t.encode()), "d62/%s/job.xyz is not the geometry its in-job record holds, or that record does not say PASS" % step
        L = t.split("\n")
        assert int(L[0].split()[0]) >= NSUB and len(L) >= 2 + NSUB
        A = L[2:2 + NSUB]
        assert all(len(a.split()) == 4 for a in A)
        return A

    here = os.path.dirname(os.path.abspath(__file__))
    stage4 = rd(os.path.join(here, STAGE4))
    assert sha_b(stage4.encode()) == PIN_STAGE4, "%s beside this program is not the in-job program this program was written for" % STAGE4
    job_hri = committed("d62", "job_HRI.pbs")

    # the two forms
    held_inp = once(committed("d62", "H_R0/job.inp"), "QMMM Opt\n", "QMMM TightOpt\n")
    free_inp = committed("relax", FREE_FORM[len("relax/"):])
    free_inp = once(free_inp, "! B3LYP D3BJ def2-SVP def2/J RIJCOSX TightSCF QMMM Opt\n", WORKING + " QMMM TightOpt\n")
    free_inp = once(free_inp, "* xyzfile -2 1 combined.xyz\n", "* xyzfile -2 1 start.xyz\n")
    all24 = "  ActiveAtoms {%s} end\n" % " ".join(str(i) for i in range(NSUB))
    moving = [l for l in held_inp.split("\n") if l.startswith("  ActiveAtoms ")]
    assert len(moving) == 1
    # the free form is the held form but for the atoms that move and the anchors named to the optimiser
    assert free_inp == once(held_inp, moving[0] + "\n  OptRegion_FixedAtoms {4 15 23} end\n", all24), "the free form and the held form differ in more than the atoms that move"

    F = {}
    steps, jobs = [], []
    for tag, name in designs:
        pc_t = committed("d56", "SV_%s_di_R/pc.pc" % name)
        for run in ("SV_%s_mo_R", "TZ_%s_di_R", "TZ_%s_mo_R", "SV_%s_di_TS"):
            assert committed("d56", (run % name) + "/pc.pc") == pc_t, "D56's charge files of %s are not one text" % name
        pc = read_pc(pc_t)
        comb = committed("d62", "A_%s_R/combined.xyz" % tag).rstrip("\n").split("\n")
        assert int(comb[0].split()[0]) == NSUB + len(pc), "d62/A_%s_R/combined.xyz does not hold 24 atoms and D56's %d spheres" % (tag, len(pc))
        sph = comb[2 + NSUB:]
        assert sph == [sphere_line(p) for q, p in pc], "the spheres of d62/A_%s_R are not where D56's pc.pc has them" % tag
        assert committed("d62", "A_%s_TS/combined.xyz" % tag).rstrip("\n").split("\n")[2 + NSUB:] == sph
        prms = committed("d62", "A_%s_R/site.ORCAFF.prms" % tag)
        assert committed("d62", "A_%s_TS/site.ORCAFF.prms" % tag) == prms
        L = prms.split("\n")
        i = L.index("$atoms")
        rows = L[i + 2:i + 2 + int(L[i + 1].split()[0])]
        assert len(rows) == NSUB + len(pc) and all(abs(float(r.split()[2]) - q) < 1e-9 for r, (q, p) in zip(rows[NSUB:], pc)), "the charges of d62/A_%s_R/site.ORCAFF.prms are not D56's" % tag
        F["charges/%s.pc" % tag] = pc_t
        for letter, arm, ctl in ARMS:
            s = "%s_%s_R0" % (letter, tag)
            J = "%sN%s" % (letter, tag[1:])
            atoms = last_atoms(ctl)
            F[s + "/job.inp"] = held_inp if arm == "held" else free_inp
            F[s + "/site.ORCAFF.prms"] = prms
            F[s + "/start.xyz"] = "%d\n%s start (%s): the 24 atoms of d62/%s/job.xyz as ORCA wrote them, then the %d spheres of %s where D56 has them\n" % (
                NSUB + len(pc), s, NOTE, ctl, len(pc), name) + "".join("%s\n" % a for a in atoms) + "".join("%s\n" % x for x in sph)
            steps.append((s, arm, "min", "-", "yes", J, tag))
            jobs.append((J, s))
            if facts is not None:
                X = [tuple(float(v) for v in a.split()[1:4]) for a in atoms]
                near = min((dist(p, x), "%s%d" % (atoms[k].split()[0], k), q) for q, p in pc for k, x in enumerate(X))
                facts.append((s, name, len(pc), ctl, near))
    for tn, src in SP_TEMPLATES:
        if "%s" in src:
            texts = set(committed("d56", (src % name) + "/job.inp") for tag, name in designs)
            assert len(texts) == 1, "D56's inputs %s are not one text over the designs" % src
            t = texts.pop()
            assert '%pointcharges "pc.pc"\n' in t
        else:
            t = committed("d56", src + "/job.inp")
            assert "pointcharges" not in t
        assert t.rstrip("\n").split("\n")[-1] in ("* xyzfile -2 1 substrate.xyz", "* xyzfile -1 2 substrate.xyz")
        F["sp_templates/%s.inp" % tn] = t
    assert F["sp_templates/sv_ctl.inp"] == committed("d62", "sp_templates/sv_di.inp") and F["sp_templates/tz_ctl.inp"] == committed("d62", "sp_templates/tz_di.inp")
    F["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\tdesign\n" + "".join("\t".join(s) + "\n" for s in steps)
    F[STAGE4] = stage4
    for J, s in jobs:
        t = once(job_hri, "#PBS -N cm62h_ri\n", "#PBS -N %s\n" % job_name(J))
        t = once(t, "/d62/job_HRI.pbs.out\n", "/%s/job_%s.pbs.out\n" % (DIR, J))
        t = once(t, "# Stage 6 DIAGNOSTIC 62, round 1 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3). Job HRI. Its steps, in order: H_rirc.",
                 "# Stage 6 DIAGNOSTIC 62, round 2 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2r; %s). Job %s. Its steps, in order: %s, its six single points." % (NOTE, J, s))
        t = once(t, "W=%s/d62\n" % W_HPC, "W=%s/%s\n" % (W_HPC, DIR))
        t = once(t, ".running_HRI", ".running_%s" % J, 3)
        t = once(t, 'echo "job=HRI ', 'echo "job=%s ' % J)
        t = once(t, '"$W/cs6_d62_stage.py"', '"$W/%s"' % STAGE4)
        t = once(t, "the four single points on its last geometry", "the single points on its last geometry")
        t = once(t, 'step H_rirc\npoints H_rirc\nquit "every step of HRI passed" 0\n', 'step %s\npoints %s\nquit "every step of %s passed" 0\n' % (s, s, J))
        assert "HRI" not in t and "/d62/" not in t and "H_rirc" not in t
        F["job_%s.pbs" % J] = t
    F["submit.sh"] = SUBMIT % dict(note=NOTE, w=W_HPC, dir=DIR, n=len(jobs), jobs=" ".join(j[0] for j in jobs), subs="".join("sub %s\n" % j[0] for j in jobs))
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (sha_b(F[p].encode()), p) for p in sorted(F))
    return F


SUBMIT = """#!/bin/bash
# submit.sh - submit the %(n)d jobs of round 2 of DIAGNOSTIC 62 (%(dir)s; %(note)s): %(jobs)s, each once.
# Run on hpc1 by block Q4. None waits on another. A job that has a record is never submitted again; run again after a
# stop, it submits only what has no record.
set -u
cd %(w)s/%(dir)s || { echo "STOP: %(dir)s is not on hpc1"; exit 1; }
REC=%(w)s/%(dir)s_SUBMITTED.txt
sha256sum -c --quiet INPUT_CHECKSUMS.sha256 || { echo "STOP: an input of %(dir)s on hpc1 is not the committed one."; exit 1; }
idof() { if [ -s "$REC" ]; then grep "^$1 " "$REC" | cut -d' ' -f2 | tail -n 1; fi; }
sub() {   # job
  local id
  id="$(idof "$1")"
  if [ -n "$id" ]; then echo "$1 was submitted before as $id: not submitted again"; return 0; fi
  if [ -e "job_$1.pbs.out" ] || [ -e ".running_$1" ]; then echo "STOP: $1 has a log or a lock but no record of its submission. Tell Claude."; exit 1; fi
  id="$(qsub "job_$1.pbs" 2>&1 | tail -n 1)"
  case "$id" in [0-9]*) ;; *) echo "STOP: qsub did not return a job number for $1: $id. A job submitted before it stays submitted; run this again later and it submits only the rest."; exit 1 ;; esac
  echo "$1 $id" >> "$REC" || { echo "STOP: $1 was submitted as $id but its record could not be written. Do not run this again; tell Claude."; exit 1; }
  echo "$1 submitted: $id"
}
%(subs)secho "submitted: $(grep -c . "$REC") of %(n)d"
"""


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: python3 cs6_d62r_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
    S6, out = sys.argv[1], sys.argv[2]
    if os.path.exists(out) and os.listdir(out):
        sys.exit("STOP: %s is not empty" % out)
    facts = []
    try:
        F = build(S6, facts=facts)
    except (AssertionError, OSError) as e:
        sys.exit("STOP: %s" % e)
    for p in sorted(F):
        q = os.path.join(out, p)
        os.makedirs(os.path.dirname(q) or ".", exist_ok=True)
        with open(q, "wb") as f:
            f.write(F[p].encode())
    print("formed %d files of %s in %s" % (len(F), DIR, out))
    for s, name, n, ctl, near in facts:
        print("%s: %s, %d spheres round the last geometry of d62/%s; at this start the nearest sphere stands %.3f A from an atom (%s; its charge %+.2f e)" % (
            s, name, n, ctl, near[0], near[1], near[2]))
    print("INPUT_CHECKSUMS.sha256 sha256 %s" % sha_b(F["INPUT_CHECKSUMS.sha256"].encode()))


if __name__ == "__main__":
    main()
