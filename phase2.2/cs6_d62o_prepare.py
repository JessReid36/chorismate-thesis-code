#!/usr/bin/env python3
"""cs6_d62o_prepare.py - forms the inputs of the folder d62o/ of STAGE 6, DIAGNOSTIC 62: the reactant of each design in
the FREE ARM, BEGUN FROM THE FRAME-42436 R, where the search placed the spheres and D56 measured the lowering, beside
round 2's free reactants, which begin from the free control's relaxed reactant (STAGE6_DIAGNOSTIC62_20261130.txt,
section 0, item 18). A dated addition, described in STAGE6_DIAGNOSTIC62_NOTE6_20261207.txt.

   python3 cs6_d62o_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6, designs=DESIGNS) -> {path relative to d62o/: text}

Python 3.6, standard library, deterministic. It forms no number and no protocol line. A step Fo_<tag>_R0 is round 2's
committed free step F_<tag>_R0 of the same design in everything but the 24 atoms of its start:

   job.inp            the committed d62r/F_<tag>_R0/job.inp, byte for byte (through QMMM, every atom active, moved in
                      Cartesians, ORCA's TightOpt thresholds, the working level)
   site.ORCAFF.prms   the committed d62r/F_<tag>_R0/site.ORCAFF.prms, byte for byte (that of 1a)
   start.xyz          the committed d62/A_<tag>_R/combined.xyz, which ran in 1a, under a new comment line: the 24 atoms
                      of the frame-42436 R as D56 has them, then the design's spheres where D56 has them. The 24 atom
                      lines must be, line for line, those of d62/F_R0/start.xyz, the start of the free control; the
                      sphere lines must be those of round 2's start
   single points      round 2's six (d62r/sp_templates/, d62r/charges/<tag>.pc), byte for byte
   the job scripts    d62r's job_FN<nn>.pbs with the job's name, log, folder and step exchanged
   submit.sh          d62r's with the folder, the jobs and their number exchanged
   the in-job program cs6_d62_stage4.py, read from beside this file; it must be the one pinned here and d62r's own

Every committed file read is first checked against the INPUT_CHECKSUMS.sha256 of its folder, and the two lists
themselves against the sha256 pinned here.
"""
import hashlib, os, sys

NOTE = "STAGE6_DIAGNOSTIC62_NOTE6_20261207.txt"
DIR = "d62o"
PIN_STAGE4 = "e806d24eb7c436738e602686c509a2fc687051edc558795e111bc63038e30275"
PIN_D62 = "32726d179bcee8fdf841bab5007cd44d72d2a1f5fc3677ad571d2334ef968d30"       # d62/INPUT_CHECKSUMS.sha256, as committed
PIN_D62R = "abfdd752982ffe79ff3791b6fa78234c10ee45cc6f18123b49ed2a8d21a3ccfe"      # d62r/INPUT_CHECKSUMS.sha256, as committed
STAGE4 = "cs6_d62_stage4.py"
W_HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
NSUB = 24
DESIGNS = (("n03", "S_n03_k1"), ("n06", "S_n06_k1"), ("n10", "S_n10_k1"))       # tag, D56's name
CTL_START = "F_R0/start.xyz"                                                    # the free control's committed start, in d62
SP_TEMPLATES = ("q_sv_di", "q_sv_mo", "q_tz_di", "q_tz_mo", "sv_ctl", "tz_ctl")
R2_COMMENT = ("# Stage 6 DIAGNOSTIC 62, round 2 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2r; STAGE6_DIAGNOSTIC62_NOTE5_20261207.txt). "
              "Job %s. Its steps, in order: %s, its six single points.")
MY_COMMENT = ("# Stage 6 DIAGNOSTIC 62, the free arm begun from the frame's R (%s; the form is round 2's). "
              "Job %s. Its steps, in order: %s, its six single points.")


def sha_b(b):
    return hashlib.sha256(b).hexdigest()


def rd(p):
    with open(p, "rb") as f:
        return f.read().decode()


def once(text, old, new, n=1):
    assert text.count(old) == n, "expected %d of %r, found %d" % (n, old, text.count(old))
    return text.replace(old, new)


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


def job_name(tag):
    n = "cm62fo_%s" % tag
    assert len(n) <= 10, n
    return n


def build(S6, designs=DESIGNS, facts=None):
    want = {}
    for folder, pin in (("d62", PIN_D62), ("d62r", PIN_D62R)):
        p = os.path.join(S6, folder, "INPUT_CHECKSUMS.sha256")
        assert sha_b(rd(p).encode()) == pin, "%s/INPUT_CHECKSUMS.sha256 is not the committed list this program was written for" % folder
        want[folder] = sums(p)

    def committed(folder, rel):
        t = rd(os.path.join(S6, folder, rel))
        assert want[folder].get(rel) == sha_b(t.encode()), "%s/%s is not the committed input (INPUT_CHECKSUMS.sha256)" % (folder, rel)
        return t

    here = os.path.dirname(os.path.abspath(__file__))
    stage4 = rd(os.path.join(here, STAGE4))
    assert sha_b(stage4.encode()) == PIN_STAGE4, "%s beside this program is not the in-job program this program was written for" % STAGE4
    assert committed("d62r", STAGE4) == stage4, "d62r/%s is not the in-job program beside this program" % STAGE4

    ctl0 = committed("d62", CTL_START).rstrip("\n").split("\n")
    assert int(ctl0[0].split()[0]) == NSUB and len(ctl0) == 2 + NSUB, "d62/%s does not hold 24 atoms" % CTL_START
    frame = ctl0[2:]
    assert all(len(a.split()) == 4 for a in frame)

    F = {}
    steps, jobs = [], []
    forms = set()
    for tag, name in designs:
        old, s = "F_%s_R0" % tag, "Fo_%s_R0" % tag
        oldJ, J = "FN%s" % tag[1:], "FO%s" % tag[1:]
        pc_t = committed("d62r", "charges/%s.pc" % tag)
        pc = read_pc(pc_t)
        comb = committed("d62", "A_%s_R/combined.xyz" % tag).rstrip("\n").split("\n")
        assert int(comb[0].split()[0]) == NSUB + len(pc) and len(comb) == 2 + NSUB + len(pc), "d62/A_%s_R/combined.xyz does not hold 24 atoms and D56's %d spheres" % (tag, len(pc))
        atoms, sph = comb[2:2 + NSUB], comb[2 + NSUB:]
        assert atoms == frame, "the 24 atoms of d62/A_%s_R/combined.xyz are not, line for line, the start of the free control (d62/%s)" % (tag, CTL_START)
        assert sph == [sphere_line(p) for q, p in pc], "the spheres of d62/A_%s_R are not where D56's charge file has them" % tag
        r2 = committed("d62r", old + "/start.xyz").rstrip("\n").split("\n")
        assert r2[0] == comb[0] and r2[2 + NSUB:] == sph and len(r2) == len(comb), "round 2's start of %s does not hold these spheres" % old
        inp = committed("d62r", old + "/job.inp")
        forms.add(inp)
        prms = committed("d62r", old + "/site.ORCAFF.prms")
        assert prms == committed("d62", "A_%s_R/site.ORCAFF.prms" % tag), "round 2's force-field file of %s is not that of 1a" % old
        F[s + "/job.inp"] = inp
        F[s + "/site.ORCAFF.prms"] = prms
        F[s + "/start.xyz"] = "%s\n%s start (%s): the 24 atoms of the frame-42436 R as D56 has them (d62/A_%s_R/combined.xyz; line for line the start of the free control, d62/%s), then the %d spheres of %s where D56 has them\n" % (
            comb[0], s, NOTE, tag, CTL_START, len(pc), name) + "".join("%s\n" % a for a in atoms) + "".join("%s\n" % x for x in sph)
        F["charges/%s.pc" % tag] = pc_t
        steps.append((s, "free", "min", "-", "yes", J, tag))
        jobs.append((J, s))
        # the job script: round 2's, with the name, the log, the folder and the step exchanged
        t = committed("d62r", "job_%s.pbs" % oldJ)
        t = once(t, "#PBS -N cm62f_%s\n" % tag, "#PBS -N %s\n" % job_name(tag))
        t = once(t, "/d62r/job_%s.pbs.out\n" % oldJ, "/%s/job_%s.pbs.out\n" % (DIR, J))
        t = once(t, R2_COMMENT % (oldJ, old), MY_COMMENT % (NOTE, J, s))
        t = once(t, "W=%s/d62r\n" % W_HPC, "W=%s/%s\n" % (W_HPC, DIR))
        t = once(t, ".running_%s" % oldJ, ".running_%s" % J, 3)
        t = once(t, 'echo "job=%s ' % oldJ, 'echo "job=%s ' % J)
        t = once(t, 'step %s\npoints %s\nquit "every step of %s passed" 0\n' % (old, old, oldJ), 'step %s\npoints %s\nquit "every step of %s passed" 0\n' % (s, s, J))
        assert oldJ not in t and "d62r" not in t and old not in t and "NOTE5" not in t and '"$W/%s"' % STAGE4 in t
        F["job_%s.pbs" % J] = t
        if facts is not None:
            X = [tuple(float(v) for v in a.split()[1:4]) for a in atoms]
            near = min((dist(p, x), "%s%d" % (atoms[k].split()[0], k), q) for q, p in pc for k, x in enumerate(X))
            X2 = [tuple(float(v) for v in a.split()[1:4]) for a in r2[2:2 + NSUB]]
            far = max((dist(X[k], X2[k]), "%s%d" % (atoms[k].split()[0], k)) for k in range(NSUB))
            facts.append((s, name, len(pc), near, old, far))
    assert len(forms) == 1, "round 2's free form is not one text over the designs"
    for tn in SP_TEMPLATES:
        F["sp_templates/%s.inp" % tn] = committed("d62r", "sp_templates/%s.inp" % tn)
    F["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\tdesign\n" + "".join("\t".join(s) + "\n" for s in steps)
    F[STAGE4] = stage4
    # submit.sh: round 2's, with the folder, the jobs and their number exchanged
    t = committed("d62r", "submit.sh")
    t = once(t, "# submit.sh - submit the 6 jobs of round 2 of DIAGNOSTIC 62 (d62r; STAGE6_DIAGNOSTIC62_NOTE5_20261207.txt): FN03 HN03 FN06 HN06 FN10 HN10, each once.\n# Run on hpc1 by block Q4.",
             "# submit.sh - submit the %d jobs of the free arm begun from the frame's R, DIAGNOSTIC 62 (%s; %s): %s, each once.\n# Run on hpc1 by block O4." % (
                 len(jobs), DIR, NOTE, " ".join(j[0] for j in jobs)))
    t = once(t, "sub FN03\nsub HN03\nsub FN06\nsub HN06\nsub FN10\nsub HN10\n", "".join("sub %s\n" % j[0] for j in jobs))
    t = once(t, '") of 6"\n', '") of %d"\n' % len(jobs))
    t = once(t, "d62r", DIR, 4)
    assert "FN0" not in t and "HN0" not in t and "NOTE5" not in t
    F["submit.sh"] = t
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (sha_b(F[p].encode()), p) for p in sorted(F))
    return F


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: python3 cs6_d62o_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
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
    for s, name, n, near, old, far in facts:
        print("%s: %s, %d spheres round the frame-42436 R, the start of the free control; at this start the nearest sphere stands %.3f A from an atom (%s; its charge %+.2f e). It differs from round 2's %s in the 24 atom lines of its start alone (the atom that lies furthest from its place there: %.3f A, %s)" % (
            s, name, n, near[0], near[1], near[2], old, far[0], far[1]))
    print("INPUT_CHECKSUMS.sha256 sha256 %s" % sha_b(F["INPUT_CHECKSUMS.sha256"].encode()))


if __name__ == "__main__":
    main()
