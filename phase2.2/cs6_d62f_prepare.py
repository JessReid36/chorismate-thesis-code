#!/usr/bin/env python3
"""cs6_d62f_prepare.py - forms the inputs of the folder d62f/ of STAGE 6, DIAGNOSTIC 62: ROUND 3, PART 2c, ITS FIRST PART
(STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2c; STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt, A1.2 and A1.3 e;
STAGE6_DIAGNOSTIC62_AMENDMENT2_20261209.txt, A2.2). Described in STAGE6_DIAGNOSTIC62_NOTE12_20261216.txt.

   python3 cs6_d62f_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6, designs=DESIGNS) -> {path relative to d62f/: text}

Python 3.6, standard library, deterministic. It forms no number that is read and no protocol line of its own: every
geometry, sphere, charge and input line is taken from a committed file.

THE FREE CONTROL'S CHAIN, BROUGHT TO ORCA'S TIGHTOPT THRESHOLDS (A1.3 e), as cs6_d62t_prepare.py brought the held one:
   Ft_ts        job.inp is d62/F_ts/job.inp with the line "  Convergence tight" put into its %geom block after
                "  MaxIter 1000"; start.xyz is d62/F_ts/job.xyz, byte for byte
   Ft_tsfreq    job.inp is d62/F_tsfreq/job.inp, unchanged (its start.xyz is written in the job, from Ft_ts)
   Ft_rirc      job.inp is d62/F_rirc/job.inp with "TightSCF Opt" made "TightSCF TightOpt" (the text d62t/Ft_R0 ran);
                start.xyz is d62/F_rirc/job.xyz, byte for byte
   Ft_rircfreq  job.inp is d62/F_rircfreq/job.inp, unchanged (its start.xyz is written in the job, from Ft_rirc)
   Ft_pirc      job.inp is d62/F_pirc/job.inp with "TightSCF Opt" made "TightSCF TightOpt"; start.xyz is
                d62/F_pirc/job.xyz, byte for byte
   the four single-point templates of the control are d62's. The IRC is not formed (NOTE 12, section 4).

EACH DESIGN'S TWO FREE ENDS ("its two ends relaxed free, each begun from the minimised end of the free control's own
path (1e) on that side"):
   F_<tag>_rirc  job.inp and site.ORCAFF.prms are round 2's committed d62r/F_<tag>_R0 files, byte for byte (through
                 QMMM, every atom active, moved in Cartesians, TightOpt, the working level); start.xyz is the 24 atoms
                 of d62/F_rirc/job.xyz as ORCA wrote them, as they lie, then the design's spheres where D56 has them
                 (the sphere lines of round 2's start)
   F_<tag>_pirc  the same with the 24 atoms of d62/F_pirc/job.xyz
   single points round 2's six (d62r/sp_templates/, d62r/charges/<tag>.pc), byte for byte

THE TEXT'S CONDITION FOR NOT RUNNING A REACTANT END AGAIN is looked at here, on committed geometries: "If the free
control's reactant end is the reactant of 1c (every atom within 0.01 A), the design's reactant of 2r is that end and is
not run again." The 24 atoms of d62/F_rirc/job.xyz are set against those of d62/F_R0/job.xyz as they lie. If every atom
were within 0.01 A this program would stop, because it forms reactant ends; the distance is printed.

The job scripts are round 2's d62r/job_FN03.pbs with the job's name, log, folder and steps exchanged; submit.sh is
round 2's with the folder, the jobs and their number exchanged; the in-job program is round 2's committed
d62r/cs6_d62_stage4.py, byte for byte, and must be the one pinned here.

Every committed file read is first checked: inputs against the INPUT_CHECKSUMS.sha256 of their folder, last geometries
against d62/OUTPUTS.sha256 and against the sha256 their in-job record holds (which must say PASS), and the lists
themselves against the sha256 pinned here.
"""
import hashlib, os, sys

NOTE = "STAGE6_DIAGNOSTIC62_NOTE12_20261216.txt"
DIR = "d62f"
PIN_STAGE4 = "e806d24eb7c436738e602686c509a2fc687051edc558795e111bc63038e30275"
PIN_D62 = "32726d179bcee8fdf841bab5007cd44d72d2a1f5fc3677ad571d2334ef968d30"       # d62/INPUT_CHECKSUMS.sha256, as committed
PIN_D62_OUT = "77c2142ce11849989e139c5bd460f5cb6672232c628d30ca7ae5362c3134d7ff"   # d62/OUTPUTS.sha256, as committed
PIN_D62R = "abfdd752982ffe79ff3791b6fa78234c10ee45cc6f18123b49ed2a8d21a3ccfe"      # d62r/INPUT_CHECKSUMS.sha256, as committed
PIN_D62T = "76abf977e3a71e43811042647ca135e40e6d91258764c2a29f85d0080f59086f"      # d62t/INPUT_CHECKSUMS.sha256, as committed
STAGE4 = "cs6_d62_stage4.py"
W_HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
NSUB = 24
SAME_END = 0.01                                                                 # A, the text's "every atom within 0.01 A"
DESIGNS = (("n03", "S_n03_k1"), ("n06", "S_n06_k1"), ("n10", "S_n10_k1"))       # tag, D56's name
# the free control's chain: step, kind, from, single points, job, the step of d62 it replaces
CONTROL = (("Ft_ts", "ts", "-", "yes", "FTT", "F_ts"),
           ("Ft_tsfreq", "freq", "Ft_ts", "no", "FTT", "F_tsfreq"),
           ("Ft_rirc", "min", "-", "yes", "FQT", "F_rirc"),
           ("Ft_rircfreq", "freq", "Ft_rirc", "no", "FQT", "F_rircfreq"),
           ("Ft_pirc", "min", "-", "yes", "FPT", "F_pirc"))
# the control's jobs: job, its steps in the words of the comment, its steps in the words of the job script
CONTROL_JOBS = (("FTT", "Ft_ts, its four single points, Ft_tsfreq", "step Ft_ts\npoints Ft_ts\nstep Ft_tsfreq\n"),
                ("FQT", "Ft_rirc, its four single points, Ft_rircfreq", "step Ft_rirc\npoints Ft_rirc\nstep Ft_rircfreq\n"),
                ("FPT", "Ft_pirc, its four single points", "step Ft_pirc\npoints Ft_pirc\n"))
# a design's two ends: the last part of the step's name, the letter of its job, the control's minimised end in d62
ENDS = (("rirc", "R", "F_rirc"), ("pirc", "P", "F_pirc"))
CTL_SPS = ("sv_di", "sv_mo", "tz_di", "tz_mo")
DESIGN_SPS = ("q_sv_di", "q_sv_mo", "q_tz_di", "q_tz_mo", "sv_ctl", "tz_ctl")
OLD_JOB, OLD_STEP, OLD_NAME = "FN03", "F_n03_R0", "cm62f_n03"                    # round 2's job script that is the form
R2_COMMENT = ("# Stage 6 DIAGNOSTIC 62, round 2 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2r; STAGE6_DIAGNOSTIC62_NOTE5_20261207.txt). "
              "Job %s. Its steps, in order: %s, its six single points.")
MY_COMMENT = "# Stage 6 DIAGNOSTIC 62, round 3, 2c, first part (STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2c; %s). Job %s. Its steps, in order: %s."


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


def record(path):
    return dict(l.split("=", 1) for l in rd(path).split("\n") if "=" in l)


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


def places(lines):
    return [tuple(float(v) for v in a.split()[1:4]) for a in lines]


def build(S6, designs=DESIGNS, facts=None):
    want = {}
    for folder, name, pin in (("d62", "INPUT_CHECKSUMS.sha256", PIN_D62), ("d62out", "OUTPUTS.sha256", PIN_D62_OUT),
                              ("d62r", "INPUT_CHECKSUMS.sha256", PIN_D62R), ("d62t", "INPUT_CHECKSUMS.sha256", PIN_D62T)):
        real = "d62" if folder == "d62out" else folder
        p = os.path.join(S6, real, name)
        assert sha_b(rd(p).encode()) == pin, "%s/%s is not the committed list this program was written for" % (real, name)
        want[folder] = sums(p)

    def committed(folder, rel):
        t = rd(os.path.join(S6, folder, rel))
        assert want[folder].get(rel) == sha_b(t.encode()), "%s/%s is not the committed input (INPUT_CHECKSUMS.sha256)" % (folder, rel)
        return t

    def last_geometry(step):
        """the committed last geometry of a free step of d62: 24 atoms, the file its in-job record and d62's list of outputs hold"""
        t = rd(os.path.join(S6, "d62", step, "job.xyz"))
        r = record(os.path.join(S6, "d62", step, "STAGE_RESULT.txt"))
        h = sha_b(t.encode())
        assert r.get("status") == "PASS" and r.get("xyz_sha256") == h, "d62/%s/job.xyz is not the geometry its in-job record holds, or that record does not say PASS" % step
        assert want["d62out"].get("%s/job.xyz" % step) == h, "d62/%s/job.xyz is not the collected output (d62/OUTPUTS.sha256)" % step
        L = t.rstrip("\n").split("\n")
        assert L[0].split() == [str(NSUB)] and len(L) == 2 + NSUB and all(len(a.split()) == 4 for a in L[2:]), "d62/%s/job.xyz does not hold 24 atoms" % step
        return t, L[2:]

    stage4 = committed("d62r", STAGE4)
    assert sha_b(stage4.encode()) == PIN_STAGE4, "d62r/%s is not the in-job program this program was written for" % STAGE4

    F = {}
    steps, jobs = [], []

    # the free control's chain at TightOpt
    geo = {}
    for s, kind, src, sp, J, old in CONTROL:
        inp = committed("d62", "%s/job.inp" % old)
        if kind == "ts":
            assert "Convergence" not in inp
            inp = once(inp, "  MaxIter 1000\n", "  MaxIter 1000\n  Convergence tight\n")
        elif kind == "min":
            inp = once(inp, "TightSCF Opt\n", "TightSCF TightOpt\n")
            assert inp == committed("d62t", "Ft_R0/job.inp"), "d62/%s/job.inp with TightOpt is not the text d62t/Ft_R0 ran" % old
        F["%s/job.inp" % s] = inp
        if kind != "freq":
            F["%s/start.xyz" % s], geo[old] = last_geometry(old)
        steps.append((s, "free", kind, src, sp, J, "-"))
    assert F["Ft_tsfreq/job.inp"] == F["Ft_rircfreq/job.inp"], "the two free frequency inputs of d62 are not one text"
    for tn in CTL_SPS:
        F["sp_templates/%s.inp" % tn] = committed("d62", "sp_templates/%s.inp" % tn)
        assert committed("d62t", "sp_templates/%s.inp" % tn) == F["sp_templates/%s.inp" % tn]

    # the text's condition on the reactant end, on committed geometries
    r0 = last_geometry("F_R0")[1]
    assert [a.split()[0] for a in r0] == [a.split()[0] for a in geo["F_rirc"]]
    apart = max((dist(p, q), "%s%d" % (r0[k].split()[0], k)) for k, (p, q) in enumerate(zip(places(geo["F_rirc"]), places(r0))))
    assert apart[0] > SAME_END, ("every atom of d62/F_rirc lies within %.2f A of d62/F_R0 (the furthest %.4f A): by the text the design's reactant of 2r is then "
                                 "its reactant end and is not run again. This program forms reactant ends and stops here." % (SAME_END, apart[0]))
    if facts is not None:
        facts.append(("condition", apart))

    # each design's two free ends
    forms = set()
    job_form = committed("d62r", "job_%s.pbs" % OLD_JOB)
    for tag, name in designs:
        r2 = "F_%s_R0" % tag
        pc_t = committed("d62r", "charges/%s.pc" % tag)
        pc = read_pc(pc_t)
        st2 = committed("d62r", r2 + "/start.xyz").rstrip("\n").split("\n")
        assert st2[0].split() == [str(NSUB + len(pc))] and len(st2) == 2 + NSUB + len(pc), "round 2's start of %s does not hold 24 atoms and D56's %d spheres" % (r2, len(pc))
        sph = st2[2 + NSUB:]
        assert sph == [sphere_line(p) for q, p in pc], "the spheres of round 2's %s are not where D56's charge file has them" % r2
        assert st2[2:2 + NSUB] == r0, "the 24 atoms of round 2's start of %s are not, line for line, d62/F_R0's last geometry" % r2
        inp = committed("d62r", r2 + "/job.inp")
        forms.add(inp)
        prms = committed("d62r", r2 + "/site.ORCAFF.prms")
        assert prms == committed("d62", "A_%s_R/site.ORCAFF.prms" % tag), "round 2's force-field file of %s is not that of 1a" % r2
        F["charges/%s.pc" % tag] = pc_t
        for last, letter, ctl in ENDS:
            s = "F_%s_%s" % (tag, last)
            J = "F%s%s" % (letter, tag[1:])
            atoms = geo[ctl]
            F[s + "/job.inp"] = inp
            F[s + "/site.ORCAFF.prms"] = prms
            F[s + "/start.xyz"] = "%d\n%s start (%s): the 24 atoms of d62/%s/job.xyz as ORCA wrote them, then the %d spheres of %s where D56 has them\n" % (
                NSUB + len(pc), s, NOTE, ctl, len(pc), name) + "".join("%s\n" % a for a in atoms) + "".join("%s\n" % x for x in sph)
            steps.append((s, "free", "min", "-", "yes", J, tag))
            jobs.append((J, "%s, its six single points" % s, "step %s\npoints %s\n" % (s, s)))
            if facts is not None:
                X = places(atoms)
                near = min((dist(p, x), "%s%d" % (atoms[k].split()[0], k), q) for q, p in pc for k, x in enumerate(X))
                facts.append((s, name, len(pc), ctl, near))
    assert len(forms) == 1, "round 2's free form is not one text over the designs"
    for tn in DESIGN_SPS:
        F["sp_templates/%s.inp" % tn] = committed("d62r", "sp_templates/%s.inp" % tn)
    assert F["sp_templates/sv_ctl.inp"] == F["sp_templates/sv_di.inp"] and F["sp_templates/tz_ctl.inp"] == F["sp_templates/tz_di.inp"], \
        "a design's run without charges is not the control's own dianion form"

    F["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\tdesign\n" + "".join("\t".join(s) + "\n" for s in steps)
    F[STAGE4] = stage4
    jobs = list(CONTROL_JOBS) + jobs
    for J, words, lines in jobs:
        t = once(job_form, "#PBS -N %s\n" % OLD_NAME, "#PBS -N %s\n" % job_name(J))
        t = once(t, "/d62r/job_%s.pbs.out\n" % OLD_JOB, "/%s/job_%s.pbs.out\n" % (DIR, J))
        t = once(t, R2_COMMENT % (OLD_JOB, OLD_STEP), MY_COMMENT % (NOTE, J, words))
        t = once(t, "W=%s/d62r\n" % W_HPC, "W=%s/%s\n" % (W_HPC, DIR))
        t = once(t, ".running_%s" % OLD_JOB, ".running_%s" % J, 3)
        t = once(t, 'echo "job=%s ' % OLD_JOB, 'echo "job=%s ' % J)
        t = once(t, 'step %s\npoints %s\nquit "every step of %s passed" 0\n' % (OLD_STEP, OLD_STEP, OLD_JOB), '%squit "every step of %s passed" 0\n' % (lines, J))
        assert OLD_JOB not in t and "d62r" not in t and OLD_STEP not in t and "NOTE5" not in t and '"$W/%s"' % STAGE4 in t
        F["job_%s.pbs" % J] = t
    assert len(set(job_name(j[0]) for j in jobs)) == len(jobs)
    t = committed("d62r", "submit.sh")
    t = once(t, "# submit.sh - submit the 6 jobs of round 2 of DIAGNOSTIC 62 (d62r; STAGE6_DIAGNOSTIC62_NOTE5_20261207.txt): FN03 HN03 FN06 HN06 FN10 HN10, each once.\n# Run on hpc1 by block Q4.",
             "# submit.sh - submit the %d jobs of round 3, 2c, first part, of DIAGNOSTIC 62 (%s; %s): %s, each once.\n# Run on hpc1 by block F4." % (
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
        sys.exit("usage: python3 cs6_d62f_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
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
    for s, kind, src, sp, J, old in CONTROL:
        if kind != "freq":
            print("%s: starts from the committed last geometry of d62/%s (sha256 %s...)" % (s, old, sha_b(F["%s/start.xyz" % s].encode())[:12]))
    for f in facts:
        if f[0] == "condition":
            print("the text's condition: the atom of d62/F_rirc that lies furthest from its place in d62/F_R0 lies %.4f A away (%s); the limit is %.2f A, so the reactant ends are formed" % (
                f[1][0], f[1][1], SAME_END))
        else:
            s, name, n, ctl, near = f
            print("%s: %s, %d spheres round the last geometry of d62/%s; at this start the nearest sphere stands %.3f A from an atom (%s; its charge %+.2f e)" % (
                s, name, n, ctl, near[0], near[1], near[2]))
    print("INPUT_CHECKSUMS.sha256 sha256 %s" % sha_b(F["INPUT_CHECKSUMS.sha256"].encode()))


if __name__ == "__main__":
    main()
