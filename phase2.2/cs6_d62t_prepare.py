#!/usr/bin/env python3
"""cs6_d62t_prepare.py - forms the inputs of STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt, A1.3 (the folder d62t/) from
committed files of d62/: the control of DIAGNOSTIC 62 brought to ORCA's TightOpt thresholds.

   python3 cs6_d62t_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6) -> {path relative to d62t/: text}

Python 3.6, standard library, deterministic. It forms no geometry and no protocol line of its own:
   Ht_ts     job.inp is d62/H_ts/job.inp with the line "  Convergence tight" put into its %geom block after
             "  MaxIter 1000"; start.xyz is d62/H_ts/job.xyz, byte for byte
   Ht_pirc   job.inp is d62/H_pirc/job.inp with "QMMM Opt" made "QMMM TightOpt"; start.xyz is d62/H_pirc/job.xyz
   Ht_R0     job.inp is d62/H_R0/job.inp with "QMMM Opt" made "QMMM TightOpt"; start.xyz is d62/H_R0/job.xyz
   Ft_R0     job.inp is d62/F_R0/job.inp with "TightSCF Opt" made "TightSCF TightOpt"; start.xyz is d62/F_R0/job.xyz
   Ht_tsfreq job.inp is d62/H_tsfreq/job.inp, unchanged (its start.xyz is written in the job, from Ht_ts)
   Ht_R0freq job.inp is d62/H_rircfreq/job.inp, unchanged (its start.xyz is written in the job, from Ht_R0)
The held steps get d62's site.ORCAFF.prms; the four single-point templates are d62's; the job scripts are d62's
job_HRI.pbs with the job's name, log, folder, in-job program and steps exchanged; the in-job program is
cs6_d62_stage3.py, read from beside this file and required to be the one pinned here.

Every committed file read is first checked: d62/INPUT_CHECKSUMS.sha256 for the inputs; each last geometry against the
sha256 its in-job record holds, and that record must say PASS.
"""
import hashlib, os, sys

AMEND = "STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt"
DIR = "d62t"
PIN_STAGE3 = "b6f0612530a607ee6e354604eae1912a7de2af8561004a09e4626cab3e8a2118"
STAGE3 = "cs6_d62_stage3.py"
W_HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
SPS = ("sv_di", "sv_mo", "tz_di", "tz_mo")
# step, arm, kind, from, single points, job, the step of d62 it replaces (its input and, for an optimisation, its last geometry)
STEPS = (("Ht_ts", "held", "ts", "-", "yes", "HTT", "H_ts"),
         ("Ht_tsfreq", "held", "freq", "Ht_ts", "no", "HTT", "H_tsfreq"),
         ("Ht_pirc", "held", "min", "-", "yes", "HPT", "H_pirc"),
         ("Ht_R0", "held", "min", "-", "yes", "HRT", "H_R0"),
         ("Ht_R0freq", "held", "freq", "Ht_R0", "no", "HRT", "H_rircfreq"),
         ("Ft_R0", "free", "min", "-", "yes", "FRT", "F_R0"))
# job, its name in the queue, its steps in the words of the job script
JOBS = (("HTT", "cm62t_ts", "Ht_ts, its four single points, Ht_tsfreq", "step Ht_ts\npoints Ht_ts\nstep Ht_tsfreq\n"),
        ("HPT", "cm62t_pi", "Ht_pirc, its four single points", "step Ht_pirc\npoints Ht_pirc\n"),
        ("HRT", "cm62t_r0", "Ht_R0, its four single points, Ht_R0freq", "step Ht_R0\npoints Ht_R0\nstep Ht_R0freq\n"),
        ("FRT", "cm62t_fr", "Ft_R0, its four single points", "step Ft_R0\npoints Ft_R0\n"))
OLD = {s[0]: s[6] for s in STEPS}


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


def build(S6):
    D = os.path.join(S6, "d62")
    want = dict((l.split()[1], l.split()[0]) for l in rd(os.path.join(D, "INPUT_CHECKSUMS.sha256")).split("\n") if l.strip())

    def committed(rel):
        t = rd(os.path.join(D, rel))
        assert want.get(rel) == sha_b(t.encode()), "d62/%s is not the committed input (INPUT_CHECKSUMS.sha256)" % rel
        return t

    def last_geometry(step, nat):
        t = rd(os.path.join(D, step, "job.xyz"))
        r = record(os.path.join(D, step, "STAGE_RESULT.txt"))
        assert r.get("status") == "PASS" and r.get("xyz_sha256") == sha_b(t.encode()), "d62/%s/job.xyz is not the geometry its in-job record holds, or that record does not say PASS" % step
        assert t.split("\n")[0].split() == [str(nat)], "d62/%s/job.xyz does not hold %d atoms" % (step, nat)
        return t

    here = os.path.dirname(os.path.abspath(__file__))
    stage3 = rd(os.path.join(here, STAGE3))
    assert sha_b(stage3.encode()) == PIN_STAGE3, "%s beside this program is not the in-job program this program was written for" % STAGE3
    prms = committed("H_ts/site.ORCAFF.prms")
    for s in ("H_pirc", "H_R0", "H_tsfreq", "H_rircfreq"):
        assert committed("%s/site.ORCAFF.prms" % s) == prms, "d62/%s/site.ORCAFF.prms is not H_ts's" % s
    freq = committed("H_tsfreq/job.inp")
    assert committed("H_rircfreq/job.inp") == freq, "the two held frequency inputs of d62 are not one text"
    job_hri = committed("job_HRI.pbs")

    F = {}
    F["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\n" + "".join("\t".join(s[:6]) + "\n" for s in STEPS)
    F["Ht_ts/job.inp"] = once(committed("H_ts/job.inp"), "  MaxIter 1000\n", "  MaxIter 1000\n  Convergence tight\n")
    F["Ht_pirc/job.inp"] = once(committed("H_pirc/job.inp"), "QMMM Opt\n", "QMMM TightOpt\n")
    F["Ht_R0/job.inp"] = once(committed("H_R0/job.inp"), "QMMM Opt\n", "QMMM TightOpt\n")
    F["Ft_R0/job.inp"] = once(committed("F_R0/job.inp"), "TightSCF Opt\n", "TightSCF TightOpt\n")
    F["Ht_tsfreq/job.inp"] = freq
    F["Ht_R0freq/job.inp"] = freq
    for s, arm, kind in ((x[0], x[1], x[2]) for x in STEPS):
        if arm == "held":
            F["%s/site.ORCAFF.prms" % s] = prms
        if kind != "freq":
            F["%s/start.xyz" % s] = last_geometry(OLD[s], 25 if arm == "held" else 24)
    for s in SPS:
        F["sp_templates/%s.inp" % s] = committed("sp_templates/%s.inp" % s)
    F[STAGE3] = stage3
    for J, name, words, steps in JOBS:
        t = once(job_hri, "#PBS -N cm62h_ri\n", "#PBS -N %s\n" % name)
        t = once(t, "/d62/job_HRI.pbs.out\n", "/%s/job_%s.pbs.out\n" % (DIR, J))
        t = once(t, "# Stage 6 DIAGNOSTIC 62, round 1 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3). Job HRI. Its steps, in order: H_rirc.",
                 "# Stage 6 DIAGNOSTIC 62, AMENDMENT 1 (%s, A1.3). Job %s. Its steps, in order: %s." % (AMEND, J, words))
        t = once(t, "W=%s/d62\n" % W_HPC, "W=%s/%s\n" % (W_HPC, DIR))
        t = once(t, ".running_HRI", ".running_%s" % J, 3)
        t = once(t, 'echo "job=HRI ', 'echo "job=%s ' % J)
        t = once(t, '"$W/cs6_d62_stage.py"', '"$W/%s"' % STAGE3)
        t = once(t, 'step H_rirc\npoints H_rirc\nquit "every step of HRI passed" 0\n', '%squit "every step of %s passed" 0\n' % (steps, J))
        assert "HRI" not in t and "/d62/" not in t and "H_rirc" not in t
        F["job_%s.pbs" % J] = t
    F["submit.sh"] = SUBMIT % dict(amend=AMEND, w=W_HPC, dir=DIR, n=len(JOBS), jobs=" ".join(j[0] for j in JOBS), subs="".join("sub %s\n" % j[0] for j in JOBS))
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (sha_b(F[p].encode()), p) for p in sorted(F))
    return F


SUBMIT = """#!/bin/bash
# submit.sh - submit the %(n)d jobs of %(amend)s, A1.3 (%(dir)s): %(jobs)s, each once.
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
        sys.exit("usage: python3 cs6_d62t_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
    S6, out = sys.argv[1], sys.argv[2]
    if os.path.exists(out) and os.listdir(out):
        sys.exit("STOP: %s is not empty" % out)
    try:
        F = build(S6)
    except (AssertionError, OSError) as e:
        sys.exit("STOP: %s" % e)
    for p in sorted(F):
        q = os.path.join(out, p)
        os.makedirs(os.path.dirname(q) or ".", exist_ok=True)
        with open(q, "wb") as f:
            f.write(F[p].encode())
    print("formed %d files of %s in %s" % (len(F), DIR, out))
    for s in STEPS:
        if s[2] != "freq":
            print("%s: starts from the committed last geometry of d62/%s (sha256 %s...)" % (s[0], s[6], sha_b(F["%s/start.xyz" % s[0]].encode())[:12]))
    print("INPUT_CHECKSUMS.sha256 sha256 %s" % sha_b(F["INPUT_CHECKSUMS.sha256"].encode()))


if __name__ == "__main__":
    main()
