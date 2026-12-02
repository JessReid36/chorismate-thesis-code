#!/usr/bin/env python3
"""cs6_d62_prepare2.py - forms the inputs of the CONTINUATION of the free chain of STAGE 6, DIAGNOSTIC 62, round 1, under
STAGE6_DIAGNOSTIC62_NOTE2_20261202.txt. Seven files, added beside the 138 committed inputs of d62/, none of which is touched:

   cs6_d62_stage2.py           the second in-job program (a copy of the one beside this program)
   job_FFI2.pbs                F_tsfreq's check once more, by the second in-job program, WITHOUT any ORCA run; then F_irc
   job_FRI2.pbs, job_FRF2.pbs, job_FPI2.pbs    F_rirc with its single points; F_rircfreq; F_pirc with its single points
   submit2.sh                  submits the four, each once, FRI2 and FPI2 after FFI2 and FRF2 after FRI2 ("afterok")
   INPUT_CHECKSUMS_2.sha256    the checksums of the six

Each job script is the committed script of the job it continues (job_FFI.pbs, job_FRI.pbs, job_FRF.pbs, job_FPI.pbs), read
from the results repository and changed by exact replacements that are each asserted to apply once: the job's name, its
log, its lock, the in-job program, and, in FFI2 alone, the first step. No ORCA input is formed: the steps' job.inp are the
committed ones. Python 3.6, standard library, deterministic.

   python3 cs6_d62_prepare2.py <cs_stage6 folder of the results repository> <folder to write into, which must not exist>"""
import hashlib, os, sys

JOBS = (("FFI", "cm62f_fi"), ("FRI", "cm62f_ri"), ("FRF", "cm62f_rf"), ("FPI", "cm62f_pi"))
AGAIN = '''again() {   # folder: its check once more, by the second in-job program; ORCA is not run, the output is the one already there
  [ -s "$W/$1/job.out" ] || { echo "D62_$1 has no output to check"; quit "FAILED at $1" 1; }
  PY check "$W" "$1" || { echo "D62_$1_FAIL at its second check"; quit "FAILED at $1" 1; }
  echo "D62_$1_PASS at its second check"
}
again F_tsfreq
'''
SUBMIT = '''#!/bin/bash
# submit2.sh - submit the four jobs that continue the free chain of d62, round 1 (STAGE6_DIAGNOSTIC62_NOTE2_20261202.txt),
# each once. Run on hpc1 by block Q4. A job that has a record is never submitted again; run again after a stop, it
# submits only what has no record.
set -u
cd /home/18660916/system_development/phase2.2/cs_stage6/d62 || { echo "STOP: d62 is not on hpc1"; exit 1; }
REC=/home/18660916/system_development/phase2.2/cs_stage6/d62_SUBMITTED_2.txt
sha256sum -c --quiet INPUT_CHECKSUMS_2.sha256 || { echo "STOP: a file of the continuation on hpc1 is not the committed one."; exit 1; }
sha256sum -c --quiet INPUT_CHECKSUMS.sha256 || { echo "STOP: a committed input of d62 on hpc1 has changed."; exit 1; }
[ -s F_tsfreq/job.out ] && [ -s F_tsfreq/job.hess ] && grep -q '^status=FAIL$' F_tsfreq/STAGE_RESULT.txt || { echo "STOP: F_tsfreq is not as the note describes it (an output, a Hessian file, a first record that says FAIL). Tell Claude."; exit 1; }
[ ! -e F_irc/job.out ] || { echo "STOP: F_irc has an output already. Tell Claude."; exit 1; }
idof() { if [ -s "$REC" ]; then grep "^$1 " "$REC" | cut -d' ' -f2 | tail -n 1; fi; }
sub() {   # job, the job it waits on or -
  local id did
  id="$(idof "$1")"
  if [ -n "$id" ]; then echo "$1 was submitted before as $id: not submitted again"; return 0; fi
  if [ -e "job_$1.pbs.out" ] || [ -e ".running_$1" ]; then echo "STOP: $1 has a log or a lock but no record of its submission. Tell Claude."; exit 1; fi
  if [ "$2" = "-" ]; then id="$(qsub "job_$1.pbs" 2>&1 | tail -n 1)"
  else
    did="$(idof "$2")"
    if [ -z "$did" ]; then echo "STOP: $1 waits on $2, which has no record. Tell Claude."; exit 1; fi
    id="$(qsub -W depend=afterok:"$did" "job_$1.pbs" 2>&1 | tail -n 1)"
  fi
  case "$id" in [0-9]*) ;; *) echo "STOP: qsub did not return a job number for $1: $id. Jobs submitted before it stay submitted; run this again later and it submits only the rest."; exit 1 ;; esac
  echo "$1 $id" >> "$REC" || { echo "STOP: $1 was submitted as $id but its record could not be written. Do not run this again; tell Claude."; exit 1; }
  echo "$1 submitted: $id"
}
sub FFI2 -
sub FRI2 FFI2
sub FRF2 FRI2
sub FPI2 FFI2
echo "submitted: $(grep -c . "$REC") of 4"
'''


def build2(S6, stage2_text=None):
    """{name: text} of the seven files, formed from the committed job scripts under S6/d62"""
    if stage2_text is None:
        stage2_text = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cs6_d62_stage2.py")).read()
    F = {"cs6_d62_stage2.py": stage2_text, "submit2.sh": SUBMIT}
    for job, name in JOBS:
        t = open(os.path.join(S6, "d62", "job_%s.pbs" % job)).read()

        def rep(old, new, n=1):
            nonlocal t
            assert t.count(old) == n, "job_%s.pbs: %d of %r, %d expected" % (job, t.count(old), old, n)
            t = t.replace(old, new)
        rep("#PBS -N %s\n" % name, "#PBS -N %s2\n" % name)
        rep("job_%s.pbs.out" % job, "job_%s2.pbs.out" % job)
        rep(".running_%s" % job, ".running_%s2" % job, 3)
        rep("job=%s host=" % job, "job=%s2 host=" % job)
        rep('"$W/cs6_d62_stage.py"', '"$W/cs6_d62_stage2.py"')
        rep('quit "every step of %s passed" 0' % job, 'quit "every step of %s2 passed" 0' % job)
        rep("section 3). Job %s. " % job, "section 3). Job %s2, which continues job %s under STAGE6_DIAGNOSTIC62_NOTE2_20261202.txt with the second in-job program. " % (job, job))
        if job == "FFI":
            rep("step F_tsfreq\n", AGAIN)
        F["job_%s2.pbs" % job] = t
    six = sorted(F)
    F["INPUT_CHECKSUMS_2.sha256"] = "".join("%s  %s\n" % (hashlib.sha256(F[n].encode()).hexdigest(), n) for n in six)
    return F


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: cs6_d62_prepare2.py <cs_stage6 folder of the results repository> <folder to write into, which must not exist>")
    F = build2(sys.argv[1])
    os.makedirs(sys.argv[2])
    for n in sorted(F):
        with open(os.path.join(sys.argv[2], n), "w") as f:
            f.write(F[n])
    print("%d files written; INPUT_CHECKSUMS_2.sha256 sha256 %s" % (len(F), hashlib.sha256(F["INPUT_CHECKSUMS_2.sha256"].encode()).hexdigest()))
