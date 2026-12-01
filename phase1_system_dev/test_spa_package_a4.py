#!/usr/bin/env python3
"""
test_spa_package_a4.py - checks of spa_package.py's SP_AMENDMENT4.txt change (A4.2, A4.3) against the committed version.

  python3 test_spa_package_a4.py OLD_DIR NEW_DIR

OLD_DIR holds the committed spa_package.py (sha256 64d1efb6...), NEW_DIR the amended one; both hold spa_report.py and
spa_package_stats.py. Each case builds a synthetic run folder (job outputs, LEFT_QUEUE.txt, _stop1 folders) in a
temporary directory and feeds both versions the same step records, so only the state logic is tested (the records'
agreement with ORCA outputs is spa_report.py's job and is unchanged). Every case states what the new version must give
and whether the old one must give the same; a case that differs from its expectation is printed as FAIL. Python 3.6,
standard library. Exit 0 only if every case passes.
"""
import importlib.util, os, shutil, sys, tempfile

def load(name, d):
    sys.path.insert(0, d)
    spec = importlib.util.spec_from_file_location(name, os.path.join(d, "spa_package.py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    sys.path.pop(0)
    return m

OLD, NEW = load("pkg_old", sys.argv[1]), load("pkg_new", sys.argv[2])
STEPS = ["ts", "ts_freq", "irc", "r_irc", "r_irc_freq", "p_irc", "p_irc_freq", "r0", "r0_freq"]
E = {"ts": -1074.540000, "r_irc": -1074.564000, "p_irc": -1074.585000, "r0": -1074.563000}
PASS = lambda s: dict({"status": "PASS"}, **({"energy_Eh": "%.6f" % E[s], "cycles": "6", "last_core_change_kcal": "0.05"}
                                             if s in E else {"imaginary_counted": "-280.00"} if s == "ts_freq" else {}))
ENDED = "job=x\nstep=s\npbs_resources_used.walltime = 01:00:00\nend_job=Mon Oct 27 03:22:06 SAST 2026\n"
RUNNING = "job=x\nstep=s start=...\n"

def build(root, name, files=(), dirs=()):
    rd = os.path.join(root, name); os.makedirs(rd)
    for s in STEPS: os.makedirs(os.path.join(rd, s))
    for d in dirs: os.makedirs(os.path.join(root, d) if d.endswith("_stop1") and "/" not in d and d.startswith(name)
                               else os.path.join(rd, d))
    for p, t in files:
        with open(os.path.join(rd, p), "w") as fh: fh.write(t)
    return rd

def records(passed, extra=None):
    R = dict((s, PASS(s) if s in passed else {}) for s in STEPS)
    R.update(extra or {})
    return R

def run(mod, rd, R):
    mod.quiet_report = lambda _rd: R
    return mod.frame(rd)

CASES = []
def case(title, name, passed, files=(), dirs=(), extra=None, new=None, old_same=True, check=None):
    CASES.append((title, name, passed, files, dirs, extra, new, old_same, check))

ALLP = STEPS
BEFORE_RIRC = ["ts", "ts_freq", "irc", "p_irc", "p_irc_freq", "r0", "r0_freq"]
LQ = lambda job: ("LEFT_QUEUE.txt", "# jobs that left the queue (A2.2)\n%s 419932.hpc1.hpc no job output, no record\n" % job)

# --- A4.3: a job that vanished without its .pbs.out
case("50892-like, before LEFT_QUEUE.txt: not finished (unchanged)", "fA_r8_a1", BEFORE_RIRC,
     new=("not finished", "r_irc"), old_same=True)
case("50892-like, job_r_irc in LEFT_QUEUE.txt, no .pbs.out: stopped under A4.2 (old: not finished)", "fB_r8_a1",
     BEFORE_RIRC, files=[LQ("job_r_irc")], new=("stopped", "r_irc"), old_same=False,
     check=lambda o: "A4.2" in o["why"] and "A4.3" in o["why"])
case("36665-like, job_ts_freq_irc in LEFT_QUEUE.txt: stopped at irc (old: not finished)", "fC_r8_a1",
     ["ts", "ts_freq", "r0", "r0_freq"], files=[LQ("job_ts_freq_irc")], new=("stopped", "irc"), old_same=False)
case("20000-like, job_ts in LEFT_QUEUE.txt: stopped at ts (old: not finished)", "fD_r8_a1", ["r0", "r0_freq"],
     files=[LQ("job_ts")], new=("stopped", "ts"), old_same=False)
case("a job in LEFT_QUEUE.txt whose .pbs.out exists without its last line: stopped (A2.2; old: A1.5 text)", "fE_r8_a1",
     BEFORE_RIRC, files=[LQ("job_r_irc"), ("job_r_irc.pbs.out", RUNNING)], new=("stopped", "r_irc"), old_same=False,
     check=lambda o: "A4.2" in o["why"] and "A4.3" not in o["why"])
# --- A4.2: after the re-run's renames
case("re-run set up (r_irc_stop1, line moved out of LEFT_QUEUE.txt), new job running: not finished", "fF_r8_a1",
     BEFORE_RIRC, dirs=["r_irc_stop1"], new=("not finished", "r_irc"), old_same=True,
     check=lambda o: o["rerun"] == ["r_irc"])
case("re-run passed: complete, B_sp from the new R_IRC; the note names r_irc_stop1", "fG_r8_a1", ALLP,
     dirs=["r_irc_stop1"], new=("complete", None), old_same=True,
     check=lambda o: abs(o["B_sp"] - (E["ts"] - E["r_irc"]) * 627.5094740631) < 1e-9 and o["rerun"] == ["r_irc"])
case("re-run's job ended without a record: a second machinery stop, failed (old: stopped, A1.5)", "fH_r8_a1",
     BEFORE_RIRC, dirs=["r_irc_stop1"], files=[("job_r_irc.pbs.out", ENDED)], new=("failed", "r_irc"), old_same=False,
     check=lambda o: "second machinery stop" in o["why"] and "r_irc_stop1" in o["why"])
case("re-run's job vanished again (LEFT_QUEUE.txt lists it, no .pbs.out): failed (old: not finished)", "fI_r8_a1",
     BEFORE_RIRC, dirs=["r_irc_stop1"], files=[LQ("job_r_irc")], new=("failed", "r_irc"), old_same=False)
case("36665-like re-run: a first-time chain job (r_irc) stops: failed, one re-run per frame (old: stopped)", "fJ_r8_a1",
     ["ts", "ts_freq", "irc", "r0", "r0_freq"], dirs=["ts_freq_stop1", "irc_stop1"],
     files=[("job_r_irc.pbs.out", ENDED)], new=("failed", "r_irc"), old_same=False,
     check=lambda o: "ts_freq_stop1, irc_stop1" in o["why"])
case("re-run's step failed a check: failed (unchanged)", "fK_r8_a1", BEFORE_RIRC, dirs=["r_irc_stop1"],
     extra={"r_irc": {"status": "FAIL", "reason": "did not converge in 20 cycles"}}, new=("failed", "r_irc"), old_same=True)
# --- unchanged behaviour
case("A1.5's whole-folder _stop1 and a chain stop: failed with A1.5's text (unchanged)", "fL_r8_a1", BEFORE_RIRC,
     dirs=["fL_r8_a1_stop1"], files=[("job_r_irc.pbs.out", ENDED)], new=("failed", "r_irc"), old_same=True)
case("chain job killed by PBS (walltime): failed (unchanged)", "fM_r8_a1", BEFORE_RIRC,
     files=[("job_r_irc.pbs.out", RUNNING + "=>> PBS: job killed: walltime 633600 exceeded limit 633600\n")],
     new=("failed", "r_irc"), old_same=True)
case("chain input error: stopped as an input error (unchanged)", "fN_r8_a1", BEFORE_RIRC,
     files=[("job_r_irc.pbs.out", "SP_r_irc_FAIL machinery stop: ORCA reported an input error before its first energy\n"
             + ENDED)], new=("stopped", "r_irc"), old_same=True, check=lambda o: o["why"].startswith("input error"))
case("everything passed: complete (unchanged), no re-run note", "fO_r8_a1", ALLP, new=("complete", None), old_same=True,
     check=lambda o: o["rerun"] == [])
case("outside the chain: p_irc's job ended without a record: stopped under A2.2 (unchanged)", "fP_r8_a1",
     [s for s in ALLP if s not in ("p_irc", "p_irc_freq")], files=[("job_p_irc.pbs.out", ENDED)],
     new=("complete", None), old_same=True, check=lambda o: o["pairs"]["p_irc"][0] == "stopped" and "A2.2" in o["pairs"]["p_irc"][1])
case("outside the chain: p_irc_stop1 and a second stop: failed (unchanged)", "fQ_r8_a1",
     [s for s in ALLP if s not in ("p_irc", "p_irc_freq")], dirs=["p_irc_stop1"], files=[("job_p_irc.pbs.out", ENDED)],
     new=("complete", None), old_same=True, check=lambda o: o["pairs"]["p_irc"][0] == "failed")
case("outside the chain: job_p_irc in LEFT_QUEUE.txt without .pbs.out: stopped under A2.2 (old: not finished)", "fR_r8_a1",
     [s for s in ALLP if s not in ("p_irc", "p_irc_freq")], files=[LQ("job_p_irc")], new=("complete", None),
     old_same=False, check=lambda o: o["pairs"]["p_irc"][0] == "stopped")
case("a chain _stop1 does not touch the R0 branch: R0 still passes, B_eff from min(R_IRC, R0)", "fS_r8_a1", ALLP,
     dirs=["ts_stop1"], new=("complete", None), old_same=True,
     check=lambda o: o["r0_used"] is True and abs(o["B_eff"] - o["B_sp"]) < 1e-9 and o["rerun"] == ["ts"])

root = tempfile.mkdtemp(prefix="a4test_")
nfail = 0
try:
    for title, name, passed, files, dirs, extra, new, old_same, check in CASES:
        rd = build(root, name, files, dirs)
        R = records(passed, extra)
        o_new = run(NEW, rd, R); o_old = run(OLD, rd, R)
        got = (o_new["state"], o_new["failed_step"])
        ok = got == new
        same = (o_old["state"], o_old["failed_step"], o_old["why"], o_old["pairs"]) == \
               (o_new["state"], o_new["failed_step"], o_new["why"], o_new["pairs"])
        ok = ok and (same == old_same)
        if check: ok = ok and bool(check(o_new))
        for k in ("B_sp", "B_eff", "dR0", "dE_rxn", "ts_minus_r0", "imag"):
            if o_old[k] != o_new[k]: ok = False
        nfail += not ok
        print("%s  %s" % ("ok  " if ok else "FAIL", title))
        print("        new: %s %s | %s" % (o_new["state"], o_new["failed_step"], o_new["why"][:150]))
        if not same: print("        old: %s %s | %s" % (o_old["state"], o_old["failed_step"], o_old["why"][:150]))
finally:
    shutil.rmtree(root)
print("%d cases, %d failed" % (len(CASES), nfail))
sys.exit(1 if nfail else 0)
