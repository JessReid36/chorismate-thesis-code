#!/usr/bin/env python3
"""cs6_d62q_prepare.py - forms the inputs of the folder d62q/ of STAGE 6, DIAGNOSTIC 62: ROUND 3, PART 2c, THE BANDS,
SECOND SET OF INPUTS (STAGE6_DIAGNOSTIC62_20261130.txt, sections 2 and 3, 2c; STAGE6_DIAGNOSTIC62_AMENDMENT2_20261209.txt,
A2.2). Described in STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt. It is cs6_d62q_prepare.py with the folder, the names of
the steps and jobs, and ONE LINE of the %neb block changed: IDPP_Quatern false is added, because the first band of
d62q showed that ORCA's starting-path step turned the product end as a rigid body (the first-job check of NOTE 13).

   python3 cs6_d62q_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6) -> {path relative to d62q/: text}

Python 3.6, standard library, deterministic. It forms no number that is read and no geometry of its own: every atom,
sphere and force-field line is taken from a committed file of d62f, the first part of 2c.

ONE BAND FOR EACH DESIGN WHOSE TWO FREE ENDS PASSED (S_n03_k1, S_n06_k1, S_n10_k1), "the band of section 2 between the
two":
   Q_<tag>_band/start.xyz        d62f/F_<tag>_rirc/job.xyz, byte for byte: the design's free reactant end as ORCA wrote
                                 its last geometry, the 24 atoms and then the spheres
   Q_<tag>_band/end.xyz          d62f/F_<tag>_pirc/job.xyz, byte for byte: its free product end
   Q_<tag>_band/site.ORCAFF.prms d62f/F_<tag>_rirc/site.ORCAFF.prms, byte for byte (the product end's is the same file)
   Q_<tag>_band/job.inp          d62f/F_<tag>_rirc/job.inp, the input the end was relaxed with, changed in two places and
                                 nowhere else: in its first line "TightOpt" becomes "NEB-CI"; its %geom block (the
                                 optimiser's) is taken out and the %neb block below is put where it stood

THE %neb BLOCK, line by line (NOTE 13, section 3, has the source of each; NOTE 14 that of the added line):
   NEB_END_XYZFile "end.xyz"     the product end
   NImages 8                     ORCA's default, and what this record's earlier bands ran
   Interpolation IDPP            ORCA's default
   IDPP_Quatern false            ADDED (NOTE 14): the starting-path step's own removal of whole-body motion, off
   Prepare_Frags false           as this record's earlier bands: the ends are not turned or shifted before the band
   Quatern no                    )
   Fix_center false              )  the text: "in absolute coordinates, the spheres fixed and whole-body motion NOT
   Remove_extern_Force false     )  removed (ORCA's band removes it by default ...)"
Everything else is ORCA's default for its keyword NEB-CI.

It checks, and stops if any fails: the lists of d62f are the pinned ones; every file it takes is the one those lists
name; the two ends hold the same atoms in the same order; each sphere stands at the same place in both ends, and at
D56's place (d62f/charges/<tag>.pc) within 1.0e-9 A; the input it starts from is the pinned form.

The job scripts are d62f's job_FR06.pbs with the job's name, log, folder and its one step exchanged, and with the in-job
program's part replaced by lines of the script itself (a band has no check that decides: the script counts ORCA's own
words into STAGE_RESULT.txt). submit.sh is d62f's with a first and a rest: the first band goes alone, and the rest are
submitted only when the first-job check of this set is recorded as PASSED beside the folder on hpc1.
"""
import hashlib
import os
import sys

PIN_F_IN = "e4a32c2d9293f0dd16c7ec75ed26cb6635babc3d6b141dc08a65fcbcaf84c4ff"    # d62f/INPUT_CHECKSUMS.sha256
PIN_F_OUT = "446d02221759554a96f7b574534ba9c0d04244a460058a708a5cc1cdfdecdedd"   # d62f/OUTPUTS.sha256
PIN_END_INP = "ae37a9cbe883927deae2209d9c789cc89791c132003b1f1de9d1a78d67e979fa"  # d62f/F_<tag>_rirc/job.inp, all three
DESIGNS = (("03", 3), ("06", 6), ("10", 10))
FIRST = "06"
HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
GEOM = "%geom\n  MaxIter 1000\n  coordsys cartesian\n  ProjectTR false\nend\n"
NEB = ("%neb\n"
       "  NEB_END_XYZFile \"end.xyz\"\n"
       "  NImages 8\n"
       "  Interpolation IDPP\n"
       "  IDPP_Quatern false\n"
       "  Prepare_Frags false\n"
       "  Quatern no\n"
       "  Fix_center false\n"
       "  Remove_extern_Force false\n"
       "end\n")


def stop(msg):
    sys.stderr.write("STOPPED: " + msg + "\n")
    sys.exit(1)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def raw(path):
    with open(path, "rb") as f:
        return f.read()


def listed(path, pin):
    b = raw(path)
    if sha(b) != pin:
        stop(os.path.basename(path) + " of d62f is not the pinned list")
    out = {}
    for line in b.decode("ascii").splitlines():
        if line.strip():
            out[line[66:]] = line[:64]
    return out


def once(text, old, new):
    if text.count(old) != 1:
        stop("the committed input does not hold exactly one %r" % old)
    return text.replace(old, new)


def atoms(text, what):
    lines = text.splitlines()
    n = int(lines[0].split()[0])
    if len(lines) != n + 2:
        stop(what + " does not hold the atoms its first line counts")
    el, xyz = [], []
    for line in lines[2:]:
        p = line.split()
        el.append(p[0])
        xyz.append(tuple(float(v) for v in p[1:4]))
    return el, xyz


def dist(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def centroid(xyz):
    n = float(len(xyz))
    return (sum(p[0] for p in xyz) / n, sum(p[1] for p in xyz) / n, sum(p[2] for p in xyz) / n)


def job_script(tag):
    j, d = "QB" + tag, "Q_n%s_band" % tag
    return "\n".join([
        "#!/bin/bash",
        "#PBS -N cm62q_b" + tag,
        "#PBS -l select=1:ncpus=8:mem=48gb",
        "#PBS -l walltime=168:00:00",
        "#PBS -m ae",
        "#PBS -M 18660916@sun.ac.za",
        "#PBS -j oe",
        "#PBS -o %s/d62q/job_%s.pbs.out" % (HPC, j),
        "# Stage 6 DIAGNOSTIC 62, round 3, 2c, the band of S_n%s_k1 (STAGE6_DIAGNOSTIC62_20261130.txt, sections 2 and 3, 2c;"
        " STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt). Job %s. Its one step: %s, ORCA's climbing-image band between the"
        " design's two free ends, the spheres fixed." % (tag, j, d),
        "# No -q: the allocation is automatic. No run is made twice: a folder that holds an output is left as it is.",
        "export PATH=\"/apps/openmpi/4.1.1/bin:$PATH\"",
        "export LD_LIBRARY_PATH=\"/home/apps2/ORCA/6.0.1/lib:/apps/openmpi/4.1.1/lib:/apps/mambaforge/envs/medaka/lib:"
        "${LD_LIBRARY_PATH:-}\"",
        "export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1",
        "ORCA=/home/apps2/ORCA/6.0.1",
        "W=%s/d62q" % HPC,
        "D=" + d,
        "cd \"$W\" || exit 1",
        "if ! mkdir .running_%s 2>/dev/null; then echo \"FAIL: another job holds .running_%s in $W\"; exit 1; fi" % (j, j),
        "trap 'rmdir \"$W/.running_%s\" 2>/dev/null' EXIT" % j,
        "echo \"job=%s host=$(hostname) start=$(date)\"" % j,
        "echo \"free memory at start:\"; free -g | head -2",
        "quit() { echo \"end=$(date)\"; echo \"finished: $1\"; exit \"$2\"; }",
        "ROW='^ +(LBFGS|VPO|FIRE|BFGS) +[0-9]+ '",
        "record() {   # ORCA's own words in job.out, counted; not readings; a round's energy is left to the reader",
        "  local o=\"$W/$D/job.out\" n c st",
        "  n=$(grep -c 'ORCA TERMINATED NORMALLY' \"$o\"); c=$(grep -c 'THE NEB OPTIMIZATION HAS CONVERGED' \"$o\")",
        "  if [ \"$c\" -ge 1 ] && [ \"$n\" -ge 1 ]; then st=CONVERGED; elif [ \"$n\" -ge 1 ]; then st=ENDED_NOT_CONVERGED;"
        " else st=NOT_ENDED_NORMALLY; fi",
        "  { echo \"status=$st\"; echo \"orca_normal=$n\"; echo \"converged_line=$c\";"
        " echo \"rounds_printed=$(grep -c -E \"$ROW\" \"$o\")\";"
        " echo \"last_round=$(grep -E \"$ROW\" \"$o\" | tail -n 1 | awk '{ $4 = \"E_not_shown\"; print }')\"; }"
        " > \"$W/$D/STAGE_RESULT.txt\"",
        "  echo \"D62_${D}_$st\"",
        "}",
        "[ \"$(grep -c \"  $D/\" INPUT_CHECKSUMS.sha256)\" = 4 ] && grep \"  $D/\" INPUT_CHECKSUMS.sha256 | sha256sum -c --quiet -"
        " || { echo \"D62_${D}_FAIL at its start: an input is not the committed one\"; quit \"FAILED at $D\" 1; }",
        "if [ -e \"$W/$D/job.out\" ]; then echo \"$D has an output already: not run again\"",
        "else ( cd \"$W/$D\" && \"$ORCA/orca\" job.inp > job.out 2>&1 </dev/null );"
        " echo \"$D orca_exit=$? normal=$(grep -c 'ORCA TERMINATED NORMALLY' \"$W/$D/job.out\") $(date)\"; fi",
        "record",
        "quit \"the band of $D has ended ($(head -n 1 \"$W/$D/STAGE_RESULT.txt\"))\" 0",
        ""])


def submit_script():
    return "\n".join([
        "#!/bin/bash",
        "# submit.sh first | rest - submit the bands of round 3, 2c, of DIAGNOSTIC 62 (d62q;"
        " STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt), each once.",
        "# first: the band of S_n%s_k1 alone (the text: \"THE FIRST BAND GOES ALONE and is checked before any other\")." % FIRST,
        "# rest:  the other two, only when the first-job check of this set is recorded as PASSED beside the folder on hpc1.",
        "# A job that has a record is never submitted again.",
        "set -u",
        "cd %s/d62q || { echo \"STOP: d62q is not on hpc1\"; exit 1; }" % HPC,
        "REC=%s/d62q_SUBMITTED.txt" % HPC,
        "MARK=%s/d62q_FIRSTJOB_CHECK.txt" % HPC,
        "sha256sum -c --quiet INPUT_CHECKSUMS.sha256 || { echo \"STOP: an input of d62q on hpc1 is not the committed one.\";"
        " exit 1; }",
        "idof() { if [ -s \"$REC\" ]; then grep \"^$1 \" \"$REC\" | cut -d' ' -f2 | tail -n 1; fi; }",
        "sub() {   # job",
        "  local id",
        "  id=\"$(idof \"$1\")\"",
        "  if [ -n \"$id\" ]; then echo \"$1 was submitted before as $id: not submitted again\"; return 0; fi",
        "  if [ -e \"job_$1.pbs.out\" ] || [ -e \".running_$1\" ]; then echo \"STOP: $1 has a log or a lock but no record of"
        " its submission. Tell Claude.\"; exit 1; fi",
        "  id=\"$(qsub \"job_$1.pbs\" 2>&1 | tail -n 1)\"",
        "  case \"$id\" in [0-9]*) ;; *) echo \"STOP: qsub did not return a job number for $1: $id. A job submitted before it"
        " stays submitted; run this again later and it submits only the rest.\"; exit 1 ;; esac",
        "  echo \"$1 $id\" >> \"$REC\" || { echo \"STOP: $1 was submitted as $id but its record could not be written. Do not"
        " run this again; tell Claude.\"; exit 1; }",
        "  echo \"$1 submitted: $id\"",
        "}",
        "case \"${1:-}\" in",
        "  first)",
        "    sub QB%s" % FIRST,
        "    echo \"submitted: $(grep -c . \"$REC\") of 3 (the first band goes alone)\" ;;",
        "  rest)",
        "    [ -n \"$(idof QB%s)\" ] || { echo \"STOP: the first band (QB%s) has no record of its submission.\"; exit 1; }"
        % (FIRST, FIRST),
        "    [ -s \"$MARK\" ] && head -n 1 \"$MARK\" | grep -q '^PASSED [0-9a-f]\\{64\\}$' || { echo \"STOP: the first-job check"
        " is not recorded as PASSED on hpc1. The other bands wait for it.\"; exit 1; }",
    ] + ["    sub QB%s" % t for t, _ in DESIGNS if t != FIRST] + [
        "    echo \"submitted: $(grep -c . \"$REC\") of 3\" ;;",
        "  *) echo \"STOP: say first or rest.\"; exit 1 ;;",
        "esac",
        ""])


def build(S6):
    f_in = listed(os.path.join(S6, "d62f", "INPUT_CHECKSUMS.sha256"), PIN_F_IN)
    f_out = listed(os.path.join(S6, "d62f", "OUTPUTS.sha256"), PIN_F_OUT)

    def take(rel, lists):
        b = raw(os.path.join(S6, "d62f", rel))
        for lst in lists:
            if lst.get(rel) != sha(b):
                stop("d62f/%s is not the file d62f's committed list names" % rel)
        return b

    files, said = {}, []
    steps = ["step\tarm\tkind\tfrom\tto\tjob\tdesign\torder"]
    for tag, n in DESIGNS:
        r, p, d = "F_n%s_rirc" % tag, "F_n%s_pirc" % tag, "Q_n%s_band" % tag
        start = take(r + "/job.xyz", [f_out])
        end = take(p + "/job.xyz", [f_out])
        prms = take(r + "/site.ORCAFF.prms", [f_in, f_out])
        if take(p + "/site.ORCAFF.prms", [f_in, f_out]) != prms:
            stop("the two ends of n%s do not carry the same force-field file" % tag)
        inp = take(r + "/job.inp", [f_in, f_out])
        if sha(inp) != PIN_END_INP or take(p + "/job.inp", [f_in, f_out]) != inp:
            stop("the input the ends of n%s were relaxed with is not the pinned form" % tag)
        pc = take("charges/n%s.pc" % tag, [f_in]).decode("ascii").splitlines()
        if int(pc[0].split()[0]) != n or len(pc) != n + 1:
            stop("d62f/charges/n%s.pc does not hold %d charges" % (tag, n))
        places = [tuple(float(v) for v in line.split()[1:4]) for line in pc[1:]]
        el_s, xyz_s = atoms(start.decode("ascii"), r + "/job.xyz")
        el_e, xyz_e = atoms(end.decode("ascii"), p + "/job.xyz")
        if el_s != el_e or len(el_s) != 24 + n:
            stop("the two ends of n%s do not hold the same %d atoms in the same order" % (tag, 24 + n))
        worst = 0.0
        for k in range(n):
            worst = max(worst, dist(xyz_s[24 + k], places[k]), dist(xyz_e[24 + k], places[k]),
                        dist(xyz_s[24 + k], xyz_e[24 + k]))
        if worst > 1.0e-9:
            stop("a sphere of n%s does not stand at D56's place in both ends (%.2e A)" % (tag, worst))
        text = inp.decode("ascii")
        text = once(text, "QMMM TightOpt\n", "QMMM NEB-CI\n")
        text = once(text, GEOM, NEB)
        files[d + "/job.inp"] = text.encode("ascii")
        files[d + "/start.xyz"] = start
        files[d + "/end.xyz"] = end
        files[d + "/site.ORCAFF.prms"] = prms
        files["job_QB%s.pbs" % tag] = job_script(tag).encode("ascii")
        steps.append("%s\tfree\tband\td62f/%s\td62f/%s\tQB%s\tn%s\t%s" % (d, r, p, tag, tag,
                                                                    "first" if tag == FIRST else "rest"))
        ca, cb = centroid(xyz_s[:24]), centroid(xyz_e[:24])
        apart = [dist(a, b) for a, b in zip(xyz_s[:24], xyz_e[:24])]
        rms = (sum(v * v for v in apart) / 24.0) ** 0.5
        near_s = min(dist(a, s) for a in xyz_s[:24] for s in xyz_s[24:])
        near_e = min(dist(a, s) for a in xyz_e[:24] for s in xyz_e[24:])
        said.append("Q_n%s_band: %d atoms and %d spheres; the spheres stand at D56's places in both ends (largest "
                    "difference %.1e A); the two ends as they lie: centroids %.3f A apart, RMS over the 24 atoms %.3f A, "
                    "the atom furthest apart %.3f A (%s%d); nearest sphere %.3f A at the reactant end, %.3f A at the "
                    "product end" % (tag, 24, n, worst, dist(ca, cb), rms, max(apart), el_s[apart.index(max(apart))],
                                     apart.index(max(apart)), near_s, near_e))
    files["submit.sh"] = submit_script().encode("ascii")
    files["STEPS.tsv"] = ("\n".join(steps) + "\n").encode("ascii")
    lines = ["%s  %s" % (sha(files[k]), k) for k in sorted(files)]
    files["INPUT_CHECKSUMS.sha256"] = ("\n".join(lines) + "\n").encode("ascii")
    return files, said


def main():
    if len(sys.argv) != 3:
        stop("usage: cs6_d62q_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
    S6, out = sys.argv[1], sys.argv[2]
    if os.path.exists(out) and os.listdir(out):
        stop(out + " is not empty")
    files, said = build(S6)
    for rel in sorted(files):
        path = os.path.join(out, rel)
        if not os.path.isdir(os.path.dirname(path)):
            os.makedirs(os.path.dirname(path))
        with open(path, "wb") as f:
            f.write(files[rel])
    for line in said:
        print(line)
    print("formed %d files of d62q; the list's sha256 is %s" % (len(files), sha(files["INPUT_CHECKSUMS.sha256"])))


if __name__ == "__main__":
    main()
