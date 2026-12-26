#!/bin/bash
# cs6_d62q_harvest.sh - bring ONE band of round 3, part 2c, home (the folder d62q, the second set of inputs of the bands;
# STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt, STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt) when its job has ended, keep every
# file of that band as a physical file, and read it. One band at a time: the other bands' jobs may still be running, and
# nothing of theirs is touched or read.
#
#   bash cs6_d62q_harvest.sh 03|06|10 collect
#        checks that the band's job has ended, archives the band's folder and its job log on hpc1, downloads and verifies
#        the archive, places the text outputs in the results repository, writes the records and runs the committed
#        reader cs6_d62q.py on that band. It commits nothing.
#   bash cs6_d62q_harvest.sh 03|06|10 collect anyway
#        the same, for a band whose job was cut short (its 168 hours) and is NOT going to be sent again as it is. The
#        reader reports it as not converged, with what it had reached.
#   bash cs6_d62q_harvest.sh 03|06|10 commit
#        commits what collect placed, in the results repository. It does not push.
#
# The procedure is the harvest of the first part of 2c (cs6_d62f_harvest.sh), for one band's folder and its one job.
# A band is never collected while its job is in the queue. Every tracked file of the band (its four inputs) is compared
# byte for byte with hpc1's; only files not yet tracked are placed. The archive folder is on Jessica's external drive and
# is given as CS6_ARCHIVE; the work folder can be given as CS6_WORK. Every call to hpc1 goes through one connection that
# is opened once and kept, and a login that fails is tried again by itself.
# Rule (Jessica, 18 October 2026): every output file of a finished job is downloaded and kept as a physical file.
# Split decided 28 October 2026 for Diagnostic 14: every file into a sha256-checked archive on the PC, the text outputs
# and a manifest of every archived file into git.
# This script deletes nothing, on hpc1 or on the PC. On hpc1 it writes two things: d62q/HPC_MANIFEST_<job>.sha256 and the
# archive beside d62q.
set -uo pipefail

BT="${1:-}"; MODE="${2:-}"; ANYWAY="${3:-}"
case "$BT" in 03|06|10) ;; *) echo "usage: bash cs6_d62q_harvest.sh <03|06|10> <collect|collect anyway|commit>"; exit 1 ;; esac

R="${CS6_RESULTS:-$HOME/Desktop/chorismate-thesis-results}"
C="${CS6_CODE:-$HOME/Desktop/chorismate-thesis-code}"
A="${CS6_ARCHIVE:-$HOME/Desktop/chorismate-hpc-archive}"
H="${CS6_HPC:-18660916@hpc}"
U=18660916
S=phase2.2/cs_stage6
W=/home/18660916/system_development/phase2.2/cs_stage6

DIR=d62q; STEP="Q_n${BT}_band"; JOB="QB$BT"; JNAME="cm62q_b$BT"; DESIGN="S_n${BT}_k1"
PIN_INPUTS=ce0cfb44ae679f761fd512096d9a6b2064de196ed9476415d24a2b0134bafcfe
PINNED="STAGE6_DIAGNOSTIC62_20261130.txt:c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a
STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt:726fdcea9469236950bf7e1d85aeaf08f0bf3aa9ee68ab15b2cc9eccf3951684
STAGE6_DIAGNOSTIC62_AMENDMENT2_20261209.txt:5e111fbce304f77e981acf9ca32a3c330e858c1e9d5e71c348706f22a7b786f0
STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt:bdd0b43268f72616bf08052b350cd98cb9f5b4c599ec2ed8736dd9bb3e55f4ca
STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt:d396c36e66ca1f0995d1ba581172b84fbc2b9320ca4805f82381e29562aaa5f1
STAGE6_DIAGNOSTIC62_NOTE15_20261224.txt:53b5736bccce4509797c62dfeb2012342d24067142160afb33c97da07e41c295
STAGE6_DIAGNOSTIC62_ROUND3_2C_PART1_RESULT_20261222.txt:2bd63330c91b67c59db3638b26f732a6fb02af9b75e4770adc515e5c47a3d3c2
STAGE6_DIAGNOSTIC62_NOTE14_FIRSTJOB_RESULT_20261223.txt:72d665ba035700730f3cfc3af2bc62346156a014bc7c6b13101d13e5f5cc90c1"
RESPAT="STAGE6_DIAGNOSTIC62_ROUND3_2C_BAND_n${BT}_RESULT"; TSV="d62q_n$BT.tsv"
READER=cs6_d62q.py; NEEDS="cs6_d62q.py cs6_d62q_harvest.sh cs6_d62q_prepare.py cs6_d62q_firstjob.py"
TITLE="[retained-final] d62 round 3, 2c, the bands: the band of $DESIGN, as its job left it, read"

ARC="hpc_all_files_d62q_$STEP.tar.xz"
MAN="HPC_MANIFEST_$JOB.sha256"
WORK="${CS6_WORK:-$HOME/Downloads/cs_d62q_harvest_work_n$BT}"
STATE="$WORK/state.env"
MSG="$WORK/commit_message_results.txt"

say()  { echo "   $*"; }
step() { echo; echo "== $*"; }
die()  { echo; echo "STOPPED: $*"; echo "Nothing has been committed and nothing has been pushed. Nothing was deleted, here or on hpc1."; exit 1; }
sha()  { sha256sum "$1" | cut -c1-64; }
clean() { [ -z "$(git -C "$1" status --porcelain --untracked-files=all)" ]; }
setaside() { local t n=0; t="$2.$(date +%Y%m%d_%H%M%S)"; while [ -e "$t" ]; do n=$((n + 1)); t="$2.$(date +%Y%m%d_%H%M%S).$n"; done; mv "$1" "$t"; }
# hpc1 through one connection: opened by the first call, kept, and closed when this script ends
RETRY="${CS6_RETRY:-20}"
CM="$HOME/.ssh/cm-d62q-%C"
SO=(-o ConnectTimeout=20 -o ControlMaster=auto -o "ControlPath=$CM" -o ControlPersist=15m -o ServerAliveInterval=15 -o ServerAliveCountMax=4)
exec 3>&2
closecm() { ssh -o "ControlPath=$CM" -O exit "$H" > /dev/null 2>&1 || true; }
openmaster() { ssh -o "ControlPath=$CM" -O check "$H" > /dev/null 2>&1 || ssh "${SO[@]}" -fN "$H" > /dev/null 2>&1 < /dev/null || true; }
trap closecm EXIT
rsh() {   # a command on hpc1; a login that fails (ssh's exit 255) is tried again, 4 times in all
  local k rc
  for k in 1 2 3 4; do
    rc=0; ssh "${SO[@]}" "$H" "$@" < /dev/null || rc=$?
    if [ "$rc" != 255 ]; then return "$rc"; fi
    if [ "$k" -lt 4 ]; then echo "   (hpc1 did not answer; trying again in $RETRY s, try $((k + 1)) of 4)" >&3; sleep "$RETRY"; fi
  done
  return 255
}
rcp() {   # a copy that fails is tried again, 3 times in all
  local k
  for k in 1 2 3; do
    if scp "${SO[@]}" "$@"; then return 0; fi
    if [ "$k" -lt 3 ]; then echo "   (the copy failed; trying again in $RETRY s, try $((k + 1)) of 3)" >&3; sleep "$RETRY"; fi
  done
  return 1
}

collect() {
  step "1. This PC (the band of $DESIGN: $DIR/$STEP, job $JOB)"
  for t in git ssh scp tar xz sha256sum python3 awk df; do command -v "$t" > /dev/null || die "$t is not installed on this PC."; done
  [ -d "$R/.git" ] || die "$R is not a git repository."
  [ -e "$C/.git" ] || die "$C is not a git repository."
  [ -d "$A" ] || die "the archive folder $A does not exist. Tell Claude where the PC archive lives."
  clean "$R" || die "the results repository has uncommitted or untracked files. If the harvest of another band is half way (its collect done, its commit not), finish that one first: one band at a time."
  clean "$C" || die "the code repository has uncommitted or untracked files."
  git -C "$R" fetch -q origin || die "could not fetch the results repository."
  git -C "$C" fetch -q origin || die "could not fetch the code repository."
  [ "$(git -C "$R" rev-parse HEAD)" = "$(git -C "$R" rev-parse origin/main)" ] || die "the results repository is not level with GitHub. Pull or push first."
  [ "$(git -C "$C" rev-parse HEAD)" = "$(git -C "$C" rev-parse origin/tier1-realism)" ] || die "the code repository is not level with GitHub. Pull or push first."
  [ -f "$R/$S/$DIR/INPUT_CHECKSUMS.sha256" ] && [ "$(sha "$R/$S/$DIR/INPUT_CHECKSUMS.sha256")" = "$PIN_INPUTS" ] || die "the committed $DIR inputs are not the ones this harvest was written for."
  local line f p
  while IFS= read -r line; do
    f="${line%%:*}"; p="${line##*:}"
    [ -f "$R/$S/$f" ] && [ "$(sha "$R/$S/$f")" = "$p" ] || die "the committed $f is not the one this harvest was written for."
  done <<< "$PINNED"
  for f in $NEEDS; do
    git -C "$C" cat-file -e "HEAD:phase2.2/$f" 2> /dev/null || die "$f is not committed in the code repository. The reader must be committed before it is run on any output."
    git -C "$C" diff --quiet HEAD -- "phase2.2/$f" || die "$f differs from its committed version."
  done
  [ "$(git -C "$R" ls-files "$S/$DIR/$STEP" | wc -l | tr -d ' ')" = 4 ] && [ ! -e "$R/$S/$DIR/$STEP/job.out" ] && [ ! -e "$R/$S/$DIR/$MAN" ] || die "the results repository already holds outputs of $STEP. This band has been collected before."
  [ -z "$(find "$R/$S" -maxdepth 1 -name "${RESPAT}_*.txt" -print -quit)" ] || die "a result document of the band of $DESIGN already exists."
  [ ! -e "$R/$S/$TSV" ] || die "$TSV already exists in the results repository."
  [ ! -e "$A/$S/$DIR/$ARC" ] || die "$A/$S/$DIR/$ARC already exists. This band has been collected before."
  HR="$(git -C "$R" rev-parse HEAD)"; HC="$(git -C "$C" rev-parse HEAD)"
  say "results $HR"; say "code    $HC"; say "archive folder $A"
  if [ -e "$WORK" ]; then setaside "$WORK" "$WORK.old" || die "could not set the old work folder $WORK aside."; fi
  mkdir -p "$WORK/x/$DIR" || die "could not create $WORK"

  step "2. Has the band's job ended? (plain qstat output from hpc1 follows)"
  openmaster
  Q="$(rsh "bash -lc 'qstat -u $U'" 2>&1)" || die "the queue on hpc1 could not be read. A failed query is never taken to mean a job has ended."
  echo "$Q" | sed 's/^/   | /'
  [ -n "$Q" ] || say "| (qstat printed nothing: no jobs of yours are queued or running)"
  LINE="$(echo "$Q" | awk -v n="$JNAME" '$4 == n {print $1 " " $10}' | head -n 1)"
  [ -z "$LINE" ] || die "the job of this band ($JNAME, ${LINE%% *}) is still in the queue (state ${LINE##* }). A band is never collected while its job is in the queue. Run this again when it has gone."
  rsh "[ -d $W/$DIR/$STEP ]" || die "on hpc1, $DIR/$STEP is missing, or hpc1 did not answer."
  rsh "[ -s $W/$DIR/$STEP/job.out ]" || die "on hpc1, $DIR/$STEP holds no job.out: the band never ran. There is nothing to collect."
  DONE="$(rsh "if [ -s $W/$DIR/job_$JOB.pbs.out ]; then grep -c '^finished: ' $W/$DIR/job_$JOB.pbs.out; else echo NOLOG; fi; [ -e $W/$DIR/.running_$JOB ] && echo LOCK || echo NOLOCK" 2>&1 | tr '\n' ' ')"
  SHORT=""
  case "$DONE" in
    "1 NOLOCK ")
      LAST="$(rsh "grep '^finished: ' $W/$DIR/job_$JOB.pbs.out | tail -n 1" 2> /dev/null | cut -c1-110)"
      say "$JOB: the log reaches its last line and the lock is gone: the job ran to its end ($LAST)" ;;
    *)
      case "$DONE" in *" LOCK "*) say "$JOB: the .running_$JOB lock is still there, though the job is not in the queue." ;; esac
      case "$DONE" in "0 "*) say "$JOB: the log does not reach its last line, which the job script writes when it ends." ;; esac
      case "$DONE" in "NOLOG "*) say "$JOB: there is no log of the job, or it is empty." ;; esac
      say "$JOB: so the job was cut short, most likely by its walltime."
      SHORT=yes ;;
  esac
  if [ -n "$SHORT" ]; then
    if [ "$ANYWAY" != "anyway" ]; then
      die "the job of this band did not run to its end. Send Claude this printout. A band that was cut short is collected with \"collect anyway\" and reported as not converged; it is taken up again only by a dated note (NOTE 13, section 5)."
    fi
    say "collect anyway: harvesting the band as it stands. The reader reports it as not converged, with what it had reached."
  fi

  step "3. On hpc1: the inputs that ran, the manifest of $STEP and its archive"
  cat > "$WORK/remote.sh" <<EOF
set -euo pipefail
cd $W/$DIR
[ "\$(grep -c "  $STEP/" INPUT_CHECKSUMS.sha256)" = 4 ]
grep "  $STEP/" INPUT_CHECKSUMS.sha256 | sha256sum -c --quiet -
echo "INPUTS \$(sha256sum INPUT_CHECKSUMS.sha256 | cut -c1-64)"
if [ ! -e $MAN ]; then
  { find $STEP -type f ! -name '*.part' | LC_ALL=C sort; if [ -f job_$JOB.pbs.out ]; then echo job_$JOB.pbs.out; fi; } | xargs sha256sum > $MAN.part
  mv $MAN.part $MAN
fi
sha256sum -c --quiet $MAN
echo "FILES \$(wc -l < $MAN)"
echo "BYTES \$(cut -c67- $MAN | xargs du -cb | tail -n 1 | cut -f1)"
if [ ! -e ../$ARC ]; then
  { cut -c67- $MAN; echo $MAN; } | tar -cf - -T - | xz -T1 -c > ../$ARC.part
  mv ../$ARC.part ../$ARC
fi
echo "ARCHIVE \$(sha256sum ../$ARC | cut -c1-64)"
echo "MEMBERS \$(tar -tJf ../$ARC | grep -vc '/\$')"
EOF
  K=0; RC=255
  while [ "$RC" = 255 ] && [ "$K" -lt 4 ]; do   # tried again only where the login itself failed, before the script began
    K=$((K + 1)); RC=0
    OUT="$(ssh "${SO[@]}" "$H" bash -s < "$WORK/remote.sh" 2>&1)" || RC=$?
    if [ "$RC" = 255 ]; then
      case "$OUT" in *INPUTS*) break ;; esac
      if [ "$K" -lt 4 ]; then say "(hpc1 did not answer; trying again in $RETRY s, try $((K + 1)) of 4)"; sleep "$RETRY"; fi
    fi
  done
  [ "$RC" = 0 ] || { echo "$OUT" | sed 's/^/   | /'; die "the collection on hpc1 failed. If it names a file that did not match, an input or an output changed on hpc1 after it was written. If hpc1 did not answer or the connection was lost, run this again in a few minutes: it is safe to run again."; }
  RIN="$(echo "$OUT" | awk '$1=="INPUTS"{print $2}')"; NFILES="$(echo "$OUT" | awk '$1=="FILES"{print $2}')"
  RSHA="$(echo "$OUT" | awk '$1=="ARCHIVE"{print $2}')"; NMEM="$(echo "$OUT" | awk '$1=="MEMBERS"{print $2}')"; NBYTES="$(echo "$OUT" | awk '$1=="BYTES"{print $2}')"
  [ "$RIN" = "$PIN_INPUTS" ] || die "hpc1 ran inputs whose checksum list is not the committed one."
  [ -n "$NFILES" ] && [ -n "$RSHA" ] && [ -n "$NMEM" ] && [ -n "$NBYTES" ] || die "hpc1's answer could not be read: $OUT"
  [ "$NMEM" = "$((NFILES + 1))" ] || die "the archive on hpc1 holds $NMEM files but the manifest lists $NFILES plus itself."
  say "the band's inputs on hpc1 are the committed ones; $NFILES files in the manifest of $STEP; archive of $NMEM members"
  NEED=$(( NBYTES / 1000000 + 500 ))
  mkdir -p "$A/$S/$DIR" || die "could not create $A/$S/$DIR"
  FA="$(df --output=avail -BM "$A/$S/$DIR" | tail -n 1 | tr -dc 0-9)"; FW="$(df --output=avail -BM "$WORK" | tail -n 1 | tr -dc 0-9)"
  say "$STEP takes $(( NBYTES / 1000000 )) MB on hpc1. Room needed: $NEED MB in the archive folder (it has $FA MB) and $NEED MB in the work folder $WORK (it has $FW MB)"
  [ -n "$FA" ] && [ "$FA" -ge "$NEED" ] || die "the archive folder has not enough room for the archive. Nothing was downloaded."
  [ -n "$FW" ] && [ "$FW" -ge "$NEED" ] || die "the work folder has not enough room for the unpacked check copy. Nothing was downloaded. Tell Claude: the work folder can be put on the hard drive."

  step "4. Download, and check the copy against hpc1's"
  [ ! -e "$A/$S/$DIR/$ARC.part" ] || setaside "$A/$S/$DIR/$ARC.part" "$A/$S/$DIR/$ARC.part.old" || die "could not set an old partial download aside."
  rcp -q "$H:$W/$ARC" "$A/$S/$DIR/$ARC.part" || die "the download failed. Nothing was placed."
  if [ "$(sha "$A/$S/$DIR/$ARC.part")" != "$RSHA" ]; then
    setaside "$A/$S/$DIR/$ARC.part" "$A/$S/$DIR/$ARC.bad" || die "the downloaded archive does not match hpc1's by sha256, and the bad copy could not be set aside."
    die "the downloaded archive does not match hpc1's by sha256. The bad copy was set aside in $A/$S/$DIR; run this again."
  fi
  mv "$A/$S/$DIR/$ARC.part" "$A/$S/$DIR/$ARC"
  ABYTES="$(wc -c < "$A/$S/$DIR/$ARC" | tr -d ' ')"
  say "$A/$S/$DIR/$ARC  $ABYTES bytes  sha256 $RSHA"

  step "5. Every member of the archive against hpc1's manifest, and against the repository's committed files"
  tar -xJf "$A/$S/$DIR/$ARC" -C "$WORK/x/$DIR" || die "the archive could not be unpacked."
  ( cd "$WORK/x/$DIR" && sha256sum -c --quiet "$MAN" ) || die "a member of the archive does not match hpc1's manifest."
  [ "$(find "$WORK/x/$DIR" -type f | wc -l | tr -d ' ')" = "$NMEM" ] || die "the unpacked archive does not hold $NMEM files."
  NTRK=0
  while IFS= read -r f; do
    g="${f#"$S/$DIR/"}"
    [ -e "$WORK/x/$DIR/$g" ] || die "$g is committed but is not on hpc1 any more."
    cmp -s "$WORK/x/$DIR/$g" "$R/$f" || die "$g on hpc1 is not the committed file."
    NTRK=$((NTRK + 1))
  done < <(git -C "$R" ls-files "$S/$DIR/$STEP")
  [ "$NTRK" = 4 ] || die "the repository holds $NTRK tracked files of $STEP, not its four inputs."
  say "all $NMEM members match the manifest; the $NTRK committed files of $STEP (its inputs) are the same on hpc1"

  step "6. Place the text outputs and write the records"
  python3 - "$WORK/x/$DIR" "$R" "$S/$DIR" "$A" "$S/$DIR/$ARC" "$ABYTES" "$RSHA" "$NMEM" "$HR" "$ARC" "$STEP" "$MAN" "$JOB" "$DESIGN" <<'PY' || die "placing the outputs failed; see the line above. Send Claude this output before running anything else."
import hashlib, os, re, shutil, subprocess, sys
src, repo, rel, arch, arcrel, abytes, asha, nmem, head, arcname, step, man, job, design = sys.argv[1:15]
dst = os.path.join(repo, rel)
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 16), b""):
            h.update(b)
    return h.hexdigest()
tracked = subprocess.run(["git", "-C", repo, "ls-files", rel], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
committed = set(os.path.relpath(t, rel) for t in tracked if t)
files = sorted(os.path.relpath(os.path.join(d, f), src) for d, _, fs in os.walk(src) for f in fs)
PER = ("job.out", "job.NEB.log", "job.interp", "job.final.interp", "job.property.txt", "STAGE_RESULT.txt")
inv, new = [], []
for p in files:
    parts = p.split("/")
    if p in committed:
        cat = "in_repo"
    elif len(parts) == 2 and parts[0] == step and (parts[1] in PER or ((parts[1].endswith(".xyz") or parts[1].endswith(".allxyz"))
                                                                       and not re.search(r"_ALL\.(QMRegion|activeRegion)_trj\.xyz$", parts[1]))):
        cat = "in_repo"; new.append(p)
    elif p in ("job_%s.pbs.out" % job, man):
        cat = "in_repo"; new.append(p)
    else:
        cat = "pc_only"
    inv.append((os.path.getsize(os.path.join(src, p)), cat, p))
for p in new:
    if os.path.getsize(os.path.join(src, p)) > 95 * 1000 * 1000:
        sys.exit("   REFUSED: %s is over 95 MB and cannot go into git." % p)
    if os.path.exists(os.path.join(dst, p)):
        sys.exit("   REFUSED: %s is already in the repository." % p)
    if subprocess.run(["git", "-C", repo, "check-ignore", "-q", os.path.join(rel, p)]).returncode == 0:
        sys.exit("   REFUSED: %s is covered by .gitignore; git add would skip it silently." % p)
for p in new:
    os.makedirs(os.path.dirname(os.path.join(dst, p)), exist_ok=True)
    shutil.copyfile(os.path.join(src, p), os.path.join(dst, p))
    if sha(os.path.join(src, p)) != sha(os.path.join(dst, p)):
        sys.exit("   REFUSED: %s did not copy byte for byte." % p)
with open(os.path.join(dst, "INVENTORY_%s.tsv" % job), "w") as f:
    f.write("bytes\tcategory\tpath\n")
    for b, c, p in inv:
        f.write("%d\t%s\t%s\n" % (b, c, p))
inrepo = [p for b, c, p in inv if c == "in_repo"]
with open(os.path.join(dst, "OUTPUTS_%s.sha256" % job), "w") as f:
    for p in inrepo:
        f.write("%s  %s\n" % (sha(os.path.join(dst, p)), p))
with open(os.path.join(dst, "PC_ARCHIVES_%s.tsv" % job), "w") as f:
    f.write("# PC archive (relative to the archive folder %s)\tbytes\tsha256\tmembers\n" % arch)
    f.write("%s\t%s\t%s\t%s\n" % (arcrel, abytes, asha, nmem))
out = os.path.join(dst, step, "job.out")
text = open(out, errors="replace").read() if os.path.isfile(out) else ""
pc = sorted(set(re.sub(r"\d+", "N", os.path.basename(p)) for b, c, p in inv if c == "pc_only"))
with open(os.path.join(dst, "README_%s.txt" % job), "w") as f:
    f.write("""d62q/%s, ROUND 3, PART 2c, THE BANDS, of DIAGNOSTIC 62 (NOTE 13, NOTE 14): the climbing-image band of %s
between its two free ends, the spheres fixed, as its job %s left it; every file of the band kept as a physical file, then
read (cs6_d62q_harvest.sh, cs6_d62q.py). The other bands of d62q are collected each by itself and have records of their own.

Rule (Jessica, 18 October 2026): every output file of a finished job is downloaded and kept as a
physical file, not only reported.

1. PC archive (PC_ARCHIVES_%s.tsv names the archive folder): the %d files of the band's folder and its job log as they
   stood on hpc1, together with hpc1's own manifest of them, %s. That is %s members in one
   %s, named from inside d62q. hpc1 wrote the manifest over its own files before the
   download; the archive was checked against hpc1's copy by sha256 after the download, and every archive member was
   checked against the manifest again where the archive lies.
2. In this repo, added by this harvest, in %s: job.out, job.NEB.log, job.interp, job.final.interp where ORCA wrote
   it, job.property.txt, every .xyz and .allxyz file of the band but the two copies of the path's history that hold
   fewer atoms (job_MEP_ALL.QMRegion_trj.xyz, job_MEP_ALL.activeRegion_trj.xyz), and the job script's own record
   STAGE_RESULT.txt where it wrote one; beside the folder: the PBS log job_%s.pbs.out,
   %s, INVENTORY_%s.tsv (every file with its size and category) and OUTPUTS_%s.sha256.
3. NOT in this repo (file names with their numbers written N):
   %s.
   Wavefunction and scratch files are excluded by this repository's own .gitignore, the split decided on 28 October 2026
   for Diagnostic 14. Every one of these files is in the PC archive with its sha256 in the manifest.
4. The harvest deletes nothing on hpc1.

ORCA's own words in job.out, counted: "THE NEB OPTIMIZATION HAS CONVERGED" %d; "ORCA TERMINATED NORMALLY" %d.

The inputs were committed and pushed before the band was submitted; the reader was committed and pushed before any band
was collected; the harvest started from results %s. The four inputs of the band were checked against hpc1's twice: by
sha256sum -c on hpc1 before the archive was made, and byte for byte between the archive's copies and this repository's.
""" % (step, design, job, job, len(files) - 1, man, nmem, arcname, step, job, man, job, job, ", ".join(pc) if pc else "nothing",
       text.count("THE NEB OPTIMIZATION HAS CONVERGED"), text.count("ORCA TERMINATED NORMALLY"), head[:8]))
print("   placed %d files; in job.out: \"THE NEB OPTIMIZATION HAS CONVERGED\" %d, \"ORCA TERMINATED NORMALLY\" %d"
      % (len(new), text.count("THE NEB OPTIMIZATION HAS CONVERGED"), text.count("ORCA TERMINATED NORMALLY")))
print("   kept in the PC archive only: %d files (%s)" % (len([1 for b, c, p in inv if c == "pc_only"]), ", ".join(pc)[:400] if pc else "nothing"))
PY

  step "7. Read: the committed reader, $READER, on the band of $DESIGN"
  RES="${RESPAT}_$(date +%Y%m%d).txt"
  if ! python3 "$C/phase2.2/$READER" --s6 "$R/$S" --band "$BT" --result "$R/$S/$RES" --tsv "$R/$S/$TSV" > "$WORK/reader.out" 2>&1; then
    cat "$WORK/reader.out"
    echo
    echo "THE READER STOPPED AT A GATE, so there is no result document."
    echo "The archive is on your PC and the outputs are in place in the results repository, uncommitted."
    echo "Do NOT run the commit step. Send Claude everything printed above."
    exit 2
  fi
  cat "$WORK/reader.out"
  [ -s "$R/$S/$RES" ] && [ -s "$R/$S/$TSV" ] || die "the reader ended without writing its result."

  {
    echo "$TITLE"
    echo
    echo "Read by the committed cs6_d62q.py under STAGE6_DIAGNOSTIC62_20261130.txt (section 2; section 3, 2c; R62.12), STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt (sections 4 and 5), STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt and STAGE6_DIAGNOSTIC62_NOTE15_20261224.txt (sections 4 a and 5); $RES holds the reading in full, and its last paragraph is quoted below. One band, as its job $JOB left it: how it ended, whether it is a band of this set-up between the committed ends, and its path on the band's own energy. It is not R62.12's reading: the top is not yet at TightOpt's two force thresholds and is not tested."
    echo
    awk -v RS= '{p=$0} END{gsub(/\n/," ",p); print p}' "$R/$S/$RES"
    echo
    echo "By R62.13 nothing here is quoted as a result and no design is kept or dropped."
    echo
    echo "Kept as physical files: the text outputs here, and all $NMEM files of the band in the PC archive (PC_ARCHIVES_$JOB.tsv, sha256 $RSHA). Nothing was deleted on hpc1."
    echo
    echo "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
    echo "Claude-Session: https://claude.ai/code/session_01F3vG9e2HqrawvyQuL6J8Ke"
  } > "$MSG"
  {
    echo "HR=$HR"; echo "HC=$HC"; echo "RES=$RES"; echo "RSHA=$RSHA"; echo "NMEM=$NMEM"
  } > "$STATE"

  step "COLLECTED (the band of $DESIGN). Nothing is committed yet."
  say "The result is $R/$S/$RES"
  say "The commit message that the next step will use is $MSG"
  say "The next step is: bash $C/phase2.2/cs6_d62q_harvest.sh $BT commit"
}

commit() {
  [ -s "$STATE" ] && [ -s "$MSG" ] || die "collect has not finished successfully for the band of $DESIGN, so there is nothing to commit."
  # shellcheck disable=SC1090
  . "$STATE"
  if [ "$(git -C "$R" rev-parse HEAD)" != "$HR" ]; then
    if git -C "$R" log -1 --format=%s | grep -qF "$TITLE"; then
      die "the reading of the band of $DESIGN is committed already (by an earlier run of this step). Nothing more to commit: the next step is the push."
    fi
    die "the results repository has moved since collect ran."
  fi
  [ "$(git -C "$C" rev-parse HEAD)" = "$HC" ] || die "the code repository has moved since collect ran."
  clean "$C" || die "the code repository has uncommitted or untracked files."
  [ -s "$R/$S/$RES" ] || die "the result document is missing."
  BAD="$(git -C "$R" status --porcelain --untracked-files=all | grep -vc -E "^\?\? $S/($DIR/$STEP/|$DIR/(HPC_MANIFEST|INVENTORY|OUTPUTS|PC_ARCHIVES|README)_$JOB\.(sha256|tsv|txt)\$|$DIR/job_$JOB\.pbs\.out\$|$TSV\$|$RES\$)" || true)"
  [ "$BAD" = 0 ] || die "the results repository holds changes that are not part of this harvest."
  [ -n "$(git -C "$R" status --porcelain --untracked-files=all)" ] || die "there is nothing to commit in the results repository."
  ( cd "$R/$S/$DIR" && sha256sum -c --quiet "OUTPUTS_$JOB.sha256" ) || die "a placed output no longer matches OUTPUTS_$JOB.sha256."
  git -C "$R" add "$S/$DIR/$STEP" "$S/$DIR/$MAN" "$S/$DIR/INVENTORY_$JOB.tsv" "$S/$DIR/OUTPUTS_$JOB.sha256" "$S/$DIR/PC_ARCHIVES_$JOB.tsv" "$S/$DIR/README_$JOB.txt" "$S/$TSV" "$S/$RES" || die "git add failed in the results repository."
  if [ -e "$R/$S/$DIR/job_$JOB.pbs.out" ]; then git -C "$R" add "$S/$DIR/job_$JOB.pbs.out" || die "git add failed in the results repository."; fi
  git -C "$R" commit -q -F "$MSG" || die "the results commit failed."
  clean "$R" || die "something is left uncommitted after the commit. Do not push; send Claude the output of git status."
  echo
  git -C "$R" log -1 --format='results committed: %h %s'
  echo "The code repository is unchanged: the reader and this script were committed before any band was collected."
  echo "Nothing has been pushed."
}

case "$MODE" in
  collect) collect ;;
  commit) commit ;;
  *) echo "usage: bash cs6_d62q_harvest.sh <03|06|10> <collect|collect anyway|commit>"; exit 1 ;;
esac
