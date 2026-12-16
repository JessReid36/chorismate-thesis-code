#!/bin/bash
# cs6_d62f_harvest.sh - bring round 3, part 2c, its first part, home (the folder d62f: the free control's chain at
# TightOpt and each design's two free ends, eleven steps in nine jobs; STAGE6_DIAGNOSTIC62_NOTE12_20261216.txt) when its
# nine jobs have ended, keep every file of d62f as a physical file, and read them.
#
#   bash cs6_d62f_harvest.sh collect
#        checks that the nine jobs have ended, archives the whole of d62f on hpc1, downloads and verifies the archive,
#        places the text outputs in the results repository, writes the records and runs the committed reader
#        cs6_d62f.py. It commits nothing.
#   bash cs6_d62f_harvest.sh collect anyway
#        the same, for a job that was cut short and is NOT going to be sent again. What never ran is reported by the
#        reader as not run.
#   bash cs6_d62f_harvest.sh commit
#        commits what collect placed, in the results repository. It does not push.
#
# The procedure is the harvest of NOTE 10 (cs6_d62m_harvest.sh), for the folder d62f and its nine jobs, which do not
# wait on one another. This part is read after the held chains: this script stops unless the results of part 2b and of
# NOTE 10 are committed, each exactly once. d62, d62h, d62t, d62r, d62o, d62g, d62k and d62m are not touched. Every
# tracked file of d62f (its inputs) is compared byte for byte with hpc1's; only files not yet tracked are placed. The
# archive folder is on Jessica's external drive and is given as CS6_ARCHIVE; the work folder can be given as CS6_WORK.
# Every call to hpc1 goes through one connection that is opened once and kept, and a login that fails is tried again by
# itself.
# Rule (Jessica, 18 October 2026): every output file of a finished job is downloaded and kept as a physical file.
# Split decided 28 October 2026 for Diagnostic 14: every file into a sha256-checked archive on the PC, the text outputs
# and a manifest of every archived file into git.
# This script deletes nothing, on hpc1 or on the PC. On hpc1 it writes two things: d62f/HPC_MANIFEST.sha256 and the
# archive beside d62f.
set -uo pipefail

R="${CS6_RESULTS:-$HOME/Desktop/chorismate-thesis-results}"
C="${CS6_CODE:-$HOME/Desktop/chorismate-thesis-code}"
A="${CS6_ARCHIVE:-$HOME/Desktop/chorismate-hpc-archive}"
H="${CS6_HPC:-18660916@hpc}"
U=18660916
S=phase2.2/cs_stage6
W=/home/18660916/system_development/phase2.2/cs_stage6

DIR=d62f; NSTEP=11
LEVELS="FTT FQT FPT FR03 FP03 FR06 FP06 FR10 FP10"
declare -A NAME=([FTT]=cm62f_tt [FQT]=cm62f_qt [FPT]=cm62f_pt [FR03]=cm62f_r03 [FP03]=cm62f_p03 [FR06]=cm62f_r06 [FP06]=cm62f_p06 [FR10]=cm62f_r10 [FP10]=cm62f_p10)
declare -A PARENT=([FTT]=- [FQT]=- [FPT]=- [FR03]=- [FP03]=- [FR06]=- [FP06]=- [FR10]=- [FP10]=-)
PIN_INPUTS=e4a32c2d9293f0dd16c7ec75ed26cb6635babc3d6b141dc08a65fcbcaf84c4ff
PIN_PREREG=c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a
PIN_NOTE=726fdcea9469236950bf7e1d85aeaf08f0bf3aa9ee68ab15b2cc9eccf3951684
PIN_AMEND2=5e111fbce304f77e981acf9ca32a3c330e858c1e9d5e71c348706f22a7b786f0
PIN_NOTE9=46fe3cd8898cb5c9a5ce67f2cf1e77e3cb2896d3c8e10722153e2ef5e1d67276
PIN_2A=f3bd2bd81aebb806ba8e6d648611182b39ecc9f921b5bb76f51c0928a7f60de3
PIN_R10=1ebbc3c12f02cb2512988f69d2515dd3125de1188b1837ec442a3ed0fb2ce20e
PRE=STAGE6_DIAGNOSTIC62_20261130.txt; NOTE=STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt; AMEND2=STAGE6_DIAGNOSTIC62_AMENDMENT2_20261209.txt; NOTE9=STAGE6_DIAGNOSTIC62_NOTE12_20261216.txt
R2A=STAGE6_DIAGNOSTIC62_ROUND3_2B_RESULT_20261211.txt
R10=STAGE6_DIAGNOSTIC62_NOTE10_RESULT_20261216.txt
RESPAT=STAGE6_DIAGNOSTIC62_ROUND3_2C_PART1_RESULT; TSV=d62f.tsv
READER=cs6_d62f.py; NEEDS="cs6_d62f.py cs6_d62f_harvest.sh cs6_d62f_prepare.py cs6_d62_stage4.py cs6_d62b.py cs6_d62a.py cs6_d62_prepare.py cs6_d40.py cs6_d33b.py cs6_d56.py cs6_d53.py cs6_audit.py wp4_analyse.py cs5_grid.py"
TITLE="[retained-final] d62 round 3, 2c, part 1: the free control at TightOpt and the designs' free ends, read"

ANYWAY="${2:-}"
ARC="hpc_all_files_d62f.tar.xz"
MAN="HPC_MANIFEST.sha256"
PREREG="$R/$S/$PRE"
NOTEF="$R/$S/$NOTE"
AMEND2F="$R/$S/$AMEND2"
NOTE9F="$R/$S/$NOTE9"
WORK="${CS6_WORK:-$HOME/Downloads/cs_d62f_harvest_work}"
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
CM="$HOME/.ssh/cm-d62f-%C"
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
  step "1. This PC ($DIR, round 3, part 2c, first part)"
  for t in git ssh scp tar xz sha256sum python3 awk df; do command -v "$t" > /dev/null || die "$t is not installed on this PC."; done
  [ -d "$R/.git" ] || die "$R is not a git repository."
  [ -e "$C/.git" ] || die "$C is not a git repository."
  [ -d "$A" ] || die "the archive folder $A does not exist. Tell Claude where the PC archive lives."
  clean "$R" || die "the results repository has uncommitted or untracked files. If a previous harvest stopped half way, send Claude its output."
  clean "$C" || die "the code repository has uncommitted or untracked files."
  git -C "$R" fetch -q origin || die "could not fetch the results repository."
  git -C "$C" fetch -q origin || die "could not fetch the code repository."
  [ "$(git -C "$R" rev-parse HEAD)" = "$(git -C "$R" rev-parse origin/main)" ] || die "the results repository is not level with GitHub. Pull or push first."
  [ "$(git -C "$C" rev-parse HEAD)" = "$(git -C "$C" rev-parse origin/tier1-realism)" ] || die "the code repository is not level with GitHub. Pull or push first."
  [ -f "$R/$S/$DIR/INPUT_CHECKSUMS.sha256" ] && [ "$(sha "$R/$S/$DIR/INPUT_CHECKSUMS.sha256")" = "$PIN_INPUTS" ] || die "the committed $DIR inputs are not the ones this harvest was written for."
  [ -f "$PREREG" ] && [ "$(sha "$PREREG")" = "$PIN_PREREG" ] || die "the committed $PRE is not the one this harvest was written for."
  [ -f "$NOTEF" ] && [ "$(sha "$NOTEF")" = "$PIN_NOTE" ] || die "the committed $NOTE is not the one this harvest was written for."
  [ -f "$AMEND2F" ] && [ "$(sha "$AMEND2F")" = "$PIN_AMEND2" ] || die "the committed $AMEND2 is not the one this harvest was written for."
  [ -f "$NOTE9F" ] && [ "$(sha "$NOTE9F")" = "$PIN_NOTE9" ] || die "the committed $NOTE9 is not the one this harvest was written for."
  for f in $NEEDS; do
    git -C "$C" cat-file -e "HEAD:phase2.2/$f" 2> /dev/null || die "$f is not committed in the code repository. The reader must be committed before it is run on any output."
    git -C "$C" diff --quiet HEAD -- "phase2.2/$f" || die "$f differs from its committed version."
  done
  git -C "$R" cat-file -e "HEAD:$S/d62/HPC_MANIFEST.sha256" 2> /dev/null || die "round 1's chains are not committed in the results repository."
  git -C "$R" cat-file -e "HEAD:$S/d62h/HPC_MANIFEST.sha256" 2> /dev/null || die "NOTE 3's re-optimisations are not committed in the results repository."
  git -C "$R" cat-file -e "HEAD:$S/d62t/HPC_MANIFEST.sha256" 2> /dev/null && [ "$(git -C "$R" ls-files "$S" | grep -cE "^$S/STAGE6_DIAGNOSTIC62_AMENDMENT1_CONTROL_RESULT_[0-9]{8}\.txt\$")" = 1 ] || die "the control at TightOpt (d62t) is not committed with exactly one result. By AMENDMENT 1, A1.5, round 3 stands on it."
  [ "$(git -C "$R" ls-files "$S" | grep -cE "^$S/STAGE6_DIAGNOSTIC62_ROUND3_2A_RESULT_[0-9]{8}\.txt\$")" = 1 ] && git -C "$R" cat-file -e "HEAD:$S/d62g/HPC_MANIFEST.sha256" 2> /dev/null || die "the result of 2a is not committed with exactly one result."
  [ "$(git -C "$R" ls-files "$S" | grep -cE "^$S/STAGE6_DIAGNOSTIC62_ROUND3_2B_RESULT_[0-9]{8}\.txt\$")" = 1 ] && [ "$(git -C "$R" show "HEAD:$S/$R2A" 2> /dev/null | sha256sum | cut -c1-64)" = "$PIN_2A" ] && git -C "$R" cat-file -e "HEAD:$S/d62k/HPC_MANIFEST.sha256" 2> /dev/null || die "the result of round 3, part 2b, is not committed as this harvest has it. This part is read after it."
  [ "$(git -C "$R" ls-files "$S" | grep -cE "^$S/STAGE6_DIAGNOSTIC62_NOTE10_RESULT_[0-9]{8}\.txt\$")" = 1 ] && [ "$(git -C "$R" show "HEAD:$S/$R10" 2> /dev/null | sha256sum | cut -c1-64)" = "$PIN_R10" ] && git -C "$R" cat-file -e "HEAD:$S/d62m/HPC_MANIFEST.sha256" 2> /dev/null || die "the result of NOTE 10 is not committed as this harvest has it. This part is read after it."
  for x in d62r d62o; do git -C "$R" cat-file -e "HEAD:$S/$x/HPC_MANIFEST.sha256" 2> /dev/null && git -C "$R" cat-file -e "HEAD:$S/$x.tsv" 2> /dev/null || die "$x is not committed in the results repository with its table. The reader sets each reactant end beside it."; done
  [ ! -e "$R/$S/$DIR/$MAN" ] && [ -z "$(git -C "$R" ls-files "$S/$DIR" | grep -E "^$S/$DIR/F(t|_n[0-9]+)_[a-z]+/job\.out\$" | head -n 1)" ] || die "the results repository already holds outputs of $DIR. This harvest has been run before."
  [ -z "$(find "$R/$S" -maxdepth 1 -name "${RESPAT}_*.txt" -print -quit)" ] || die "a result document of round 3, part 2c, first part, already exists."
  [ ! -e "$A/$S/$DIR/$ARC" ] || die "$A/$S/$DIR/$ARC already exists. This harvest has been run before."
  HR="$(git -C "$R" rev-parse HEAD)"; HC="$(git -C "$C" rev-parse HEAD)"
  say "results $HR"; say "code    $HC"; say "archive folder $A"
  if [ -e "$WORK" ]; then setaside "$WORK" "$WORK.old" || die "could not set the old work folder $WORK aside."; fi
  mkdir -p "$WORK/x/$DIR" || die "could not create $WORK"

  step "2. Have the nine jobs ended? (plain qstat output from hpc1 follows)"
  openmaster
  Q="$(rsh "bash -lc 'qstat -u $U'" 2>&1)" || die "the queue on hpc1 could not be read. A failed query is never taken to mean a job has ended."
  echo "$Q" | sed 's/^/   | /'
  [ -n "$Q" ] || say "| (qstat printed nothing: no jobs of yours are queued or running)"
  declare -A ST
  SHORT=""; WAIT=""; STUCK=""
  for L in $LEVELS; do
    P="${PARENT[$L]}"; PS="-"; [ "$P" = "-" ] || PS="${ST[$P]}"
    LINE="$(echo "$Q" | awk -v n="${NAME[$L]}" '$4 == n {print $1 " " $10}' | head -n 1)"
    if [ -n "$LINE" ]; then
      ID="${LINE%% *}"; QS="${LINE##* }"
      if [ "$QS" = "H" ] && { [ "$PS" = "failed" ] || [ "$PS" = "never" ] || [ "$PS" = "short" ]; }; then
        ST[$L]=never; STUCK="$STUCK ${ID%%.*}"
        say "$L (${NAME[$L]}): in the queue, held behind $P, which did not end without error. It can never run."
      else
        ST[$L]=queued; WAIT="$WAIT $L"
        say "$L (${NAME[$L]}): still in the queue (state $QS)."
      fi
      continue
    fi
    DONE="$(rsh "if [ -s $W/$DIR/job_$L.pbs.out ]; then grep -c '^finished: ' $W/$DIR/job_$L.pbs.out; else echo NOLOG; fi; [ -e $W/$DIR/.running_$L ] && echo LOCK || echo NOLOCK" 2>&1 | tr '\n' ' ')"
    case "$DONE" in
      "1 NOLOCK ")
        LAST="$(rsh "grep '^finished: ' $W/$DIR/job_$L.pbs.out | tail -n 1" 2> /dev/null | cut -c1-70)"
        case "$LAST" in
          "finished: FAILED"*) ST[$L]=failed; say "$L: the job ran to its end and a step did not pass its in-job check ($LAST). The jobs waiting on it do not run. The reader reads what is there." ;;
          *) ST[$L]=ok; say "$L: the log reaches its last line and the lock is gone: the job ran to its end ($LAST)" ;;
        esac ;;
      "NOLOG NOLOCK ")
        if [ "$PS" = "failed" ] || [ "$PS" = "never" ] || [ "$PS" = "short" ]; then
          ST[$L]=never; say "$L: never started, because it waits on $P, which did not end without error. There is nothing to wait for."
        else
          ST[$L]=short; SHORT="$SHORT $L"; say "$L: there is no log, so the job was never submitted, or has not written its log yet."
        fi ;;
      *)
        case "$DONE" in *" LOCK "*) say "$L: the .running_$L lock is still there, though the job is not in the queue." ;; esac
        case "$DONE" in "0 "*) say "$L: the log does not reach its last line, which the job script writes when it ends." ;; esac
        say "$L: so the job was cut short, most likely by its walltime."
        ST[$L]=short; SHORT="$SHORT $L" ;;
    esac
  done
  [ -z "$WAIT" ] || die "these jobs are still in the queue:$WAIT. That is expected while they run: run this again when they have gone."
  if [ -n "$STUCK" ]; then
    echo
    echo "   Jobs held behind a job that failed stay in the queue for ever unless they are removed. To remove them, run this line"
    echo "   yourself, then run this block again (nothing of their folders is touched; they hold only committed inputs):"
    echo "      ssh $H \"bash -lc 'qdel$STUCK'\""
    die "jobs are held in the queue behind a job that did not end without error (job numbers:$STUCK). Nothing was removed."
  fi
  rsh "[ -d $W/$DIR ]" || die "on hpc1, $DIR is missing, or hpc1 did not answer."
  if [ -n "$SHORT" ]; then
    if [ "$ANYWAY" != "anyway" ]; then
      die "these jobs did not run to their end:$SHORT. If a job was never submitted, run block F4 of this part's input bundle again: it submits only the jobs that have no record. If a job was cut short, send Claude this printout: no job script makes a run a second time, so the job is not simply sent again."
    fi
    say "collect anyway: harvesting as it stands. What never ran will be reported as not run."
  fi

  step "3. On hpc1: the inputs that ran, the manifest of all of $DIR and its archive"
  cat > "$WORK/remote.sh" <<EOF
set -euo pipefail
cd $W/$DIR
sha256sum -c --quiet INPUT_CHECKSUMS.sha256
echo "INPUTS \$(sha256sum INPUT_CHECKSUMS.sha256 | cut -c1-64)"
if [ ! -e $MAN ]; then
  find . -type f ! -name '$MAN' ! -name '*.part' | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > $MAN.part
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
  say "inputs on hpc1 are the committed ones; $NFILES files in the manifest of $DIR; archive of $NMEM members"
  NEED=$(( NBYTES / 1000000 + 500 ))
  mkdir -p "$A/$S/$DIR" || die "could not create $A/$S/$DIR"
  FA="$(df --output=avail -BM "$A/$S/$DIR" | tail -n 1 | tr -dc 0-9)"; FW="$(df --output=avail -BM "$WORK" | tail -n 1 | tr -dc 0-9)"
  say "$DIR takes $(( NBYTES / 1000000 )) MB on hpc1. Room needed: $NEED MB in the archive folder (it has $FA MB) and $NEED MB in the work folder $WORK (it has $FW MB)"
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
  done < <(git -C "$R" ls-files "$S/$DIR")
  say "all $NMEM members match the manifest; the $NTRK committed files of $DIR (its inputs) are the same on hpc1"

  step "6. Place the text outputs and write the records"
  python3 - "$WORK/x/$DIR" "$R" "$S/$DIR" "$A" "$S/$DIR/$ARC" "$ABYTES" "$RSHA" "$NMEM" "$HR" "$ARC" "$NSTEP" "$MAN" <<'PY' || die "placing the outputs failed; see the line above. Send Claude this output before running anything else."
import hashlib, os, re, shutil, subprocess, sys
src, repo, rel, arch, arcrel, abytes, asha, nmem, head, arcname, nstep, man = sys.argv[1:13]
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
PER = ("job.out", "job.property.txt", "job.engrad", "job.inp", "substrate.xyz", "pc.pc", "STAGE_RESULT.txt", "STAGE_RESULT_2.txt")
SUF = (".xyz", ".hess", ".opt")
inv, new = [], []
for p in files:
    parts = p.split("/")
    if p in committed:
        cat = "in_repo"
    elif (len(parts) in (2, 3) and (parts[-1] in PER or parts[-1].endswith(SUF))) or re.match(r"^job_[A-Z0-9]+\.pbs\.out$", p) or p == man:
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
with open(os.path.join(dst, "INVENTORY.tsv"), "w") as f:
    f.write("bytes\tcategory\tpath\n")
    for b, c, p in inv:
        f.write("%d\t%s\t%s\n" % (b, c, p))
inrepo = [p for b, c, p in inv if c == "in_repo"]
with open(os.path.join(dst, "OUTPUTS.sha256"), "w") as f:
    for p in inrepo:
        f.write("%s  %s\n" % (sha(os.path.join(dst, p)), p))
with open(os.path.join(dst, "PC_ARCHIVES.tsv"), "w") as f:
    f.write("# PC archive (relative to the archive folder %s)\tbytes\tsha256\tmembers\n" % arch)
    f.write("%s\t%s\t%s\t%s\n" % (arcrel, abytes, asha, nmem))
steps = sorted(set(p.split("/")[0] for p in committed if re.match(r"^F(t|_n[0-9]+)_[a-z]+/", p)))
if len(steps) != int(nstep):
    sys.exit("   REFUSED: the repository holds %d step folders of d62f, not %s." % (len(steps), nstep))
outs = [r for r in steps if os.path.isfile(os.path.join(dst, r, "job.out"))]
norm = [r for r in outs if "ORCA TERMINATED NORMALLY" in open(os.path.join(dst, r, "job.out"), errors="replace").read()]
sps = sorted(p for p in new if p.count("/") == 2 and p.endswith("/job.out"))
pc = sorted(set(os.path.basename(p) for b, c, p in inv if c == "pc_only"))
with open(os.path.join(dst, "README.txt"), "w") as f:
    f.write("""d62f, ROUND 3, PART 2c, ITS FIRST PART, of DIAGNOSTIC 62 (NOTE 12): the free control's chain brought to ORCA's
TightOpt thresholds (Ft_ts, Ft_tsfreq, Ft_rirc, Ft_rircfreq, Ft_pirc; four single points after each optimisation), and
each design's two free ends (F_<design>_rirc, F_<design>_pirc; six single points after each), begun from the free
control's minimised ends of round 1 with the design's spheres; every file of d62f kept as a physical file, then read
(cs6_d62f_harvest.sh, cs6_d62f.py).

Rule (Jessica, 18 October 2026): every output file of a finished job is downloaded and kept as a
physical file, not only reported.

1. PC archive (PC_ARCHIVES.tsv names the archive folder): the %d files of d62f as they stood on hpc1,
   together with hpc1's own manifest of them, %s. That is %s members in one
   %s, named from inside d62f. hpc1 wrote the manifest over its own files before
   the download; the archive was checked against hpc1's copy by sha256 after the download, and every
   archive member was checked against the manifest again where the archive lies.
2. In this repo, added by this harvest: for each step its job.out, job.property.txt, job.engrad, every
   .xyz, .hess and .opt file, and the in-job program's own record STAGE_RESULT.txt; for the single
   points that follow an optimisation also the job.inp, substrate.xyz and pc.pc the in-job program formed;
   the PBS logs job_<job>.pbs.out; %s, INVENTORY.tsv (every file with its size and category) and
   OUTPUTS.sha256.
3. NOT in this repo: %s.
   Wavefunction and scratch files are excluded by this repository's own .gitignore, the split decided
   on 28 October 2026 for Diagnostic 14. Every one of these files is in the PC archive with its sha256
   in the manifest.
4. The harvest deletes nothing on hpc1.

job.out is present for %d of the %d steps and reports normal termination in %d; %d single points that
follow an optimisation have an output. A step whose job stopped before it has no output: that is a
result and is kept as it is; the reader reports it.

The inputs were committed and pushed before any job was submitted; the harvest started from
results %s. Every tracked file of d62f was checked against hpc1's twice: by sha256sum -c on hpc1
before the archive was made, and byte for byte between the archive's copies and this repository's.
""" % (len(files) - 1, man, nmem, arcname, man, ", ".join(pc) if pc else "nothing", len(outs), len(steps), len(norm), len(sps), head[:8]))
print("   placed %d files; job.out present for %d of %d steps, normal termination in %d; %d single points after an optimisation" % (len(new), len(outs), len(steps), len(norm), len(sps)))
print("   kept in the PC archive only: %s" % (", ".join(pc) if pc else "nothing"))
PY

  step "7. Read: the committed reader, $READER"
  RES="${RESPAT}_$(date +%Y%m%d).txt"
  if ! python3 "$C/phase2.2/$READER" --res "$R" --code "$C" --prereg "$PREREG" --amend1 "$NOTEF" --amend2 "$AMEND2F" --note "$NOTE9F" --result "$R/$S/$RES" --tsv "$R/$S/$TSV" > "$WORK/reader.out" 2>&1; then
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
    echo "Read by the committed cs6_d62f.py under STAGE6_DIAGNOSTIC62_20261130.txt (section 3, 2c; section 4), $NOTE (A1.1, A1.2, A1.3 e, A1.5), $AMEND2 (A2.2, A2.4, A2.5) and $NOTE9 (section 5), after the held chains were committed; $RES holds the reading in full, and its last paragraph is quoted below. The free control's TS, reactant end and product end at TightOpt with the counts at the TS and at the reactant end, B(control, free) where it can be formed, and each design's two free ends by section 4. No band is formed or read."
    echo
    awk -v RS= '{p=$0} END{gsub(/\n/," ",p); print p}' "$R/$S/$RES"
    echo
    echo "By R62.13 nothing here is quoted as a result and no design is kept or dropped on it."
    echo
    echo "Kept as physical files: the text outputs here, and all $NMEM files of d62f in the PC archive (PC_ARCHIVES.tsv, sha256 $RSHA). Nothing was deleted on hpc1."
    echo
    echo "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
    echo "Claude-Session: https://claude.ai/code/session_01F3vG9e2HqrawvyQuL6J8Ke"
  } > "$MSG"
  {
    echo "HR=$HR"; echo "HC=$HC"; echo "RES=$RES"; echo "RSHA=$RSHA"; echo "NMEM=$NMEM"
  } > "$STATE"

  step "COLLECTED ($DIR, round 3, part 2c, first part). Nothing is committed yet."
  say "The result is $R/$S/$RES"
  say "The commit message that the next step will use is $MSG"
  say "The next step is: bash $C/phase2.2/cs6_d62f_harvest.sh commit"
}

commit() {
  [ -s "$STATE" ] && [ -s "$MSG" ] || die "collect has not finished successfully for $DIR, so there is nothing to commit."
  # shellcheck disable=SC1090
  . "$STATE"
  if [ "$(git -C "$R" rev-parse HEAD)" != "$HR" ]; then
    if git -C "$R" log -1 --format=%s | grep -qF "$TITLE"; then
      die "the result of round 3, part 2c, first part, is committed already (by an earlier run of this step). Nothing more to commit: the next step is the push."
    fi
    die "the results repository has moved since collect ran."
  fi
  [ "$(git -C "$C" rev-parse HEAD)" = "$HC" ] || die "the code repository has moved since collect ran."
  clean "$C" || die "the code repository has uncommitted or untracked files."
  [ -s "$R/$S/$RES" ] || die "the result document is missing."
  BAD="$(git -C "$R" status --porcelain --untracked-files=all | grep -vc -E "^\?\? $S/($DIR/|$TSV\$|$RES\$)" || true)"
  [ "$BAD" = 0 ] || die "the results repository holds changes that are not part of this harvest."
  [ -n "$(git -C "$R" status --porcelain --untracked-files=all)" ] || die "there is nothing to commit in the results repository."
  ( cd "$R/$S/$DIR" && sha256sum -c --quiet OUTPUTS.sha256 ) || die "a placed output no longer matches OUTPUTS.sha256."
  git -C "$R" add "$S/$DIR" "$S/$TSV" "$S/$RES" || die "git add failed in the results repository."
  git -C "$R" commit -q -F "$MSG" || die "the results commit failed."
  clean "$R" || die "something is left uncommitted after the commit. Do not push; send Claude the output of git status."
  echo
  git -C "$R" log -1 --format='results committed: %h %s'
  echo "The code repository is unchanged: the reader and this script were committed before any output of d62f was read."
  echo "Nothing has been pushed."
}

case "${1:-}" in
  collect) collect ;;
  commit) commit ;;
  *) echo "usage: bash cs6_d62f_harvest.sh <collect|collect anyway|commit>"; exit 1 ;;
esac
