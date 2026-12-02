#!/bin/bash
# cs6_d62b2_harvest.sh - the chains' harvest of STAGE 6, DIAGNOSTIC 62, round 1, SECOND VERSION: it is the committed
# cs6_d62b_harvest.sh, and it also waits for the four jobs that continue the free chain under
# STAGE6_DIAGNOSTIC62_NOTE2_20261202.txt (FFI2, FRI2, FRF2, FPI2), checks the continuation's seven files on hpc1 against
# their committed checksums, and places a step's second in-job record (STAGE_RESULT_2.txt) beside its first. The committed
# reader cs6_d62b.py is used unchanged. What follows is the first version's own description.
#
# cs6_d62b_harvest.sh - bring the CHAINS of STAGE 6, DIAGNOSTIC 62, round 1 home when they have ended, keep every file
# of d62 as a physical file, and read the chains.
#
#   bash cs6_d62b2_harvest.sh collect
#        checks that the ten jobs of the two chains have ended, archives the whole of d62 on hpc1, downloads and
#        verifies the archive, places the text outputs in the results repository, writes the records and runs the
#        committed reader. It commits nothing.
#   bash cs6_d62b2_harvest.sh collect anyway
#        the same, for jobs that were cut short and are NOT going to be sent again. What never ran is reported by
#        the reader as not run.
#   bash cs6_d62b2_harvest.sh commit
#        commits what collect placed, in the results repository. It does not push.
#
# The first part (1a, 1b and the two reactants) is harvested and committed before this, by cs6_d62a_harvest.sh;
# this script stops if it is not. The procedure is that script's, with these differences. The jobs are the chains'
# ten (FTS FFI FRI FRF FPI and HTS HFI HRI HRF HPI). A job that waits on another runs only if that one ended
# without error ("afterok"): a job that never started because the job before it failed, or never started itself,
# can never run, so it is named and is not waited for. A job still in the queue in state H behind a failed job is
# named too, and the harvest stops: removing it from the queue is a line Jessica runs, nothing is removed here.
# The archive is the WHOLE of d62 as it stands at the end (hpc_all_files_d62.tar.xz, HPC_MANIFEST.sha256), so the
# first part's files are in it a second time: complete beyond doubt, and small. Every tracked file of d62, inputs
# and the first part's committed outputs alike, is compared byte for byte with hpc1's; only files not yet tracked
# are placed. The archive folder is on Jessica's external drive and is given as CS6_ARCHIVE; the work folder can
# be given as CS6_WORK.
# Rule (Jessica, 18 October 2026): every output file of a finished job is downloaded and kept as a physical file.
# Split decided 28 October 2026 for Diagnostic 14: every file into a sha256-checked archive on the PC, the text
# outputs and a manifest of every archived file into git.
# This script deletes nothing, on hpc1 or on the PC. On hpc1 it writes two things: d62/HPC_MANIFEST.sha256 and
# the archive beside d62.
set -uo pipefail

R="${CS6_RESULTS:-$HOME/Desktop/chorismate-thesis-results}"
C="${CS6_CODE:-$HOME/Desktop/chorismate-thesis-code}"
A="${CS6_ARCHIVE:-$HOME/Desktop/chorismate-hpc-archive}"
H="${CS6_HPC:-18660916@hpc}"
U=18660916
S=phase2.2/cs_stage6
W=/home/18660916/system_development/phase2.2/cs_stage6

DIR=d62; NSTEP=12
LEVELS="FTS FFI FRI FRF FPI FFI2 FRI2 FRF2 FPI2 HTS HFI HRI HRF HPI"
declare -A NAME=([FTS]=cm62f_ts [FFI]=cm62f_fi [FRI]=cm62f_ri [FRF]=cm62f_rf [FPI]=cm62f_pi [FFI2]=cm62f_fi2 [FRI2]=cm62f_ri2 [FRF2]=cm62f_rf2 [FPI2]=cm62f_pi2 [HTS]=cm62h_ts [HFI]=cm62h_fi [HRI]=cm62h_ri [HRF]=cm62h_rf [HPI]=cm62h_pi)
declare -A PARENT=([FTS]=- [FFI]=FTS [FRI]=FFI [FRF]=FRI [FPI]=FFI [FFI2]=- [FRI2]=FFI2 [FRF2]=FRI2 [FPI2]=FFI2 [HTS]=- [HFI]=HTS [HRI]=HFI [HRF]=HRI [HPI]=HFI)
PIN_INPUTS="$(git -C "$R" show "HEAD:$S/$DIR/INPUT_CHECKSUMS.sha256" 2>/dev/null | sha256sum | cut -c1-64)"
PIN_PREREG=c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a
PRE=STAGE6_DIAGNOSTIC62_20261130.txt; RESPAT=STAGE6_DIAGNOSTIC62_ROUND1B_RESULT; TSV=d62b.tsv
READER=cs6_d62b.py; NEEDS="cs6_d62b.py cs6_d62b2_harvest.sh cs6_d62_stage2.py cs6_d62_prepare2.py cs6_d62a.py cs6_d62_prepare.py cs6_d62_stage.py cs6_d40.py cs6_d33b.py cs6_d56.py wp4_analyse.py cs5_grid.py"
TITLE="[retained-final] d62 round 1, the chains: the control's transition state, path and barrier, free and held"

ANYWAY="${2:-}"
ARC="hpc_all_files_d62.tar.xz"
MAN="HPC_MANIFEST.sha256"
PREREG="$R/$S/$PRE"
WORK="${CS6_WORK:-$HOME/Downloads/cs_d62b_harvest_work}"
STATE="$WORK/state.env"
MSG="$WORK/commit_message_results.txt"

say()  { echo "   $*"; }
step() { echo; echo "== $*"; }
die()  { echo; echo "STOPPED: $*"; echo "Nothing has been committed and nothing has been pushed. Nothing was deleted, here or on hpc1."; exit 1; }
sha()  { sha256sum "$1" | cut -c1-64; }
clean() { [ -z "$(git -C "$1" status --porcelain --untracked-files=all)" ]; }
setaside() { local t n=0; t="$2.$(date +%Y%m%d_%H%M%S)"; while [ -e "$t" ]; do n=$((n + 1)); t="$2.$(date +%Y%m%d_%H%M%S).$n"; done; mv "$1" "$t"; }

collect() {
  step "1. This PC ($DIR, the chains)"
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
  for f in $NEEDS; do
    git -C "$C" cat-file -e "HEAD:phase2.2/$f" 2> /dev/null || die "$f is not committed in the code repository. The reader must be committed before it is run on any output."
    git -C "$C" diff --quiet HEAD -- "phase2.2/$f" || die "$f differs from its committed version."
  done
  git -C "$R" cat-file -e "HEAD:$S/$DIR/INPUT_CHECKSUMS_2.sha256" 2> /dev/null || die "the continuation's inputs (NOTE 2) are not committed in the results repository."
  git -C "$R" cat-file -e "HEAD:$S/$DIR/HPC_MANIFEST_a.sha256" 2> /dev/null || die "the first part of round 1 is not committed in the results repository. Run its H1, H2 and H3 first: the chains are read after it."
  [ ! -e "$R/$S/$DIR/$MAN" ] && [ -z "$(git -C "$R" ls-files "$S/$DIR" | grep -E "^$S/$DIR/[FH]_(ts|tsfreq|irc|rirc|rircfreq|pirc)/job\.out\$" | head -n 1)" ] || die "the results repository already holds outputs of the chains. This harvest has been run before."
  [ -z "$(find "$R/$S" -maxdepth 1 -name "${RESPAT}_*.txt" -print -quit)" ] || die "a result document for the chains already exists."
  [ ! -e "$A/$S/$DIR/$ARC" ] || die "$A/$S/$DIR/$ARC already exists. This harvest has been run before."
  HR="$(git -C "$R" rev-parse HEAD)"; HC="$(git -C "$C" rev-parse HEAD)"
  say "results $HR"; say "code    $HC"; say "archive folder $A"
  if [ -e "$WORK" ]; then setaside "$WORK" "$WORK.old" || die "could not set the old work folder $WORK aside."; fi
  mkdir -p "$WORK/x/$DIR" || die "could not create $WORK"

  step "2. Have the chains' jobs ended? (plain qstat output from hpc1 follows)"
  Q="$(ssh "$H" "bash -lc 'qstat -u $U'" 2>&1)" || die "the queue on hpc1 could not be read. A failed query is never taken to mean a job has ended."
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
    DONE="$(ssh "$H" "if [ -s $W/$DIR/job_$L.pbs.out ]; then grep -c '^finished: ' $W/$DIR/job_$L.pbs.out; else echo NOLOG; fi; [ -e $W/$DIR/.running_$L ] && echo LOCK || echo NOLOCK" 2>&1 | tr '\n' ' ')"
    case "$DONE" in
      "1 NOLOCK ")
        LAST="$(ssh "$H" "grep '^finished: ' $W/$DIR/job_$L.pbs.out | tail -n 1" 2> /dev/null | cut -c1-70)"
        case "$LAST" in
          "finished: FAILED"*) ST[$L]=failed; say "$L: the job ran to its end and a step did not pass its in-job check ($LAST). The jobs waiting on it do not run." ;;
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
  [ -z "$WAIT" ] || die "these jobs are still in the queue:$WAIT. That is expected while the chains run: run this again when they have gone."
  if [ -n "$STUCK" ]; then
    echo
    echo "   Jobs held behind a job that failed stay in the queue for ever unless they are removed. To remove them, run this line"
    echo "   yourself, then run this block again (nothing of their folders is touched; they hold only committed inputs):"
    echo "      ssh $H \"bash -lc 'qdel$STUCK'\""
    die "jobs are held in the queue behind a job that did not end without error (job numbers:$STUCK). Nothing was removed."
  fi
  ssh "$H" "[ -d $W/$DIR ]" || die "on hpc1, $DIR is missing."
  if [ -n "$SHORT" ]; then
    if [ "$ANYWAY" != "anyway" ]; then
      die "these jobs did not run to their end:$SHORT. If a job was never submitted, run block P4 again: it submits only the jobs that have no record. If a job was cut short, send Claude this printout: no job script makes a run a second time, so the job is not simply sent again."
    fi
    say "collect anyway: harvesting as it stands. What never ran will be reported as not run."
  fi

  step "3. On hpc1: the inputs that ran, the manifest of all of $DIR and its archive"
  cat > "$WORK/remote.sh" <<EOF
set -euo pipefail
cd $W/$DIR
sha256sum -c --quiet INPUT_CHECKSUMS.sha256
sha256sum -c --quiet INPUT_CHECKSUMS_2.sha256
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
  OUT="$(ssh "$H" bash -s < "$WORK/remote.sh" 2>&1)" || { echo "$OUT" | sed 's/^/   | /'; die "the collection on hpc1 failed. If it names a file that did not match, an input or an output changed on hpc1 after it was written."; }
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
  scp -q "$H:$W/$ARC" "$A/$S/$DIR/$ARC.part" || die "the download failed. Nothing was placed."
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
    case "$g" in INVENTORY_a.tsv|OUTPUTS_a.sha256|PC_ARCHIVES_a.tsv|README_a.txt) continue ;; esac     # written on the PC by the first harvest; never on hpc1
    [ -e "$WORK/x/$DIR/$g" ] || die "$g is committed but is not on hpc1 any more."
    cmp -s "$WORK/x/$DIR/$g" "$R/$f" || die "$g on hpc1 is not the committed file."
    NTRK=$((NTRK + 1))
  done < <(git -C "$R" ls-files "$S/$DIR")
  say "all $NMEM members match the manifest; the $NTRK committed files of $DIR that hpc1 holds (the inputs and the first part's outputs) are the same there"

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
PER = ("job.out", "job.property.txt", "job.engrad", "job.inp", "substrate.xyz", "STAGE_RESULT.txt", "STAGE_RESULT_2.txt")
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
steps = sorted(set(p.split("/")[0] for p in committed if re.match(r"^[FH]_(ts|tsfreq|irc|rirc|rircfreq|pirc)/", p)))
if len(steps) != int(nstep):
    sys.exit("   REFUSED: the repository holds %d step folders of the chains, not %s." % (len(steps), nstep))
outs = [r for r in steps if os.path.isfile(os.path.join(dst, r, "job.out"))]
norm = [r for r in outs if "ORCA TERMINATED NORMALLY" in open(os.path.join(dst, r, "job.out"), errors="replace").read()]
sps = sorted(p for p in new if p.count("/") == 2 and p.endswith("/job.out"))
pc = sorted(set(os.path.basename(p) for b, c, p in inv if c == "pc_only"))
with open(os.path.join(dst, "README.txt"), "w") as f:
    f.write("""d62, round 1, THE CHAINS: every file of d62 kept as a physical file, then the chains read
(cs6_d62b2_harvest.sh).

The free chain was stopped at F_tsfreq by the first in-job program and was continued from F_irc by the jobs
FFI2, FRI2, FRF2 and FPI2 under STAGE6_DIAGNOSTIC62_NOTE2_20261202.txt. F_tsfreq was not run again; its first
in-job record is STAGE_RESULT.txt and its second STAGE_RESULT_2.txt.

The first part (1a, 1b and the control's two reactants) was harvested and committed before, while the
chains ran; its records are the files whose names end in _a. This harvest was made when the chains'
ten jobs had ended. It archives the whole of d62 as it stood then, so the first part's files are in
this archive a second time.

Rule (Jessica, 18 October 2026): every output file of a finished job is downloaded and kept as a
physical file, not only reported.

1. PC archive (PC_ARCHIVES.tsv names the archive folder): the %d files of d62 as they stood on hpc1,
   together with hpc1's own manifest of them, %s. That is %s members in one
   %s, named from inside d62. hpc1 wrote the manifest over its own files before
   the download; the archive was checked against hpc1's copy by sha256 after the download, and every
   archive member was checked against the manifest again where the archive lies.
2. In this repo, added by this harvest: for each step of a chain its job.out, job.property.txt,
   job.engrad, every .xyz, .hess and .opt file (the start the in-job program placed, the IRC's ends and
   trajectories, the Hessian files), and the in-job program's own record STAGE_RESULT.txt; for the
   single points that follow an optimisation also the job.inp and substrate.xyz the in-job program
   formed; the chains' PBS logs job_<job>.pbs.out; %s, INVENTORY.tsv (every file with its
   size and category) and OUTPUTS.sha256.
3. NOT in this repo: %s.
   Wavefunction and scratch files are excluded by this repository's own .gitignore, the split decided
   on 28 October 2026 for Diagnostic 14. Every one of these files is in the PC archive with its sha256
   in the manifest.
4. The harvest deletes nothing on hpc1.

job.out is present for %d of the %d steps of the two chains and reports normal termination in %d; %d
single points that follow an optimisation of a chain have an output. A step whose job never started,
because the job before it did not end without error, has no output: that is a result and is kept as
it is; the reader reports it.

The inputs were committed and pushed before any job was submitted; the harvest started from results
%s. Every tracked file of d62 that hpc1 holds, the inputs and the first part's committed outputs,
was checked against hpc1's twice: the inputs by sha256sum -c on hpc1 before the archive was made, and
all of them byte for byte between the archive's copies and this repository's.
""" % (len(files) - 1, man, nmem, arcname, man, ", ".join(pc) if pc else "nothing", len(outs), len(steps), len(norm), len(sps), head[:8]))
print("   placed %d files; job.out present for %d of %d steps of the chains, normal termination in %d; %d single points after an optimisation" % (len(new), len(outs), len(steps), len(norm), len(sps)))
print("   kept in the PC archive only: %s" % (", ".join(pc) if pc else "nothing"))
PY

  step "7. Read: the committed reader, $READER"
  RES="${RESPAT}_$(date +%Y%m%d).txt"
  if ! python3 "$C/phase2.2/$READER" --res "$R" --code "$C" --prereg "$PREREG" --result "$R/$S/$RES" --tsv "$R/$S/$TSV" > "$WORK/reader.out" 2>&1; then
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
    echo "Read by the committed cs6_d62b.py under STAGE6_DIAGNOSTIC62_20261130.txt; $RES holds the reading in full, and its last paragraph is quoted below. The control's two chains of round 1, free and held: the TS (R62.4), the path (R62.5), the control's barrier at both levels (R62.6) and the load on the anchors (R62.9). The control carries no charges and no design is relaxed in round 1, so no lowering and no fraction left is formed. The free chain was stopped at F_tsfreq by the first in-job program over a line ORCA does not print for a plain frequency job, and was continued from F_irc under STAGE6_DIAGNOSTIC62_NOTE2_20261202.txt; F_tsfreq was not run again."
    echo
    awk -v RS= '{p=$0} END{gsub(/\n/," ",p); print p}' "$R/$S/$RES"
    echo
    echo "By R62.13 nothing here is quoted as a result and no design is kept or dropped on it. R62.9 decides nothing, in the text's own words."
    echo
    echo "Kept as physical files: the text outputs of the chains here, and all $NMEM files of d62 in the PC archive (PC_ARCHIVES.tsv, sha256 $RSHA). Nothing was deleted on hpc1."
    echo
    echo "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
    echo "Claude-Session: https://claude.ai/code/session_01F3vG9e2HqrawvyQuL6J8Ke"
  } > "$MSG"
  {
    echo "HR=$HR"; echo "HC=$HC"; echo "RES=$RES"; echo "RSHA=$RSHA"; echo "NMEM=$NMEM"
  } > "$STATE"

  step "COLLECTED ($DIR, the chains). Nothing is committed yet."
  say "The result is $R/$S/$RES"
  say "The commit message that the next step will use is $MSG"
  say "The next step is: bash $C/phase2.2/cs6_d62b2_harvest.sh commit"
}

commit() {
  [ -s "$STATE" ] && [ -s "$MSG" ] || die "collect has not finished successfully for the chains of $DIR, so there is nothing to commit."
  # shellcheck disable=SC1090
  . "$STATE"
  [ "$(git -C "$R" rev-parse HEAD)" = "$HR" ] || die "the results repository has moved since collect ran."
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
  echo "The code repository is unchanged: the reader and this script were committed before any output of the chains was read."
  echo "Nothing has been pushed."
}

case "${1:-}" in
  collect) collect ;;
  commit) commit ;;
  *) echo "usage: bash cs6_d62b2_harvest.sh <collect|collect anyway|commit>"; exit 1 ;;
esac
