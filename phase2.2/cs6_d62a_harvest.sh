#!/bin/bash
# cs6_d62a_harvest.sh - bring the FIRST PART of STAGE 6, DIAGNOSTIC 62, round 1 home while its chains still run,
# keep its files as physical files, and read them.
#
#   bash cs6_d62a_harvest.sh collect
#        checks that the four jobs of the first part have ended and that each log reaches its last line,
#        archives the first part's files on hpc1, downloads and verifies the archive, places the text
#        outputs in the results repository, writes the records and runs the committed reader. It commits nothing.
#   bash cs6_d62a_harvest.sh collect anyway
#        the same, for jobs that were cut short or never submitted and that are NOT going to be
#        submitted again. What never ran is then reported by the reader as not run.
#   bash cs6_d62a_harvest.sh commit
#        commits what collect placed, in the results repository. It does not push.
#
# The first part is 1a (A_*), 1b (B_*) and the control's two reactants (F_R0, H_R0) with their single
# points: the jobs SP1, SP2, FR0 and HR0 (cm62_sp1, cm62_sp2, cm62f_r0, cm62h_r0). The chains (F_ts ...,
# H_ts ...) are NOT touched and NOT archived here: they are still running, and another harvest takes them.
# The procedure is the committed cs6_forms2b_harvest.sh's, with these differences, each needed because only
# a part of d62 is taken: the manifest lists the first part's files only, and it, the records and the
# archive carry the part's name (HPC_MANIFEST_a.sha256, INVENTORY_a.tsv, OUTPUTS_a.sha256,
# PC_ARCHIVES_a.tsv, README_a.txt, hpc_all_files_d62a.tar.xz); the archive's members are named from inside
# d62; the committed files compared with hpc1's are those of the part (118 of d62's 138); and the single
# points that follow an optimisation lie one folder deeper. At the top of d62 the part takes every regular
# file but the chains' logs, which are still being written; whatever else the chains leave there is taken
# by their own harvest. The archive folder is on Jessica's external drive and is given as CS6_ARCHIVE; the
# work folder can be given as CS6_WORK.
# Rule (Jessica, 18 October 2026): every output file of a finished job is downloaded and kept as a
# physical file. Split decided 28 October 2026 for Diagnostic 14: every file into a sha256-checked
# archive on the PC, the text outputs and a manifest of every archived file into git.
# This script deletes nothing, on hpc1 or on the PC. On hpc1 it writes two things:
# d62/HPC_MANIFEST_a.sha256 and the archive beside d62.
set -uo pipefail

R="${CS6_RESULTS:-$HOME/Desktop/chorismate-thesis-results}"
C="${CS6_CODE:-$HOME/Desktop/chorismate-thesis-code}"
A="${CS6_ARCHIVE:-$HOME/Desktop/chorismate-hpc-archive}"
H="${CS6_HPC:-18660916@hpc}"
U=18660916
S=phase2.2/cs_stage6
W=/home/18660916/system_development/phase2.2/cs_stage6

DIR=d62; NIN=118; NRUN=32
LEVELS="SP1 SP2 FR0 HR0"
JOBS="cm62_sp1|cm62_sp2|cm62f_r0|cm62h_r0"
PIN_INPUTS="$(git -C "$R" show "HEAD:$S/$DIR/INPUT_CHECKSUMS.sha256" 2>/dev/null | sha256sum | cut -c1-64)"
PIN_PREREG=c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a
PRE=STAGE6_DIAGNOSTIC62_20261130.txt; RESPAT=STAGE6_DIAGNOSTIC62_ROUND1A_RESULT; TSV=d62a.tsv
READER=cs6_d62a.py; NEEDS="cs6_d62a.py cs6_d62a_harvest.sh cs6_d62_prepare.py cs6_d62_stage.py cs6_d40.py cs6_d33b.py cs6_d56.py wp4_analyse.py cs5_grid.py"
TITLE="[retained-final] d62 round 1, first part: the route, the hold's own share and the control's two reactants"

ANYWAY="${2:-}"
ARC="hpc_all_files_d62a.tar.xz"
MAN="HPC_MANIFEST_a.sha256"
PREREG="$R/$S/$PRE"
WORK="${CS6_WORK:-$HOME/Downloads/cs_d62a_harvest_work}"
STATE="$WORK/state.env"
MSG="$WORK/commit_message_results.txt"

say()  { echo "   $*"; }
step() { echo; echo "== $*"; }
die()  { echo; echo "STOPPED: $*"; echo "Nothing has been committed and nothing has been pushed. Nothing was deleted, here or on hpc1."; exit 1; }
sha()  { sha256sum "$1" | cut -c1-64; }
clean() { [ -z "$(git -C "$1" status --porcelain --untracked-files=all)" ]; }
setaside() { local t n=0; t="$2.$(date +%Y%m%d_%H%M%S)"; while [ -e "$t" ]; do n=$((n + 1)); t="$2.$(date +%Y%m%d_%H%M%S).$n"; done; mv "$1" "$t"; }

collect() {
  step "1. This PC ($DIR, first part)"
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
  [ -d "$R/$S/$DIR/F_R0" ] && [ -d "$R/$S/$DIR/H_R0" ] || die "the committed $DIR has no F_R0 or no H_R0."
  [ ! -e "$R/$S/$DIR/$MAN" ] && [ -z "$(find "$R/$S/$DIR"/A_* "$R/$S/$DIR"/B_* "$R/$S/$DIR/F_R0" "$R/$S/$DIR/H_R0" -name job.out -print -quit 2> /dev/null)" ] || die "the results repository already holds outputs of the first part. This harvest has been run before."
  [ -z "$(find "$R/$S" -maxdepth 1 -name "${RESPAT}_*.txt" -print -quit)" ] || die "a result document for the first part already exists."
  [ ! -e "$A/$S/$DIR/$ARC" ] || die "$A/$S/$DIR/$ARC already exists. This harvest has been run before."
  HR="$(git -C "$R" rev-parse HEAD)"; HC="$(git -C "$C" rev-parse HEAD)"
  say "results $HR"; say "code    $HC"; say "archive folder $A"
  if [ -e "$WORK" ]; then setaside "$WORK" "$WORK.old" || die "could not set the old work folder $WORK aside."; fi
  mkdir -p "$WORK/x/$DIR" || die "could not create $WORK"

  step "2. Have the first part's jobs ended? (plain qstat output from hpc1 follows; the chains' jobs may still be there)"
  Q="$(ssh "$H" "bash -lc 'qstat -u $U'" 2>&1)" || die "the queue on hpc1 could not be read. A failed query is never taken to mean a job has ended."
  echo "$Q" | sed 's/^/   | /'
  [ -n "$Q" ] || say "| (qstat printed nothing: no jobs of yours are queued or running)"
  echo "$Q" | grep -Eqw "$JOBS" && die "a job of the first part is still in the queue. That is expected while they run: run this again when SP1, SP2, FR0 and HR0 have all gone."
  ssh "$H" "[ -d $W/$DIR ]" || die "on hpc1, $DIR is missing. The inputs were never uploaded; send Claude the qstat output above."
  SHORT=""
  for L in $LEVELS; do
    DONE="$(ssh "$H" "if [ -s $W/$DIR/job_$L.pbs.out ]; then grep -c '^finished: ' $W/$DIR/job_$L.pbs.out; else echo NOLOG; fi; [ -e $W/$DIR/.running_$L ] && echo LOCK || echo NOLOCK" 2>&1 | tr '\n' ' ')"
    case "$DONE" in
      "1 NOLOCK ") say "$L: the log reaches its last line and the lock is gone: the job ran to its end ($(ssh "$H" "tail -n 1 $W/$DIR/job_$L.pbs.out" 2> /dev/null | cut -c1-70))" ;;
      "NOLOG NOLOCK ") say "$L: there is no log, so the job was never submitted, or has not written its log yet."; SHORT="$SHORT $L" ;;
      *)
        case "$DONE" in *" LOCK "*) say "$L: the .running_$L lock is still there, though the job is not in the queue." ;; esac
        case "$DONE" in "0 "*) say "$L: the log does not reach its last line, which the job script writes when it ends." ;; esac
        case "$DONE" in "NOLOG "*) say "$L: there is no log." ;; esac
        say "$L: so the job was cut short, most likely by its walltime."
        SHORT="$SHORT $L" ;;
    esac
  done
  if [ -n "$SHORT" ]; then
    if [ "$ANYWAY" != "anyway" ]; then
      die "these jobs did not run to their end:$SHORT. If a job was never submitted, run block P4 again: it submits only the jobs that have no record. If a job was cut short, send Claude this printout: no job script makes a run a second time, so the job is not simply sent again."
    fi
    say "collect anyway: harvesting as it stands. What never ran will be reported as not run."
  fi

  step "3. On hpc1: the inputs that ran, the first part's manifest and its archive"
  cat > "$WORK/remote.sh" <<EOF
set -euo pipefail
cd $W/$DIR
sha256sum -c --quiet INPUT_CHECKSUMS.sha256
echo "INPUTS \$(sha256sum INPUT_CHECKSUMS.sha256 | cut -c1-64)"
if [ ! -e $MAN ]; then
  { find A_* B_* F_R0 H_R0 sp_templates -type f
    for f in job_SP1.pbs.out job_SP2.pbs.out job_FR0.pbs.out job_HR0.pbs.out; do if [ -e "\$f" ]; then echo "\$f"; fi; done
    find . -maxdepth 1 -type f ! -name 'HPC_MANIFEST*' ! -name '*.part' ! -name 'job_*.pbs.out' | sed 's#^\./##'
  } | LC_ALL=C sort -u | xargs sha256sum > $MAN.part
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
  say "inputs on hpc1 are the committed ones; $NFILES files in the first part's manifest; archive of $NMEM members"
  NEED=$(( NBYTES / 1000000 + 500 ))
  mkdir -p "$A/$S/$DIR" || die "could not create $A/$S/$DIR"
  FA="$(df --output=avail -BM "$A/$S/$DIR" | tail -n 1 | tr -dc 0-9)"; FW="$(df --output=avail -BM "$WORK" | tail -n 1 | tr -dc 0-9)"
  say "the first part takes $(( NBYTES / 1000000 )) MB on hpc1. Room needed: $NEED MB in the archive folder (it has $FA MB) and $NEED MB in the work folder $WORK (it has $FW MB)"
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
    [ -e "$WORK/x/$DIR/$g" ] || continue                 # a committed file of the chains: not in this part
    cmp -s "$WORK/x/$DIR/$g" "$R/$f" || die "$g on hpc1 is not the committed file."
    NTRK=$((NTRK + 1))
  done < <(git -C "$R" ls-files "$S/$DIR")
  [ "$NTRK" = "$NIN" ] || die "$NTRK committed files of $DIR were found in the archive; the first part has $NIN."
  say "all $NMEM members match the manifest; the $NTRK committed files of the first part are the ones hpc1 ran"

  step "6. Place the text outputs and write the records"
  python3 - "$WORK/x/$DIR" "$R" "$S/$DIR" "$A" "$S/$DIR/$ARC" "$ABYTES" "$RSHA" "$NMEM" "$HR" "$ARC" "$NRUN" "$MAN" <<'PY' || die "placing the outputs failed; see the line above. Send Claude this output before running anything else."
import hashlib, os, shutil, subprocess, sys
src, repo, rel, arch, arcrel, abytes, asha, nmem, head, arcname, nrun, man = sys.argv[1:13]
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
LOGS = tuple("job_%s.pbs.out" % l for l in ("SP1", "SP2", "FR0", "HR0"))
PER = ("job.out", "job.property.txt", "job.engrad", "job.inp", "substrate.xyz", "STAGE_RESULT.txt")
SUF = (".xyz", ".hess", ".opt")
inv, new = [], []
for p in files:
    parts = p.split("/")
    if p in committed:
        cat = "in_repo"
    elif (len(parts) in (2, 3) and (parts[-1] in PER or parts[-1].endswith(SUF))) or p in LOGS or p == man:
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
with open(os.path.join(dst, "INVENTORY_a.tsv"), "w") as f:
    f.write("bytes\tcategory\tpath\n")
    for b, c, p in inv:
        f.write("%d\t%s\t%s\n" % (b, c, p))
inrepo = [p for b, c, p in inv if c == "in_repo"]
with open(os.path.join(dst, "OUTPUTS_a.sha256"), "w") as f:
    for p in inrepo:
        f.write("%s  %s\n" % (sha(os.path.join(dst, p)), p))
with open(os.path.join(dst, "PC_ARCHIVES_a.tsv"), "w") as f:
    f.write("# PC archive (relative to the archive folder %s)\tbytes\tsha256\tmembers\n" % arch)
    f.write("%s\t%s\t%s\t%s\n" % (arcrel, abytes, asha, nmem))
runs = sorted(set(p.split("/")[0] for p in committed if "/" in p and p.split("/")[0][:2] in ("A_", "B_")) | {"F_R0", "H_R0"})
if len(runs) != int(nrun):
    sys.exit("   REFUSED: the repository holds %d folders of the first part, not %s." % (len(runs), nrun))
outs = [r for r in runs if os.path.isfile(os.path.join(dst, r, "job.out"))]
norm = [r for r in outs if "ORCA TERMINATED NORMALLY" in open(os.path.join(dst, r, "job.out"), errors="replace").read()]
sps = sorted(p for p in inrepo if p.count("/") == 2 and p.endswith("/job.out"))
pc = sorted(set(os.path.basename(p) for b, c, p in inv if c == "pc_only"))
with open(os.path.join(dst, "README_a.txt"), "w") as f:
    f.write("""d62, round 1, FIRST PART: its files kept as physical files, then read (cs6_d62a_harvest.sh).

The first part is 1a (A_*), 1b (B_*) and the control's two reactants (F_R0, H_R0) with the single points
that follow each. It was collected while the chains were still running; the chains' files are not here
and are taken by another harvest.

Rule (Jessica, 18 October 2026): every output file of a finished job is downloaded and kept as a
physical file, not only reported.

1. PC archive (PC_ARCHIVES_a.tsv names the archive folder): the %d files of the first part as they
   stood on hpc1 after its four jobs had ended, together with hpc1's own manifest of them,
   %s. That is %s members in one %s,
   named from inside d62. hpc1 wrote the manifest over its own files before the download; the archive
   was checked against hpc1's copy by sha256 after the download, and every archive member was checked
   against the manifest again where the archive lies.
2. In this repo: job.out, job.property.txt, job.engrad and every .xyz, .hess and .opt file of each run
   and step that wrote them; for the single points that follow an optimisation also the job.inp and
   substrate.xyz the in-job program formed, and each step's STAGE_RESULT.txt; the four PBS logs
   job_<job>.pbs.out; %s, INVENTORY_a.tsv (every file with its size and
   category) and OUTPUTS_a.sha256.
3. NOT in this repo: %s.
   Wavefunction and scratch files are excluded by this repository's own .gitignore, the split decided
   on 28 October 2026 for Diagnostic 14. Every one of these files is in the PC archive with its sha256
   in the manifest.
4. The harvest deletes nothing on hpc1.

job.out is present for %d of the %d runs and steps of the first part and reports normal termination in
%d; %d single points that follow an optimisation have an output. What did not finish is a result and
is kept as it is; the reader reports it.

The inputs were committed and pushed before any job was submitted; the harvest started from results
%s. Every committed file of the first part was checked against hpc1's twice: by sha256sum -c on
hpc1 before the archive was made, and byte for byte between the archive's copies and this repository's.
""" % (len(files) - 1, man, nmem, arcname, man, ", ".join(pc) if pc else "nothing", len(outs), len(runs), len(norm), len(sps), head[:8]))
print("   placed %d files; job.out present for %d of %d runs and steps, normal termination in %d; %d single points after an optimisation" % (len(new), len(outs), len(runs), len(norm), len(sps)))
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
    echo "Read by the committed cs6_d62a.py under STAGE6_DIAGNOSTIC62_20261130.txt; $RES holds the reading in full, and its last paragraph is quoted below. The first part of round 1: the three designs at the frame's R and TS through QMMM (R62.1), the frame's R carried rigidly onto eight triangles (R62.2), and the control's reactant free and held (R62.3, R62.9). It was collected while the control's chains were still running; they are harvested apart. No design is relaxed in round 1."
    echo
    awk -v RS= '{p=$0} END{gsub(/\n/," ",p); print p}' "$R/$S/$RES"
    echo
    echo "No barrier is formed in this part. R62.2 and R62.9 decide nothing, in the text's own words. By R62.13 nothing here is quoted as a result and no design is kept or dropped on it."
    echo
    echo "Kept as physical files: the text outputs of the first part here, and all $NMEM files in the PC archive (PC_ARCHIVES_a.tsv, sha256 $RSHA). Nothing was deleted on hpc1."
    echo
    echo "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>"
    echo "Claude-Session: https://claude.ai/code/session_01F3vG9e2HqrawvyQuL6J8Ke"
  } > "$MSG"
  {
    echo "HR=$HR"; echo "HC=$HC"; echo "RES=$RES"; echo "RSHA=$RSHA"; echo "NMEM=$NMEM"
  } > "$STATE"

  step "COLLECTED ($DIR, first part). Nothing is committed yet."
  say "The result is $R/$S/$RES"
  say "The commit message that the next step will use is $MSG"
  say "The next step is: bash $C/phase2.2/cs6_d62a_harvest.sh commit"
}

commit() {
  [ -s "$STATE" ] && [ -s "$MSG" ] || die "collect has not finished successfully for the first part of $DIR, so there is nothing to commit."
  # shellcheck disable=SC1090
  . "$STATE"
  [ "$(git -C "$R" rev-parse HEAD)" = "$HR" ] || die "the results repository has moved since collect ran."
  [ "$(git -C "$C" rev-parse HEAD)" = "$HC" ] || die "the code repository has moved since collect ran."
  clean "$C" || die "the code repository has uncommitted or untracked files."
  [ -s "$R/$S/$RES" ] || die "the result document is missing."
  BAD="$(git -C "$R" status --porcelain --untracked-files=all | grep -vc -E "^\?\? $S/($DIR/|$TSV\$|$RES\$)" || true)"
  [ "$BAD" = 0 ] || die "the results repository holds changes that are not part of this harvest."
  [ -n "$(git -C "$R" status --porcelain --untracked-files=all)" ] || die "there is nothing to commit in the results repository."
  ( cd "$R/$S/$DIR" && sha256sum -c --quiet OUTPUTS_a.sha256 ) || die "a placed output no longer matches OUTPUTS_a.sha256."
  git -C "$R" add "$S/$DIR" "$S/$TSV" "$S/$RES" || die "git add failed in the results repository."
  git -C "$R" commit -q -F "$MSG" || die "the results commit failed."
  clean "$R" || die "something is left uncommitted after the commit. Do not push; send Claude the output of git status."
  echo
  git -C "$R" log -1 --format='results committed: %h %s'
  echo "The code repository is unchanged: the reader and this script were committed before any output was read."
  echo "Nothing has been pushed."
}

case "${1:-}" in
  collect) collect ;;
  commit) commit ;;
  *) echo "usage: bash cs6_d62a_harvest.sh <collect|collect anyway|commit>"; exit 1 ;;
esac
