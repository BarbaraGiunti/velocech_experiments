#!/usr/bin/env bash
# ===========================================================================
# run_batches.sh -- run several experiments (batches) one after the other,
# unattended, e.g. for days.
#
#   bash run_batches.sh                      # asks everything, checks, then runs
#   bash run_batches.sh --resume FOLDER      # continue an interrupted set of batches
#
# 1. It asks how many batches, then the settings of each batch: input folder,
#    algorithms, time limit, and only the parameters those algorithms use.
#    Each batch is CHECKED right away (settings, programs built and started,
#    input folder) -- if something is wrong you see why and enter that batch
#    again, instead of finding out days later.
# 2. It shows the plan and starts. Each batch is a normal run of
#    run_all_experiments.sh (one Excel summary per input subfolder, results
#    saved after every run), with its results folder inside the batches folder
#    batches_<date>_<time>/. A batch that fails does not stop the others.
# 3. Everything is logged (batches.log), with each batch's status in
#    status.txt; summary.txt at the end lists the results.
#
# If the batches are interrupted (crash, reboot, closed window), continue with
#    bash run_batches.sh --resume batches_<date>_<time>
# Finished batches are skipped; the interrupted one continues where it stopped.
#
# Leave this window open (closing it stops the batches). On Windows, the
# computer is kept awake while the batches run (a separate PowerShell helper
# that only asks Windows not to sleep; it does nothing else, so it does not
# affect the timings); --no-keep-awake disables that. Closing a laptop lid or
# a forced shutdown still stops everything (then use --resume).
# ===========================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_ALL="$HERE/run_all_experiments.sh"
KEEP_AWAKE=1
RESUME_DIR=""
AWAKE_PID=""

TEE_PID=""
on_exit() {
    local status=$? w
    [[ -n "$AWAKE_PID" ]] && kill "$AWAKE_PID" 2>/dev/null       # let the computer sleep again
    if [[ -n "$TEE_PID" ]]; then         # back to the terminal; let the log catch up (max 5 s)
        exec 1>&3 2>&4
        for w in 1 2 3 4 5 6 7 8 9 10; do kill -0 "$TEE_PID" 2>/dev/null || break; sleep 0.5; done
    fi
    if [[ -t 0 ]]; then
        [[ $status -ne 0 ]] && echo && echo "run_batches.sh stopped (exit code $status), see above."
        printf '%s' "Press Enter to close..." >&2
        read -r _ || true
    fi
}
trap on_exit EXIT
trap 'echo; echo "Stopped (Ctrl-C). Continue later with: bash run_batches.sh --resume ${BDIR:-<batches folder>}"; exit 130' INT
die() { printf '\nERROR: %s\n' "$*" >&2; exit 1; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        --resume) RESUME_DIR="${2:-}"; shift 2 ;;
        --no-keep-awake) KEEP_AWAKE=""; shift ;;
        -h|--help) sed -n '2,32p' "$0"; exit 0 ;;
        *) die "unknown option $1 (see --help)" ;;
    esac
done
[[ -f "$RUN_ALL" ]] || die "run_all_experiments.sh not found next to this script ($HERE)"

ask() {    # ask VARIABLE "question" default
    local ans=""
    printf '%s' "$2${3:+ [$3]}: " >&2
    IFS= read -r ans || true
    ans="${ans%$'\r'}"
    printf -v "$1" '%s' "${ans:-$3}"
}
has() { [[ ",$1," == *",$2,"* ]]; }      # has LIST NAME: is NAME in the comma-separated LIST?
win_path() {                              # accept C:\... paths, with or without quotes
    local p="$1"
    p="${p#\"}"; p="${p%\"}"; p="${p#\'}"; p="${p%\'}"
    if [[ "$p" =~ ^[A-Za-z]: || "$p" == *\\* ]] && command -v cygpath >/dev/null 2>&1; then
        p="$(cygpath -u "$p")"
    fi
    printf '%s' "$p"
}

# The algorithms known to run_all_experiments.sh
ALL_ALGOS="$(grep -m1 '^ALL_ALGORITHMS=(' "$RUN_ALL" | sed 's/^ALL_ALGORITHMS=(//; s/).*//' | tr ' ' ',')"

# ---------------------------------------------------------------------------
# 1. The plan: new (questions) or --resume (read from the batches folder)
# ---------------------------------------------------------------------------
if [[ -n "$RESUME_DIR" ]]; then
    BDIR="$(win_path "$RESUME_DIR")"
    [[ -f "$BDIR/plan.sh" ]] || die "$BDIR/plan.sh not found: give the batches folder of an earlier run"
    BDIR="$(cd "$BDIR" && pwd)"
    # shellcheck disable=SC1091
    source "$BDIR/plan.sh"
    echo "Resuming the $NBATCHES batch(es) of $BDIR"
else
    BDIR="$HERE/batches_$(date +%Y-%m-%d_%Hh%M)"
    echo "=== Batches of experiments (they will run one after the other, unattended)"
    echo "Algorithms available: $ALL_ALGOS"
    NBATCHES=""
    while [[ ! "$NBATCHES" =~ ^[1-9][0-9]*$ ]]; do ask NBATCHES "How many batches" "2"; done
    mkdir -p "$BDIR" || die "cannot create $BDIR"
    # defaults (each batch's answers become the defaults of the next)
    IN="" ALGOS="" TL="600" R="inf" MD="2" SOLVER="daqp" PREC="safe" CECHR="" THREADS="" SKIP="failure"
    for ((b = 1; b <= NBATCHES; b++)); do
        while :; do
            echo
            echo "=== Batch $b of $NBATCHES"
            while :; do
                ask IN "Input folder (containing the input subfolders)" "$IN"
                IN="$(win_path "$IN")"
                [[ -d "$IN" ]] && break
                echo "   folder not found: $IN"
            done
            IN="$(cd "$IN" && pwd)"
            ask ALGOS "Algorithms ($ALL_ALGOS)" "${ALGOS:-velocech}"
            ALGOS="$(printf '%s' "$ALGOS" | tr -d ' ')"
            ask TL "Time limit per run (seconds)" "$TL"
            # only the parameters the chosen algorithms use
            if has "$ALGOS" alphadual || has "$ALGOS" gudhi; then
                ask R "r_max for alphadual and gudhi (a number, or inf)" "$R"
            fi
            if has "$ALGOS" alphadual || has "$ALGOS" half_diameter || has "$ALGOS" gudhi || has "$ALGOS" gudhi_cech; then
                ask MD "Maximum simplex dimension" "$MD"
            fi
            if has "$ALGOS" alphadual || has "$ALGOS" half_diameter; then
                ask SOLVER "Solver for alphadual / half_diameter (daqp or native)" "$SOLVER"
            fi
            if has "$ALGOS" gudhi || has "$ALGOS" gudhi_cech; then
                ask PREC "GUDHI precision (fast, safe or exact)" "$PREC"
            fi
            if has "$ALGOS" gudhi_cech; then
                local_default="$CECHR"; [[ -z "$local_default" && "$R" != inf ]] && local_default="$R"
                ask CECHR "r_max for gudhi_cech (a finite number, or half-diameter)" "$local_default"
            fi
            if has "$ALGOS" velocech; then
                ask THREADS "Threads for velocech (Enter = all cores, 1 = single-threaded)" "$THREADS"
            fi
            ask SKIP "After a failure, skip larger inputs of the same kind (failure, timeout or never)" "$SKIP"
            def_out="$BDIR/batch${b}_$(printf '%s' "$ALGOS" | tr ',' '+')"
            ask OUTB "Results folder of this batch" "$def_out"
            OUTB="$(win_path "$OUTB")"
            ARGS=(--inputs "$IN" --algorithms "$ALGOS" --time-limit "$TL" --r "$R" --max-dim "$MD"
                  --solver "$SOLVER" --precision "$PREC" --skip-larger "$SKIP" --out "$OUTB")
            has "$ALGOS" gudhi_cech && ARGS+=(--cech-r "$CECHR")
            has "$ALGOS" velocech && ARGS+=(--velocech-threads "$THREADS")
            # check the batch now (settings, programs, input folder)
            echo "   checking batch $b (builds the programs if needed: can take a minute)..."
            if chk="$(bash "$RUN_ALL" --check-only "${ARGS[@]}" < /dev/null 2>&1)"; then
                printf '%s\n' "$chk" | grep -E "^   [a-z_]+: |check:" | sed 's/^ */   /'
                break
            fi
            echo "   PROBLEM with batch $b:"
            printf '%s\n' "$chk" | tr -d '\r' | sed -n '/reason:/,/this message is also/p' | grep -v "this message is also" | sed 's/^/   /'
            echo "   Please enter batch $b again."
        done
        # save the batch in the plan (shell-quoted, so that --resume can read it)
        {
            [[ $b -eq 1 ]] && echo "# run_batches.sh plan, created $(date '+%Y-%m-%d %H:%M')"
            printf 'BATCH_%d=(' "$b"; printf '%q ' "${ARGS[@]}"; printf ')\n'
        } >> "$BDIR/plan.sh"
    done
    echo "NBATCHES=$NBATCHES" >> "$BDIR/plan.sh"
    : > "$BDIR/status.txt"
    # shellcheck disable=SC1091
    source "$BDIR/plan.sh"           # the batches as they will run (same as --resume)
fi

# ---------------------------------------------------------------------------
# 2. Show the plan; confirm
# ---------------------------------------------------------------------------
batch_args() { local v="BATCH_$1[@]"; BARGS=("${!v}"); }
arg_of() {     # arg_of OPTION: its value in BARGS
    local i
    for ((i = 0; i < ${#BARGS[@]}; i++)); do
        [[ "${BARGS[$i]}" == "$1" ]] && { printf '%s' "${BARGS[$((i + 1))]}"; return; }
    done
}
status_of() { grep -E "^batch $1 " "$BDIR/status.txt" 2>/dev/null | tail -1 | awk '{print $3}'; }
echo
echo "=== Plan ($BDIR)"
for ((b = 1; b <= NBATCHES; b++)); do
    batch_args "$b"
    st="$(status_of "$b")"
    printf '  batch %d: %-28s on %s, time limit %s s%s\n' "$b" "$(arg_of --algorithms)" \
        "$(arg_of --inputs)" "$(arg_of --time-limit)" "${st:+  [$st]}"
done
if [[ -z "$RESUME_DIR" && -t 0 ]]; then
    ask GO "Start now? (y/n)" "y"
    [[ "$GO" == [yY]* ]] || { echo "Not started. Start later with: bash run_batches.sh --resume $BDIR"; exit 0; }
fi

# ---------------------------------------------------------------------------
# 3. Run the batches (everything printed is also in batches.log)
# ---------------------------------------------------------------------------
exec 3>&1 4>&2
exec > >(tee -a "$BDIR/batches.log") 2>&1
TEE_PID=$!
if [[ -n "$KEEP_AWAKE" && "${OS:-}" == Windows_NT ]] && command -v powershell.exe >/dev/null 2>&1 &&
   command -v iconv >/dev/null 2>&1 && command -v base64 >/dev/null 2>&1; then
    # Keep the computer awake: a separate PowerShell asks Windows not to sleep
    # (SetThreadExecutionState with ES_CONTINUOUS | ES_SYSTEM_REQUIRED =
    # 2147483649) and otherwise only sleeps; it ends when this script ends
    # (killed at the end, and it checks every minute that this script, Windows
    # process id WINPID, still exists). Passed with -EncodedCommand (base64 of
    # UTF-16LE), which avoids any quoting problem between bash and PowerShell.
    winpid="$(cat /proc/$$/winpid 2>/dev/null)"
    ps_code='$t = Add-Type -MemberDefinition '"'"'[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);'"'"' -Name KeepAwake -Namespace RunBatches -PassThru
$parent = '"${winpid:-0}"'
while ($true) {
    [void]$t::SetThreadExecutionState([uint32]2147483649)
    Start-Sleep -Seconds 60
    if ($parent -gt 0 -and -not (Get-Process -Id $parent -ErrorAction SilentlyContinue)) { exit }
}'
    ps_b64="$(printf '%s' "$ps_code" | iconv -f UTF-8 -t UTF-16LE | base64 -w0)"
    powershell.exe -NoProfile -NonInteractive -EncodedCommand "$ps_b64" > /dev/null 2>&1 &
    AWAKE_PID=$!
    echo "(keeping the computer awake while the batches run)"
fi
echo "=== Started $(date '+%Y-%m-%d %H:%M:%S')"
for ((b = 1; b <= NBATCHES; b++)); do
    batch_args "$b"
    out="$(arg_of --out)"
    if [[ "$(status_of "$b")" == done ]]; then
        echo; echo "=== Batch $b: already done (skipped)"; continue
    fi
    echo
    echo "=== Batch $b of $NBATCHES ($(arg_of --algorithms) on $(arg_of --inputs)) -- $(date '+%Y-%m-%d %H:%M:%S')"
    echo "batch $b started $(date '+%Y-%m-%d_%H:%M:%S')" >> "$BDIR/status.txt"
    if [[ -f "$out/settings.json" ]]; then       # interrupted earlier: continue it
        bash "$RUN_ALL" --out "$out" --resume < /dev/null
    else
        bash "$RUN_ALL" "${BARGS[@]}" < /dev/null
    fi
    rc=$?
    if [[ $rc -eq 0 ]]; then st=done; else st="failed(exit_$rc)"; fi
    echo "batch $b $st $(date '+%Y-%m-%d_%H:%M:%S')" >> "$BDIR/status.txt"
    echo "=== Batch $b: $st -- $(date '+%Y-%m-%d %H:%M:%S')"
done

# ---------------------------------------------------------------------------
# 4. Summary
# ---------------------------------------------------------------------------
{
    echo "Batches in $BDIR -- finished $(date '+%Y-%m-%d %H:%M:%S')"
    for ((b = 1; b <= NBATCHES; b++)); do
        batch_args "$b"
        out="$(arg_of --out)"
        echo
        echo "batch $b: $(status_of "$b") -- $(arg_of --algorithms) on $(arg_of --inputs)"
        echo "  results: $out"
        shopt -s nullglob
        for f in "$out"/*/summary_*.xlsx; do echo "    $f"; done
        shopt -u nullglob
    done
} | tee "$BDIR/summary.txt"
