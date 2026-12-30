#!/usr/bin/env python3
"""
Run the unfinished jobs of prepared output dirs on this machine instead of through PBS (e.g. in a
tmux session while PBS is not usable). Uses the job and merge scripts of pbs_tools.py, so the logs,
the .done/.failed markers and the outputs are the same as in a PBS run and `status` / `resubmit`
keep working. Run on the host (it calls apptainer), from the analysis directory:

    python3 ../common/run_local.py -j 4 outputs_v3/JER/signal outputs_v3/JER/bkg
    python3 ../common/run_local.py --merge-only outputs_v3/JES_*/bkg
    python3 ../common/run_local.py --dry-run -j 4 outputs_v3/JER/*

-j is the number of jobs at the same time; each uses 'cores-per-worker' cores and up to
'mem-per-worker' memory (pbs_settings.json). Merges run one at a time and only for datasets whose
jobs are all done. To stop after the running jobs: `touch STOP_LOCAL` in the current directory.
Rerunning continues with what is not done. A dir with jobs still known to PBS (also held ones) or
used by another run_local.py is skipped.
"""
import argparse
import os
import socket
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import pbs_tools as pt

STOP = "STOP_LOCAL"
LOCK = "local.lock"


def run_index(script, index):
    """One array index of a generated PBS script, as a plain bash process."""
    if os.path.exists(STOP):
        return
    env = dict(os.environ, PBS_ARRAY_INDEX=str(index), PBS_JOBID=f"local_{socket.gethostname()}")
    subprocess.run(["bash", script], env=env, stdin=subprocess.DEVNULL)


def known_to_pbs(jobs_dir):
    """Arrays and merges of this dir still in PBS in any state (they could start later)."""
    ids = [s[k] for s in pt.submissions(jobs_dir) for k in ("array", "merge") if s.get(k)]
    return [i for i in ids if subprocess.run(["qstat", i], capture_output=True).returncode == 0]


def run_jobs(jobs_dir, settings, n_parallel):
    ids = [i for i, s in pt.states(jobs_dir).items() if s != "done"]
    if not ids:
        return
    joblist = pt.write_joblist(jobs_dir, "joblist_local.txt", ids, settings)
    script = pt.write_array_script(jobs_dir, settings, joblist, "local")
    finished, lock = 0, threading.Lock()

    def one(k):
        nonlocal finished
        if os.path.exists(STOP):
            return
        for state in ("failed", "running", "timeout"):
            p = os.path.join(jobs_dir, f"job_{ids[k]}.{state}")
            if os.path.exists(p):
                os.remove(p)
        start = time.time()
        run_index(script, k)
        state = pt.states(jobs_dir)[ids[k]]
        with lock:
            finished += 1
            print(f"  job_{ids[k]}: {state}  {(time.time() - start) / 60:.1f} min  ({finished}/{len(ids)})", flush=True)

    with ThreadPoolExecutor(n_parallel) as pool:
        list(pool.map(one, range(len(ids))))


def run_merges(jobs_dir, settings):
    st = pt.states(jobs_dir)
    missing = {g: j for g, j in pt.merge_groups(jobs_dir).items()
               if not os.path.exists(pt.merged_file(settings, g))}
    ready = {g: j for g, j in missing.items() if all(st[int(i)] == "done" for i in j)}
    if len(ready) < len(missing):
        print(f"  {len(missing) - len(ready)} dataset(s) not merged: jobs not done")
    if not ready:
        return
    script = pt.write_merge_script(jobs_dir, settings, "local", ready)
    for k, group in enumerate(ready):
        if os.path.exists(STOP):
            return
        start = time.time()
        run_index(script, k)
        ok = os.path.exists(pt.merged_file(settings, group))
        print(f"  merge {group}: {'ok' if ok else 'FAILED, see logs/merge_local_' + group + '.log'}  "
              f"{(time.time() - start) / 60:.1f} min", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outputdirs", nargs="+")
    ap.add_argument("-j", "--jobs", type=int, default=1, help="jobs at the same time (default 1)")
    ap.add_argument("--merge-only", action="store_true", help="only the missing merges")
    ap.add_argument("--dry-run", action="store_true", help="print what would run")
    args = ap.parse_args()
    if os.path.exists(STOP):
        raise SystemExit(f"{STOP} exists here: remove it first")

    for path in args.outputdirs:
        if os.path.exists(STOP):
            print(f"{STOP} found: stopped")
            break
        jobs_dir = pt.jobs_dir_of(path)
        settings = pt.load_settings(jobs_dir)
        st = pt.states(jobs_dir)
        n_done = sum(s == "done" for s in st.values())
        print(f"{path}: {n_done}/{len(st)} jobs done", flush=True)
        if pt.merge_mode(settings) != "dataset":
            print("  skipped: only merge-mode 'dataset' is supported")
            continue
        try:
            active = known_to_pbs(jobs_dir)
        except FileNotFoundError:
            raise SystemExit("qstat not found: run this on the host, outside the container")
        if active:
            print(f"  skipped: still in PBS, qdel first: {' '.join(active)}")
            continue
        if args.dry_run:
            continue
        lock = os.path.join(jobs_dir, LOCK)
        try:
            with open(lock, "x") as f:
                f.write(f"{socket.gethostname()} {os.getpid()}\n")
        except FileExistsError:
            print(f"  skipped: in use by {open(lock).read().strip()} (if that run is gone, delete {lock})")
            continue
        try:
            os.makedirs(os.path.join(jobs_dir, "logs"), exist_ok=True)
            pt.refresh_proxy(settings)
            if not args.merge_only:
                run_jobs(jobs_dir, settings, args.jobs)
            if not os.path.exists(STOP):
                run_merges(jobs_dir, settings)
        finally:
            os.remove(lock)
        pt.status(path)


if __name__ == "__main__":
    main()
