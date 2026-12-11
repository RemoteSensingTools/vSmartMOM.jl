#!/usr/bin/env python3
"""Run only the authorized Round 1.4 pilot on the first available local GPU."""

import argparse
import importlib.util
import json
import subprocess
import sys
import time
from pathlib import Path


def launch(old, run):
    # Reuse the signed environment and device locks used by the predecessor.
    loader = importlib.util.spec_from_file_location("round1_dispatch", old / "queue_round1p3.py")
    queue = importlib.util.module_from_spec(loader)
    loader.loader.exec_module(queue)
    p = queue.verify_plan(old)
    host = queue.hostname()
    pilot = {"wurst": 1, "curry": 18}[host]
    inv = Path(p["repo"]) / queue.INV
    report = run / "fits" / "validation" / f"pilot_{pilot}.json"
    ready = queue.read(old / "release_ready.json")
    obs = run / "observation_release" / "observations"
    manifest = queue.read(obs / "manifest.json")
    if manifest["archive_sha256"] != ready["manifest_sha256"] or len(manifest["scenes"]) != 80:
        raise RuntimeError("observations do not match the audited predecessor and full scene census")
    src = inv / "run_acos_round1p4.jl"
    prior = inv / "round1p4_dispersion_prior.toml"
    with queue.try_lock("acos-round1p4-pilot") as held:
        if not held or report.exists():
            raise RuntimeError("duplicate pilot or immutable pilot report already exists")
        print(f"{queue.now()} waiting for {host} GPU for scene {pilot:03d}", flush=True)
        deadline = time.monotonic() + 12 * 3600
        while time.monotonic() < deadline:
            for gpu in (0, 1):
                slot = f"{host}-gpu{gpu}"
                preceding = queue.read(old / f"{slot}.status.json")
                if preceding.get("state") != "finished" or queue.previous_running(f"rrs-round1p3-{slot}"):
                    continue
                with queue.try_lock(f"acos-round1-gpu{gpu}") as held_gpu:
                    if not held_gpu or queue.free_memory(gpu) < p["min_free_mib"]:
                        continue
                    env, julia = queue.julia_env(p, host, gpu)
                    job = dict(time=queue.now(), host=host, gpu=gpu, scene=pilot, state="running",
                               observation_manifest_sha256=queue.digest(obs / "manifest.json"),
                               prior_sha256=queue.digest(prior),
                               commit=subprocess.check_output(
                                   ["git", "-C", p["repo"], "rev-parse", "HEAD"], text=True).strip())
                    status_path = run / "launch" / f"{host}.status.json"
                    queue.save(status_path, job)
                    print(json.dumps(job), flush=True)
                    try:
                        subprocess.run([*julia, str(src), "pilot", str(old / "observations_round1p3"),
                                        str(obs), str(prior), str(run / "fits"), str(pilot)], env=env, check=True)
                        if queue.read(report)["passed"] is not True:
                            raise RuntimeError("missing or failing pilot report")
                    except Exception as exc:
                        queue.save(status_path, dict(job, state="failed", finished=queue.now(), error=str(exc)))
                        raise
                    queue.save(status_path, dict(job, state="passed", finished=queue.now(), report=str(report)))
                    return
            time.sleep(30)
    raise TimeoutError("no qualifying GPU became available")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("round1p3_dispatch", type=Path)
    parser.add_argument("round1p4_run", type=Path)
    args = parser.parse_args()
    launch(args.round1p3_dispatch.resolve(), args.round1p4_run.resolve())
