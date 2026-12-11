#!/usr/bin/env python3
"""Prepare the qualified Float32 Round 1.4 batch or run one assigned GPU."""

import importlib.util
import os
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path.home().joinpath("data/XCO2_RRS_sensitivity/new").resolve()
ROUND14 = ROOT / "retrievals_round1p4_20261211"
SOURCE = ROOT / "retrievals_round1/round1p3_dispatch_20261210"
spec = importlib.util.spec_from_file_location("queue", SOURCE / "queue_round1p3.py")
queue = importlib.util.module_from_spec(spec)
spec.loader.exec_module(queue)
ARMS = ("warped_rayleigh", "round1p4")
GATE = 0.03


def require(test, message):
    if not test:
        raise RuntimeError(message)


def revision(repo):
    return subprocess.check_output(["git", "-C", repo, "rev-parse", "HEAD"], text=True).strip()


def prepare(directory, comparison):
    p = queue.verify_plan(SOURCE)
    repo = Path(p["repo"])
    inv = repo / queue.INV
    require(directory.parent == ROUND14 and not directory.exists(), "choose a fresh Round 1.4 directory")
    require(comparison.parent.parent == ROOT / "diagnostics", "precision comparison must be a local diagnostic")
    require(Path(__file__).resolve() == inv / Path(__file__).name, "launch from the committed study worktree")
    commit = revision(repo)
    driver = inv / "run_acos_round1p4.jl"
    disp = inv / "round1p4_dispersion_prior.toml"
    obs = ROUND14 / "observation_release/observations"
    obs_sha = queue.digest(obs / "manifest.json")
    disp_sha = queue.digest(disp)
    clear = queue.read(ROUND14 / "fits/validation/pilot_1.json")
    matched = queue.read(comparison)
    require(matched["matched_inputs_verified"] and clear["passed"] and clear["scene"] == "acos19_001",
            "expected valid clear and aerosol pilots")
    prior_commit = clear["round1p4_commit"]
    require(prior_commit != commit and revision_parent(repo, commit) == prior_commit,
            "production must descend directly from the tested revision")
    changed = subprocess.check_output(["git","-C",repo,"diff","--name-only",prior_commit,commit],text=True).splitlines()
    allowed = {str(queue.INV / f) for f in (driver.name,Path(__file__).name,"ROUND1P4.md")}
    require(set(changed) == allowed, "more than the gate, launcher, or documentation changed")
    for fp, gate in (("Float32", GATE), ("Float64", 0.005)):
        for arm in ARMS:
            st = matched["statuses"][fp][arm]
            run = comparison.parent / (fp if arm == "warped_rayleigh" else fp + "_corrected")
            meta = queue.read(run / "inputs.json")
            require(st["converged"] and st["fit_quality_ok"] and not st["gate_failed"],
                    f"failed precision test: {fp} {arm}")
            require(meta["scene"] == "acos19_018" and meta["member"] == 11 and meta["parity_gate"] == gate
                    and meta["rt_precision"] == fp and meta["round1p4_commit"] == prior_commit
                    and meta["observation_manifest_sha256"] == obs_sha and meta["dispersion_prior_sha256"] == disp_sha,
                    "unexpected precision inputs")
    require(clear["observation_manifest_sha256"] == obs_sha and clear["dispersion_prior_sha256"] == disp_sha,
            "clear pilot inputs differ")
    checks = []
    for arm in ARMS:
        earlier = ROUND14 / "fits" / arm / "acos19_001_member11.nc"
        c = [entry for entry in clear["checks"] if entry["arm"] == arm]
        require(len(c) == 1 and c[0]["passed"] and queue.digest(earlier) == c[0]["sha256"],
                "clear pilot artifact changed")
        suffix = "Float32" if arm == "warped_rayleigh" else "Float32_corrected"
        aerosol = comparison.parent / suffix / arm / "acos19_018_member11.nc"
        for scene,path in (("acos19_001",earlier),("acos19_018",aerosol)):
            checks.append(dict(scene=scene,arm=arm,path=str(path),sha256=queue.digest(path)))
    previous = queue.read(ROUND14 / "launch/placement_even_odd_20261211/placement.json")
    require(previous["solver_commit"] == prior_commit, "placement differs from the approved setup")
    scenes = queue.read(ROOT / "round1_scene_plan.json")["scenes"]
    slots = previous["slots"]
    all_indices = []
    for host in ("curry","wurst"):
        for device in (0,1):
            slot = slots[f"{host}-gpu{device}"]
            ix = slot["scene_indices"]
            require(slot["host"] == host and slot["gpu"] == device and len(ix) == 20
                    and all(i % 2 == int(host == "wurst") for i in ix)
                    and all((scenes[i-1]["aerosol_case"] != "none") == (device == 0) for i in ix),
                    "invalid parity or aerosol placement")
            all_indices += ix
    require(sorted(all_indices) == list(range(1,81)), "shards have overlap or gaps")
    (directory / "fits").mkdir(parents=True,exist_ok=False)
    (directory / "logs").mkdir()
    for c in checks:
        dest = directory / "fits" / c["arm"] / (c["scene"] + "_member11.nc")
        dest.parent.mkdir(exist_ok=True)
        dest.symlink_to(c["path"])
    qual = directory / "fits/qualification.json"
    queue.save(qual,dict(schema="round1p4-float32-qualification-v1",production_commit=commit,
        tested_commit=prior_commit,tested_signature=clear["round1p4_signature"],
        rt_precision="Float32",parity_gate=GATE,comparison_path=str(comparison),
        comparison_sha256=queue.digest(comparison),checks=checks))
    plan = directory / "plan.json"
    queue.save(plan,dict(schema="round1p4-production-v1",solver_commit=commit,
        launcher_sha256=queue.digest(Path(__file__)),driver_sha256=queue.digest(driver),
        qualification_sha256=queue.digest(qual),observations=str(obs),observation_manifest_sha256=obs_sha,
        dispersion_prior_sha256=disp_sha,created=queue.now(),slots=slots))
    print(f"{directory}  {queue.digest(plan)}")


def revision_parent(repo, commit):
    return subprocess.check_output(["git", "-C", repo, "rev-parse", commit+"^"], text=True).strip()


def worker(directory, key, plan_sha):
    p = queue.verify_plan(SOURCE)
    path = directory / "plan.json"
    require(queue.digest(path) == plan_sha, "production plan changed")
    plan = queue.read(path)
    repo = Path(p["repo"])
    inv = repo / queue.INV
    driver = inv / "run_acos_round1p4.jl"
    disp = inv / "round1p4_dispersion_prior.toml"
    obs = Path(plan["observations"])
    require(plan["schema"] == "round1p4-production-v1" and revision(repo) == plan["solver_commit"]
            and queue.digest(driver) == plan["driver_sha256"]
            and queue.digest(Path(__file__)) == plan["launcher_sha256"]
            and queue.digest(directory / "fits/qualification.json") == plan["qualification_sha256"]
            and queue.digest(obs / "manifest.json") == plan["observation_manifest_sha256"]
            and queue.digest(disp) == plan["dispersion_prior_sha256"], "production inputs changed")
    slot = plan["slots"][key]
    host, gpu = slot["host"], slot["gpu"]
    require(host == queue.hostname() and key == f"{host}-gpu{gpu}", "wrong worker host or GPU")
    status_path = directory / "logs" / f"{key}.json"
    status = dict(time=queue.now(),host=host,gpu=gpu,pid=os.getpid(),scene_indices=slot["scene_indices"],
                  solver_commit=plan["solver_commit"])
    with queue.try_lock(f"acos-round1-gpu{gpu}") as locked:
        require(locked, "this GPU already has a worker")
        try:
            require(queue.free_memory(gpu) >= p["min_free_mib"], "insufficient free GPU memory")
            env, julia = queue.julia_env(p,host,gpu)
            env["RRS_XCO2_FLOAT_TYPE"] = "Float32"
            status["state"] = "initializing"
            queue.save(status_path,status)
            args = [*julia,str(driver),"fit",p["release"],str(obs),str(disp),str(directory/"fits"),
                    *(str(i) for i in slot["scene_indices"])]
            with (directory / "logs" / f"{key}.log").open("a", buffering=1) as log:
                print(queue.now(), "starting", key, flush=True, file=log)
                with subprocess.Popen(args,cwd=repo,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                      text=True,bufsize=1) as child:
                    status["julia_pid"] = child.pid
                    queue.save(status_path,status)
                    for line in child.stdout:
                        log.write(line)
                        if "Round 1.4 qualification verified" in line:
                            status.update(state="qualified",qualification_time=queue.now())
                            queue.save(status_path,status)
                        if "Starting Round 1.4 fit" in line and status["state"] != "running":
                            status.update(state="running",first_fit=queue.now())
                            queue.save(status_path,status)
                    require(child.wait() == 0, "Julia worker failed; inspect its log")
            expected = [(arm,i,m) for arm in ARMS for i in slot["scene_indices"] for m in range(1,12)]
            require(all((directory / "fits" / arm / f"acos19_{i:03d}_member{m:02d}.nc").is_file()
                        for arm,i,m in expected), "missing fit products after worker exit")
            status.update(state="finished",finished=queue.now(),attempts=len(expected))
        except Exception as exc:
            status.update(state="failed",finished=queue.now(),error=str(exc))
            raise
        finally:
            queue.save(status_path,status)


if __name__ == "__main__":
    mode, target, *args = sys.argv[1:]
    directory = Path(target).resolve()
    if mode == "prepare" and len(args) == 1:
        prepare(directory,Path(args[0]).resolve())
    elif mode == "worker" and len(args) == 2:
        worker(directory,*args)
    else:
        raise SystemExit("prepare DIRECTORY PRECISION_REPORT | worker DIRECTORY SLOT PLAN_SHA256")
