#!/usr/bin/env python3
"""Resume the existing Round 1 driver on four disjoint, fixed scene lists."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import subprocess


SLOTS = ("curry-gpu0", "curry-gpu1", "wurst-gpu0", "wurst-gpu1")
DRIVER = "RRS_XCO2/inversion/run_acos_round1_retrievals.jl"
FILENAME = re.compile(r"(acos19_\d{3})_member(\d{2})\.nc")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_text())


def make_plan(root, provenance_path, plan_path):
    from netCDF4 import Dataset

    provenance = read_json(provenance_path)
    out = root / "retrievals_round1"
    src = provenance["source"]
    inputs = provenance["inputs"]
    arms = tuple(provenance["retrieval"]["arms"])
    members = tuple(provenance["retrieval"]["members"])
    scenes = {r["scene"]: r["observations"]["sha256"] for r in provenance["scenes"]}
    scene_plan = read_json(root / "round1_scene_plan.json")
    aerosol = {r["scene_id"]: r["aerosol_case"] != "none" for r in scene_plan["scenes"]}
    require(len(scenes) == 80 and set(scenes) == set(aerosol), "unexpected Round 1 scene list")
    require(arms == ("uncorrected", "round1p1") and set(members) == set(range(1, 12)),
            "unexpected arms or members")

    remaining = {scene: len(arms) * len(members) for scene in scenes}
    for arm in arms:
        for path in sorted((out / arm).glob("*.nc")):
            match = FILENAME.fullmatch(path.name)
            require(match, f"unrecognized fit file: {path}")
            scene, member = match[1], int(match[2])
            require(scene in scenes and member in members, f"unexpected fit identifiers: {path}")
            expected = dict(
                scene_id=scene, arm=arm, member=member, retrieval_attempt_complete=1,
                failure="", converged=1, fit_quality_ok=1, obs_sha256=scenes[scene],
                adapter_signature=src["retrieval_adapter_signature"],
                scene_plan_sha256=inputs["scene_plan"]["sha256"],
                aod_prior_sha256=inputs["aod_prior"]["sha256"],
                co2_prior_sha256=inputs["co2_prior"]["sha256"],
            )
            with Dataset(path) as ds:
                require(all(ds.getncattr(k) == v for k, v in expected.items()),
                        f"existing fit failed checkpoint validation: {path}")
            remaining[scene] -= 1

    jobs = {slot: [] for slot in SLOTS}
    loads = Counter()
    per_case = Counter()

    def assign(slot, scene):
        jobs[slot].append(scene)
        loads[slot] += remaining[scene]
        per_case[slot, aerosol[scene]] += remaining[scene]

    # Keep the first partially completed scene on the original Curry slot.
    todo = [s for s in sorted(scenes) if remaining[s]]
    partial = [s for s in todo if remaining[s] < len(arms) * len(members)]
    if partial:
        first = partial[0]
        assign(SLOTS[0], first)
        todo.remove(first)
    for scene in sorted(todo, key=lambda s: (-remaining[s], s)):
        slot = min(SLOTS, key=lambda k: (loads[k], per_case[k, aerosol[scene]], k))
        assign(slot, scene)

    assigned = [s for batch in jobs.values() for s in batch]
    require(len(assigned) == len(set(assigned)) and set(assigned) == {s for s in scenes if remaining[s]},
            "shards have gaps or overlaps")
    require(all(jobs.values()), "fewer than four nonempty shards")
    launcher_revision = subprocess.check_output([
        "git", "-C", src["worktree"], "rev-parse", "HEAD",
    ], text=True).strip()
    plan = dict(
        schema="acos19-round1-dispatch-v1", recorded_at_utc=datetime.now(timezone.utc).isoformat(),
        root=str(root), provenance_path=str(provenance_path),
        provenance_sha256=hashlib.sha256(provenance_path.read_bytes()).hexdigest(),
        campaign_source_snapshot=src["archive_commit"], dispatcher_revision=launcher_revision,
        worktree=src["worktree"], members=list(members),
        planned_fits=sum(remaining.values()), reusable_fits=len(scenes)*len(arms)*len(members)-sum(remaining.values()),
        complete_scenes=sorted(s for s in scenes if not remaining[s]),
        slots={slot: dict(scenes=sorted(jobs[slot]), fits=loads[slot],
                          clear_fits=per_case[slot, False], aerosol_fits=per_case[slot, True]) for slot in SLOTS},
    )
    with plan_path.open("x") as f:
        json.dump(plan, f, indent=2)
        f.write("\n")
    print(json.dumps({k: v for k, v in plan.items() if k in
                      ("planned_fits", "reusable_fits", "complete_scenes", "slots")}, indent=2))


def run_worker(plan_path, slot, pkgimages, dispatcher_revision):
    plan = read_json(plan_path)
    require(plan["schema"] == "acos19-round1-dispatch-v1", "wrong plan schema")
    host, gpu = slot.split("-gpu")
    require(host == socket.gethostname().split(".")[0], f"{slot} is assigned to {host}")
    blocks = [s for job in plan["slots"].values() for s in job["scenes"]]
    require(len(blocks) == len(set(blocks)), "dispatch lists overlap")
    provenance_bytes = Path(plan["provenance_path"]).read_bytes()
    require(hashlib.sha256(provenance_bytes).hexdigest() == plan["provenance_sha256"], "run provenance changed")
    provenance = json.loads(provenance_bytes)
    repo = Path(plan["worktree"])
    root = Path(plan["root"])
    subprocess.run(
        ["git", "-C", str(repo), "diff", "--quiet", plan["campaign_source_snapshot"],
         "--", "src", "ext", "Project.toml", "RRS_XCO2",
         ":(exclude,top)RRS_XCO2/inversion/dispatch_acos_round1_shards.py"], check=True,
    )
    launcher_revision = dispatcher_revision or plan["dispatcher_revision"]
    subprocess.run(
        ["git", "-C", str(repo), "merge-base", "--is-ancestor", plan["dispatcher_revision"],
         launcher_revision], check=True,
    )
    subprocess.run(
        ["git", "-C", str(repo), "diff", "--quiet", launcher_revision,
         "--", "RRS_XCO2/inversion/dispatch_acos_round1_shards.py"], check=True,
    )
    env = os.environ.copy()
    for key in ("LD_LIBRARY_PATH", "CUDA_HOME", "ROUND1_RETRIEVAL_OUT", "ROUND1_SCENE_PLAN",
                "ROUND1_ANALYZER", "SOLAR_OUT", "O2_CHUNK_POINTS", "CO2_CHUNK_POINTS",
                "AEROSOL_NSTREAMS", "RRS_XCO2_FLOAT_TYPE", "TRUTH_SZA_DEG", "TRUTH_VZA_DEG",
                "TRUTH_RELATIVE_AZIMUTH_DEG", "RAMAN_SHOULDER_CM"):
        env.pop(key, None)
    env.update(
        ROUND1_OUT=str(root), ROUND1_MEMBERS=",".join(map(str, plan["members"])),
        CUDA_VISIBLE_DEVICES=gpu, CUDA_DEVICE="0", JULIA_PKG_PRECOMPILE_AUTO="0",
        JULIA_NUM_THREADS="2", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
    )
    compiled_modules = "existing"
    if pkgimages == "no":
        private_depot = Path(env.get("JULIA_DEPOT_PATH", "").split(":")[0])
        require(private_depot.is_absolute() and private_depot.parent == Path("/tmp")
                and private_depot.name.startswith("rrs-round1-") and private_depot.is_dir(),
                "disabling package images requires an isolated Round 1 CUDA depot")
        compiled_modules = "yes"
    for key in ("scene_plan", "aod_prior", "co2_prior", "julia_project", "julia_manifest",
                "stokes_coefficients", "parameter_yaml"):
        saved = provenance["inputs"][key]
        require(hashlib.sha256(Path(saved["path"]).read_bytes()).hexdigest() == saved["sha256"],
                f"archived input no longer matches: {key}")
    env["ROUND1_ANALYZER"] = provenance["inputs"]["stokes_coefficients"]["path"]
    for key, saved in provenance["external_inputs_fingerprinted_after_launch"].items():
        path = Path(saved["path"])
        stat = path.stat()
        mtime = datetime.fromtimestamp(stat.st_mtime, timezone.utc).isoformat()
        require(stat.st_size == saved["bytes"] and mtime == saved["mtime_utc"],
                f"external input size or mtime changed: {key}")
        env["SOLAR_OUT" if key == "solar_transmission" else key.upper()] = str(path)
    julia = Path.home() / ".julia/juliaup/julia-1.12.5+0.x64.linux.gnu/bin/julia"
    scenes = plan["slots"][slot]["scenes"]
    ids = [str(int(s.split("_")[-1])) for s in scenes]
    require(ids, f"empty shard {slot}")
    print(f"{datetime.now(timezone.utc).isoformat()} {slot}: {', '.join(scenes)}", flush=True)
    print(f"Dispatcher {launcher_revision}; compiled modules: {compiled_modules}; package images: {pkgimages}",
          flush=True)
    os.execvpe("flock", [
        "flock", "-n", f"/tmp/{env['USER']}-acos-round1-gpu{gpu}.lock",
        str(julia), "--startup-file=no", f"--compiled-modules={compiled_modules}", f"--pkgimages={pkgimages}",
        f"--project={root / 'env'}", str(repo / DRIVER), "fit", *ids,
    ], env)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="action", required=True)
    plan = modes.add_parser("plan")
    plan.add_argument("root", type=Path)
    plan.add_argument("provenance", type=Path)
    plan.add_argument("output", type=Path)
    run = modes.add_parser("run")
    run.add_argument("plan", type=Path)
    run.add_argument("slot", choices=SLOTS)
    run.add_argument("--pkgimages", choices=("existing", "no"), default="existing")
    run.add_argument("--dispatcher-revision", help="allow an explicitly recorded launcher-only revision")
    args = parser.parse_args()
    if args.action == "plan":
        make_plan(args.root, args.provenance, args.output)
    else:
        run_worker(args.plan, args.slot, args.pkgimages, args.dispatcher_revision)


if __name__ == "__main__":
    main()
