#!/usr/bin/env python3
"""Prepare an immutable Round 1.2 or 1.3 observation release; never run retrievals."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path
import tempfile

from netCDF4 import Dataset
import numpy as np

import build_round7_observations as lut_tools


SCHEMA = "acos19-round1-lut-observations-v1"
ARMS = ("round1p2", "round1p3")
MEMBERS = tuple(range(1, 12))
LUT_SHA = "502a3070ff6db5041285222172a2584e89c7845dca8841adf21538097b1fe1b2"
ALBEDO_NAMES = ("o2a_P0", "o2a_P1", "o2a_P2")
GEOMETRY = (1000.0, 30.0, 0.0, 0.0)
REQUIRE = lut_tools.require
SHA = lut_tools.sha256
FINITE = lut_tools.finite


def check_attrs(ds, expected, context):
    for key, value in expected.items():
        REQUIRE(ds.getncattr(key) == value, f"{context}: wrong {key}")


def correction_inputs(arm, member, truth_coeffs, fit, identity):
    if arm == "round1p2":
        return dict(member=member, status="ready", albedo_source="truth", coefficients=truth_coeffs.tolist())
    source = dict(member=member, albedo_source="uncorrected_fit", fit_path=f"uncorrected/{fit.name}")
    if not fit.is_file():
        return dict(source, status="unpublished_uncorrected")
    source["fit_sha256"] = SHA(fit)
    with Dataset(fit) as ds:
        check_attrs(ds, dict(identity, arm="uncorrected", member=member, retrieval_attempt_complete=1), fit)
        attrs = ds.__dict__
        if attrs.get("failure"):
            return dict(source, status="uncorrected_solver_error", detail=attrs["failure"])
        REQUIRE("converged" in attrs and "fit_quality_ok" in attrs, f"{fit}: missing fit flags")
        if attrs["converged"] != 1:
            return dict(source, status="uncorrected_nonconverged", outcome=int(attrs["outcome"]))
        if attrs["fit_quality_ok"] != 1:
            return dict(source, status="uncorrected_quality_rejected", outcome=int(attrs["outcome"]))
        names = list(ds["parameter_name"][:])
        REQUIRE(len(names) == len(set(names)) == 37, f"{fit}: unexpected state layout")
        state = dict(zip(names, FINITE(ds["state"][:], "uncorrected state")))
        p = [float(state[key]) for key in ALBEDO_NAMES]
        return dict(source, status="ready", coefficients=p)


def subtract_o2(original, mask, correction):
    REQUIRE(mask.shape == original.shape and mask.dtype == bool, "invalid O2 channel mask")
    REQUIRE(correction.shape == (np.count_nonzero(mask),), "invalid O2 correction size")
    corrected = original.copy()
    corrected[mask] -= correction
    return corrected


class NativeLUT:
    def __init__(self, directory):
        path = directory / "o2a_raman_lut_psurf1000.nc"
        REQUIRE(SHA(path) == LUT_SHA, "the clear, SIF-off Round 1 LUT does not match the approved file")
        self.lookup = lut_tools.RamanLUT(directory)
        with Dataset(path) as ds:
            self.grid = FINITE(ds["wn"][:], "LUT wavenumber")
            self.rho_bounds = tuple(FINITE(ds["albedo"][:], "LUT albedo")[[0, -1]])
        self.cache = {}

    def evaluate(self, p, basis, wavelength, analyzer, geometry):
        REQUIRE(tuple(geometry) == GEOMETRY, "truth does not match the Round 1 geometry/pressure")
        # Keep the full band anchor even though the two spectral grids have offset nodes.
        nu = self.grid[(basis[0] <= self.grid) & (self.grid <= basis[-1])]
        REQUIRE(nu.size > 1, "no native grid coverage")
        rho = lut_tools.albedo_spectrum(p, nu, (basis[0], basis[-1]))
        # Check the polynomial's extrema over the complete band as well as all sampled albedos.
        x = np.array([-1.0, 1.0])
        if p[2] and abs(p[1] / (3 * p[2])) < 1:
            x = np.append(x, -p[1] / (3 * p[2]))
        extrema = p[0] + p[1]*x + p[2]*(3*x*x-1)/2
        lo, hi = self.rho_bounds
        if np.min(extrema) < lo or np.max(extrema) > hi or np.min(rho) < lo or np.max(rho) > hi:
            return None
        key = (tuple(p), tuple(basis[[0, -1]]), tuple(analyzer), wavelength.tobytes(), geometry)
        if key not in self.cache:
            s = self.lookup.evaluate(nu, rho, *geometry)
            delta = s["cabannes"] + s["rrs"] - s["rayleigh"]
            correction = lut_tools.instrument_operator(nu, delta, analyzer, wavelength)
            self.cache[key] = (nu, rho, delta, correction)
        return self.cache[key]


def release_scene(output, root, arm, scene_plan, record, signatures, lut):
    scene = scene_plan["scene_id"]
    truth_path = root / f"{scene}.nc"
    obs = root / "observations_round1" / f"{scene}_observations.nc"
    REQUIRE(SHA(truth_path) == record["truth"]["sha256"], f"{scene}: truth changed")
    obs_sha = SHA(obs)
    REQUIRE(obs_sha == record["observations"]["sha256"], f"{scene}: original observations changed")
    identity = dict(signatures, scene_id=scene, obs_sha256=obs_sha)
    with Dataset(truth_path) as ds:
        check_attrs(ds, dict(scene_id=scene, simulation_complete=1,
                             scene_plan_sha256=signatures["scene_plan_sha256"]), truth_path)
        basis = FINITE(ds["wavenumber_o2a"][:], "complete O2 basis")
        geometry = tuple(float(x) for x in (ds["pressure_interface"][-1], ds.sza_deg,
                                            ds.vza_deg, ds.relative_azimuth_deg))
        analyzer = FINITE(ds["analyzer_o2a"][:], "truth OCO analyzer")
    REQUIRE(np.all(np.diff(basis) > 0), "invalid truth wavenumber grid")
    REQUIRE(geometry == GEOMETRY, "unexpected scene geometry")
    with Dataset(obs) as ds:
        check_attrs(ds, dict(scene_id=scene, observation_complete=1, truth_sha256=record["truth"]["sha256"],
                             scene_plan_sha256=signatures["scene_plan_sha256"], unperturbed_member=11), obs)
        seeds = np.asarray(ds["random_seed_uint64"][:], dtype=np.uint64)
        REQUIRE(np.array_equal(ds["member_index"][:], MEMBERS), "unexpected noise member order")
        band = np.asarray(ds["band_index"][:], dtype=np.int8)
        wave = FINITE(ds["wavelength_nm"][:], "detector wavelengths")
        var = FINITE(ds["Se_diagonal"][:], "original measurement covariance")
        unc = FINITE(ds["measurement_uncorrected"][:], "original measurement")
        ideal_delta = FINITE(ds["delta_y"][:], "exact Round 1.1 correction")
        noise = FINITE(ds["injected_measurement_noise"][:], "original noise")
    mask = band == 1
    REQUIRE(mask.sum() == 934 and np.array_equal(np.unique(band), [1, 2, 3]), "wrong OCO band layout")
    REQUIRE(unc.shape == noise.shape == (11, len(band)) and var.shape == wave.shape == band.shape
            and len(seeds) == 11 and seeds[-1] == 0 and np.all(noise[-1, :] == 0) and np.all(var > 0),
            "inconsistent observation dimensions or noise")
    truth_coeffs = FINITE(scene_plan["coefficients_o2a"], "true albedo coefficients")
    wn = lut.grid[(basis[0] <= lut.grid) & (lut.grid <= basis[-1])]
    coeffs = np.full((11, 3), np.nan)
    corrected = np.full_like(unc, np.nan)
    delta = np.full((11, len(wn), 3), np.nan)
    correction = np.full_like(unc, np.nan)
    albedo = np.full((11, len(wn)), np.nan)
    statuses = []
    for i, member in enumerate(MEMBERS):
        fit = root / "retrievals_round1" / "uncorrected" / f"{scene}_member{member:02d}.nc"
        item = correction_inputs(arm, member, truth_coeffs, fit, identity)
        statuses.append(item)
        if item["status"] != "ready":
            continue
        p = np.asarray(item["coefficients"])
        coeffs[i] = p
        evaluated = lut.evaluate(p, basis, wave[mask], analyzer, geometry)
        if evaluated is None:
            REQUIRE(arm == "round1p3", f"{scene}: truth reflectance outside LUT")
            item["status"] = "retrieved_albedo_out_of_domain"
            continue
        nu, albedo[i], s, corr_o2 = evaluated
        REQUIRE(np.array_equal(nu, wn), "unexpected change in native spectral grid")
        delta[i] = s.T
        correction[i] = 0.0
        correction[i, mask] = corr_o2
        corrected[i] = subtract_o2(unc[i], mask, corr_o2)
        item["rms_from_exact_correction_detector_sigma"] = float(
            np.linalg.norm((corr_o2 - ideal_delta[mask]) / np.sqrt(var[mask])) / np.sqrt(mask.sum()))

    ready = np.array([r["status"] == "ready" for r in statuses], dtype=np.int8)
    path = output / f"{scene}.nc"
    with Dataset(path, "w", format="NETCDF4") as ds:
        ds.setncatts(dict(identity, arm=arm, correction_schema=SCHEMA, lut_sha256=LUT_SHA,
                           truth_sha256=record["truth"]["sha256"], release_scene_complete=1,
                           pressure_hpa=1000.0, sza_deg=30.0, vza_deg=0.0, raz_deg=0.0,
                           basis_low_cm1=basis[0], basis_high_cm1=basis[-1]))
        for key, length in (("sample", len(wave)), ("member", 11), ("wn", len(wn)),
                            ("stokes", 3), ("coefficient", 3), ("analyzer", len(analyzer))):
            ds.createDimension(key, length)

        def put(name, dims, data, units="1"):
            x = ds.createVariable(name, data.dtype, dims, fill_value=False,
                                  zlib=data.ndim > 1, complevel=2)
            x.units = units
            x[:] = data

        put("member_index", ("member",), np.asarray(MEMBERS, dtype=np.int8))
        put("ready", ("member",), ready)
        put("wavelength_nm", ("sample",), wave, "nm")
        put("band_index", ("sample",), band)
        put("Se_diagonal", ("sample",), var, "(mW m-2 sr-1 nm-1)^2")
        put("random_seed_uint64", ("member",), seeds)
        put("injected_measurement_noise", ("member", "sample"), noise, "mW m-2 sr-1 nm-1")
        put("source_wavenumber", ("wn",), wn, "cm-1")
        put("analyzer_coefficients", ("analyzer",), analyzer)
        put("albedo_coefficients", ("member", "coefficient"), coeffs)
        put("lut_albedo", ("member", "wn"), albedo)
        put("delta_stokes", ("member", "wn", "stokes"), delta, "mW m-2 sr-1 (cm-1)-1")
        put("correction", ("member", "sample"), correction, "mW m-2 sr-1 nm-1")
        put("measurement_corrected", ("member", "sample"), corrected, "mW m-2 sr-1 nm-1")
    return dict(scene=scene, file=path.name, sha256=SHA(path), original_obs_sha256=obs_sha, members=statuses)


def build(root, lut_path, arm, out):
    REQUIRE(arm in ARMS and not out.exists(), "invalid arm or release path already exists")
    archive = root / "retrievals_round1/provenance_2026-12-09/round1_run_manifest.json"
    prov = json.loads(archive.read_bytes())
    signatures = dict(adapter_signature=prov["source"]["retrieval_adapter_signature"])
    for label, name in (("scene_plan", "round1_scene_plan.json"), ("aod_prior", "round1_retrieval_aod_priors.json"),
                        ("co2_prior", "round1_retrieval_co2_prior.json")):
        signatures[f"{label}_sha256"] = SHA(root / name)
        REQUIRE(signatures[f"{label}_sha256"] == prov["inputs"][label]["sha256"], f"{label} differs from Round 1")
    plan = json.loads((root / "round1_scene_plan.json").read_bytes())
    records = {row["scene"]: row for row in prov["scenes"]}
    REQUIRE(len(plan["scenes"]) == len(records) == 80, "wrong count of Round 1 truth scenes")
    lut = NativeLUT(lut_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".round1-lut-", dir=out.parent) as temp:
        release = Path(temp) / "release"
        release.mkdir()
        scenes = []
        for scene in plan["scenes"]:
            sid = scene["scene_id"]
            p = plan["surface_legendre_coefficients"][scene["surface"]]["o2a"]
            scenes.append(release_scene(release, root, arm, dict(scene, coefficients_o2a=p),
                                        records[sid], signatures, lut))
        counts = Counter(m["status"] for s in scenes for m in s["members"])
        REQUIRE(sum(counts.values()) == 880, "invalid census")
        REQUIRE(arm != "round1p2" or counts["ready"] == 880, "Round 1.2 release is incomplete")
        manifest = dict(schema=SCHEMA, arm=arm, round1_root=str(root),
                        created_utc=datetime.now(timezone.utc).isoformat(), base_manifest_sha256=SHA(archive),
                        lut_sha256=LUT_SHA, lut_file=str(lut_path / "o2a_raman_lut_psurf1000.nc"),
                        lut_stencil=lut.lookup.provenance,
                        builder_sha256=SHA(Path(__file__)), lookup_code_sha256=SHA(Path(lut_tools.__file__)),
                        spectral_route="native_lut_wavenumbers, then wavelength Gaussian and OCO resampling",
                        correction="original uncorrected O2 measurement minus H(Cabannes+RRS-Rayleigh)",
                        **signatures, counts=counts, scenes=scenes)
        with (release / "manifest.json").open("x") as stream:
            json.dump(manifest, stream, indent=2, allow_nan=False)
            stream.write("\n")
        REQUIRE(not out.exists(), "release path appeared during preparation")
        release.rename(out)
    print(f"{out}: {dict(counts)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--lut-dir", type=Path, required=True)
    parser.add_argument("--arm", choices=ARMS, required=True)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    build(a.root.resolve(), a.lut_dir.resolve(), a.arm, a.out.resolve())


if __name__ == "__main__":
    main()
