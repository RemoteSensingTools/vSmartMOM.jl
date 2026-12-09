"""Write the ACOS-grid truth plan or its separate retrieval AOD priors."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path


CATALOG = Path(__file__).resolve().parents[2] / "truth_map" / "scene_components.dat"
SPECIES = ("sulfate", "organic_carbon", "utls_sulfate")
XCO2_PPM = (395.0, 397.5, 400.0, 402.5, 405.0)
SCENE_PLAN_SCHEMA = "rrs-xco2-acos-grid-round1-plan-v1"
# Preserve the historical v1 serialization used to identify truth output.
SCENE_PLAN_CLEAR_AOD_PRIOR_FRACTION = 0.1
CLEAR_AOD_RETRIEVAL_PRIOR_FRACTION = 0.001


def read_catalog(raw):
    sections = {}
    for line in raw.decode().splitlines():
        line = line.strip()
        if line.startswith("[") and line.endswith("]"):
            rows = sections.setdefault(line[1:-1], [])
        elif line and not line.startswith("#"):
            rows.append(line.split())
    return sections


def make_plan(raw):
    sections = read_catalog(raw)
    surfaces = [row[0] for row in sections["SURFACE_TYPES"]]
    surface_coefficients = {surface: {} for surface in surfaces}
    for surface, band, *coeffs in sections["SURFACE_LEGENDRE_COEFFICIENTS"]:
        surface_coefficients[surface][band] = list(map(float, coeffs))
    species = {row[0]: row for row in sections["AEROSOL_SPECIES"]}
    aerosols = {row[0]: row for row in sections["AEROSOL_CASES"]}
    assert len(surfaces) == 4 and all(len(bands) == 3 for bands in surface_coefficients.values())
    assert tuple(species) == SPECIES
    aerosol_on = dict(zip(SPECIES, map(float, aerosols["aod760_0p28"][5:8])))
    assert math.isclose(sum(aerosol_on.values()), 0.28, abs_tol=1e-8)

    scenes = []
    for i, (surface, aerosol, sif, xco2) in enumerate(itertools.product(
        surfaces, ("none", "aod760_0p28"), (False, True), XCO2_PPM
    ), start=1):
        aod = dict(zip(SPECIES, map(float, aerosols[aerosol][5:8])))
        scenes.append({
            "scene_id": f"acos19_{i:03d}",
            "surface": surface,
            "aerosol_case": aerosol,
            "true_xco2_ppm": xco2,
            "true_aod760": aod,
            "log_aod760_prior_mean": {
                sp: math.log(
                    tau if tau > 0 else SCENE_PLAN_CLEAR_AOD_PRIOR_FRACTION * aerosol_on[sp]
                )
                for sp, tau in aod.items()
            },
            "true_sif_amplitude_757_mw_m2_sr_nm": 0.5 if sif else 0.0,
        })
    assert len(scenes) == 80 and len({row["scene_id"] for row in scenes}) == 80
    assert sum(row["true_sif_amplitude_757_mw_m2_sr_nm"] > 0 for row in scenes) == 40
    assert sum(row["true_aod760"]["sulfate"] == 0 for row in scenes) == 40

    return {
        "schema": SCENE_PLAN_SCHEMA,
        "contains_radiances": False,
        "validated_for_production": False,
        "scene_catalog_sha256": hashlib.sha256(raw).hexdigest(),
        "surface_pressure_hpa": 1000.0,
        "pressure_interface_fractions": [1.0e-4, *(i / 19 for i in range(1, 20))],
        "co2_background_and_prior_ppm": 400.0,
        "co2_exponential_scale_height_km": 10.0,
        "co2_anomaly_top_agl_km": 10.0,
        "sif_reference_nm": 757.0,
        "sif_gamma": 0.0018,
        "sif_amplitude_prior_sigma_mw_m2_sr_nm": 0.3,
        "sif_gamma_prior_sigma": 7.0e-6,
        "aerosol_profile_parameters": {
            name: {
                "altitude_mode_km": float(row[6]),
                "altitude_lognormal_sigma": float(row[8]),
            }
            for name, row in species.items()
        },
        "log_aod760_prior_variance": dict(zip(SPECIES, (0.25, 0.25, 3.24))),
        "aerosol_free_aod_prior_fraction_of_aerosol_on": SCENE_PLAN_CLEAR_AOD_PRIOR_FRACTION,
        "surface_legendre_coefficients": surface_coefficients,
        "scenes": scenes,
    }


def make_retrieval_aod_priors(raw):
    """Use the truth plan's physical AODs, not its superseded log prior centers."""
    plan = json.loads(raw)
    if plan["schema"] != SCENE_PLAN_SCHEMA:
        raise ValueError("expected a v1 ACOS-grid truth plan")
    by_case = {}
    for scene in plan["scenes"]:
        case = scene["aerosol_case"]
        aod = {sp: scene["true_aod760"][sp] for sp in SPECIES}
        if by_case.setdefault(case, aod) != aod:
            raise ValueError(f"truth AOD varies within aerosol case {case}")
    if by_case.keys() != {"none", "aod760_0p28"}:
        raise ValueError("expected one aerosol-free and one aerosol-on truth case")
    if any(by_case["none"].values()):
        raise ValueError("aerosol-free truth must have zero AOD")
    on = by_case["aod760_0p28"]
    if not all(math.isfinite(aod) and aod > 0 for aod in on.values()):
        raise ValueError("aerosol-on truth AODs must be finite and positive")
    variances = {sp: plan["log_aod760_prior_variance"][sp] for sp in SPECIES}
    if not all(math.isfinite(var) and var > 0 for var in variances.values()):
        raise ValueError("log-AOD prior variances must be finite and positive")

    centers = {
        "none": {sp: aod * CLEAR_AOD_RETRIEVAL_PRIOR_FRACTION for sp, aod in on.items()},
        "aod760_0p28": on,
    }
    return {
        "schema": "rrs-xco2-acos-grid-round1-retrieval-aod-priors-v1",
        "scene_plan_sha256": hashlib.sha256(raw).hexdigest(),
        "aod_reference_nm": 760,
        "aerosol_free_aod_prior_fraction_of_aerosol_on": CLEAR_AOD_RETRIEVAL_PRIOR_FRACTION,
        "log_aod760_prior_variance": variances,
        "initial_log_aod760": "same_as_log_aod760_prior_mean",
        "aerosol_cases": {
            case: {
                "aod760_at_prior_center": physical,
                "log_aod760_prior_mean": {sp: math.log(aod) for sp, aod in physical.items()},
            }
            for case, physical in centers.items()
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--retrieval-aod-priors-from",
        metavar="SCENE_PLAN",
        type=Path,
        help="write only retrieval AOD priors tied to an existing, unchanged truth plan",
    )
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.retrieval_aod_priors_from is None:
        plan = make_plan(CATALOG.read_bytes())
        summary = f"{len(plan['scenes'])} planned scenes"
    else:
        plan = make_retrieval_aod_priors(args.retrieval_aod_priors_from.read_bytes())
        summary = "retrieval-only log-AOD priors"
    with args.output.open("x") as stream:
        json.dump(plan, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"{summary}; no radiances computed: {args.output}")


if __name__ == "__main__":
    main()
