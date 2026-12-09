#!/usr/bin/env bash
set -euo pipefail

# The two production lists are odd/even scene IDs, independent of arm.
[[ $# == 3 ]] || { printf 'usage: %s pilot|fit RELEASE 0|1\n' "$0" >&2; exit 2; }
mode=$1
release=$2
gpu=$3
[[ $(hostname -s) == wurst && "$gpu" =~ ^[01]$ ]] || { printf 'Run on Wurst GPU 0 or 1.\n' >&2; exit 2; }
case "$mode" in
    pilot)
        scene_ids=()
        pilot_lock="/tmp/$USER-acos-round1-imperfect-pilot.lock"
        prefix=(flock -n "$pilot_lock")
        ;;
    fit)
        mapfile -t scene_ids < <(seq "$((1+gpu))" 2 80)
        prefix=()
        ;;
    *)
        printf 'Expected pilot or fit.\n' >&2
        exit 2
        ;;
esac

here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
julia="$HOME/.julia/juliaup/julia-1.12.5+0.x64.linux.gnu/bin/julia"
root=${ROUND1_OUT:-"$HOME/data/XCO2_RRS_sensitivity/new"}
cache=${ROUND1_WURST_DEPOT:-/tmp/rrs-round1-wurst-depot.LNz827}
test -d "$cache/compiled" || { printf 'Missing tested Wurst CUDA depot: %s\n' "$cache" >&2; exit 1; }
test -r "$release/observation_audit.json"
export ROUND1_OUT="$root"
export JULIA_DEPOT_PATH="$cache:$HOME/.julia:"
export CUDA_VISIBLE_DEVICES="$gpu" CUDA_DEVICE=0
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset LD_LIBRARY_PATH CUDA_HOME ROUND1_RETRIEVAL_OUT ROUND1_SCENE_PLAN ROUND1_ANALYZER
unset SOLAR_OUT O2_CHUNK_POINTS CO2_CHUNK_POINTS AEROSOL_NSTREAMS RRS_XCO2_FLOAT_TYPE
unset TRUTH_SZA_DEG TRUTH_VZA_DEG TRUTH_RELATIVE_AZIMUTH_DEG RAMAN_SHOULDER_CM
unset VSMARTMOM_ABSCO_DIR VSMARTMOM_HITRAN_LUT_DIR O2_ABSCO_LUT O2_H2O_LUT
unset WEAK_H2O_ABSCO_LUT WEAK_CO2_ABSCO_LUT STRONG_H2O_ABSCO_LUT STRONG_CO2_ABSCO_LUT
exec "${prefix[@]}" flock -n "/tmp/$USER-acos-round1-gpu$gpu.lock" "$julia" \
    --startup-file=no --compiled-modules=yes --pkgimages=no --project="$root/env" \
    "$here/run_acos_round1_lut_retrievals.jl" "$mode" "$release" "${scene_ids[@]}"
