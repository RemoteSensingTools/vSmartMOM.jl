# Retrieval round provenance

Run each new round or subround from a committed source and configuration
snapshot. If an increment changes only configuration, it can reuse the code
commit, but it still needs an immutable copy of its configuration and its own
run manifest. Commit each scientifically meaningful code or configuration
increment before launching it. Use a separate output directory or run ID;
never relabel older outputs as results of a new method.

Save a manifest beside the outputs before launch. Record:

- The branch, full commit, worktree status, launcher, command and relevant
  environment settings, dependency lockfile, precision, and hardware.
- The round and correction arms, correction sign and source, geometry and
  spectral sampling, fixed/retrieved parameters, state transforms, priors and
  bounds, covariance, and solver/validation gates. Point to the exact files
  containing the resolved values, not just the default templates.
- Hashes and locations for the truth, observations, instrument calibrations,
  opacity data, and configuration. Record the noise model, seed recipe and
  realized seed table; pair arms with the same noise within each member.
- Validation results, launch and completion timestamps, and failures.
  Treat completed attempts and converged, usable fits separately.

For a run that already started from a dirty worktree, do not replace its
recorded source identity with a later commit. Preserve the launch-era revision
and available source signatures. Archive the matching current files in a
commit, identify which files the original records actually authenticate, and
label all other files and hashes as a retrospective snapshot. Never rewrite
original NetCDF provenance to match a later Git commit.

For the December 2026 ACOS-grid Round 1, use
`run_acos_round1_pilot_then_batch.jl` as the recorded batch launcher.
`launch_acos_round1_retrieval_gate.sh` preserves the earlier validation
launcher, not the batch command. The retrospective run manifest lives
beside the fit output, not in Git; it includes local data paths and input
checksums. No truth data, retrieval files, or external calibrations belong in
the source commit.
