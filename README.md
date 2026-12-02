# SelectionUnbiasing

Event-by-event reweighting to remove selection bias from heavy-ion jet samples, following the information-theoretic framework (arXiv:2501.17219).

## Overview
This repo provides a small pipeline to:
1. Build a biased vs unbiased toy dataset from MC ROOT files, per pT bin.
2. Learn per-jet unbiasing weights that match target moments of basis functions, with the basis (subjet radii, EEC term grid) configurable independently for each pT bin.
3. Validate the result with pT, EEC, and jet-substructure comparisons (jet mass, Soft-Drop R_g/k_T, N-subjettiness, broadening), labeled by pT bin.

PYTHIA only needs to generate jets at a single radius (default R=0.4);
subjet reclustering now happens entirely inside the unbiasing code
(`AnalysisCode/subjet_basis.h`), not at ntuple-production time.

## Basis functions
The basis is configurable and may mix two families in any combination
(`AnalysisCode/basis_functions.h`):

1. **Subjet-pT moments** — for one or more subjet radii R,

       g = Σ_subjets (pT_subjet / norm)^n

   one function per (R, n) row of the subjet terms CSV
   (`Input/subjet_basis.csv`: R = 0.10, 0.20 and n = 1, …, 12).
   The run scripts recluster the C/A subjets from the constituents with
   FastJet (`--subjet-source fastjet`, `AnalysisCode/subjet_basis.h`); stored
   `subjet_pt_R0pXX` branches are read only with `--subjet-source precomputed`
   or `auto` (see "Subjet reclustering" below).

2. **Energy correlators** (on by default; `--basis-eec off` to disable) —

       g = Σ_{i<k, ΔR<E} ΔR^{-A} [ln ΔR]^B z^m ,   z = pt_i pt_k / norm²

   `A`, `B`, `m`, and the angular cut `E` can all vary per term, and the
   full term grid can vary **per pT bin** — see "Per-bin configuration"
   below.

Change the compiled default basis by editing `BasisConfig` in
`basis_functions.h`, or override per-run via `--subjet-radii` /
`--subjet-R` / `--subjet-powers` / `--subjet-terms` / `--basis-eec` flags. **In normal use,
neither the compiled defaults nor these flags are what actually sets the
subjet terms or EEC term grid** — those come from each bin's config file
and CSV files (below); the flags are overrides on top of that. See
`AnalysisCode/BASIS.md` for the basis actually used and where each piece is
in the code.

`unbias_weights.cc` writes the per-jet basis values it fit into its output
(`tweights.g_basis`, `tbasis_target.g_basis`, labels in `meta.basis_labels`), so
the validation plots always match the fitted basis without re-deriving it.

## Per-bin configuration (subjet terms, EEC terms, bin center)

Every pT bin has its own small TEnv config file (default name
`unbiasing_config.env`), written once by `startBasis.C` at the point the
bin's pT window is defined, and read back by every downstream tool
(`basis_functions.h`'s `read_bin_center()` / `read_subjet_terms_csv()` /
`read_eec_terms_from_config()`). All three are **strict**: if the config
file or a required key is missing, the read aborts with a clear error
rather than silently falling back to some hard-coded number. There is no
hard-coded bin center, subjet radius, or EEC term grid anywhere in this
codebase outside these files.

The config file carries:
- `Unbiasing.BinCenter` — momentum-scale normalization (defaults to the
  midpoint of `[pTLow,pTHigh]`, or set explicitly via `startBasis.C`'s
  `binCenter` argument).
- `Unbiasing.PtLow` / `Unbiasing.PtHigh` — the bin's pT window.
- `Unbiasing.SubjetTermsFile` — path to this bin's subjet terms, a small CSV
  file with header `R,n` (subjet radius, pT power) and one term per row; the
  drivers use `Input/subjet_basis.csv`. Configs written by an older
  `startBasis.C` carry `Unbiasing.SubjetRadii` (a comma list of radii)
  instead, each radius paired with `--subjet-powers`.
- `Unbiasing.EECTermsFile` — path to this bin's EEC term grid, a small CSV
  file with header `A,B,m,E` and one term per row. If `startBasis.C` isn't
  given a path, it auto-generates one next to the config file from a
  compiled default grid, which can then be hand-edited for that bin. The
  drivers use `Input/eec_basis.csv`.

`--subjet-terms <csv>` replaces the config-file subjet terms; `--subjet-radii` /
`--subjet-R` / `--subjet-powers` rebuild them as radii × powers. There is no
CLI override for the EEC term grid — edit that bin's CSV file instead.

## Subjet reclustering

`AnalysisCode/subjet_basis.h` provides two interchangeable Cambridge/Aachen
reclustering engines, both consuming the same massless (pt,eta,phi)
constituents with E-scheme recombination, selected via `--subjet-source`:

- `recluster` — the original dependency-free homemade C/A loop.
- `fastjet` — the same algorithm and radius, clustered by the standalone
  FastJet library (`fastjet::ClusterSequence` + `fastjet::cambridge_algorithm`).

The two are kept side by side as a crosscheck of implementation. Because
`subjet_basis.h` now offers the FastJet engine, **any translation unit that
includes it requires linking against FastJet** — this is a hard dependency
going forward (see "Requirements" and the build commands below).

`--subjet-source` also accepts `precomputed` (read the stored
`subjet_pt_R0pXX` branches) and `auto` (use the stored branch when present,
otherwise recluster with the homemade engine).

## Jet-substructure crosschecks (plot_unbias_weights.cc)

Beyond the pT/EEC/basis-vector checks, `plot_unbias_weights.cc` also
validates closure on several substructure observables that are **not**
part of the fit basis (`AnalysisCode/basis_functions.h`) — exactly the
"test closure on other jet observables" crosscheck in
`AnalysisCode/todo.md`, mirroring the companion QCD-theory paper's
own thrust-vs-broadening/aplanarity crosscheck. All of them are computed
directly in `plot_unbias_weights.cc` from the same per-jet constituents
already used for the EEC plot, via the new header
`AnalysisCode/jet_observables.h`:

- **Jet mass** — read directly from a stored `mass` branch, never
  recomputed from constituents. `unbias_weights.cc` forwards its source
  tree's `eta`/`phi`/`mass` branches (when present, all-or-nothing) into
  its own `tweights` output as new `eta`/`phi`/`mass` branches (see that
  file's "Jet-level eta/phi/mass passthrough" note); on the target side,
  `plot_unbias_weights.cc` reads `mass`/`eta`/`phi` directly from
  `--target-input`'s own tree (already present when produced by
  `startBasis.C`). If either side is missing these branches, the
  corresponding crosscheck plot is skipped (reported on stdout), not
  silently filled with zeros.
- **Soft Drop groomed radius R_g and groomed-splitting k_T** — a
  hand-written recursive Soft Drop declustering (see
  `jet_observables.h::soft_drop()`), using only base FastJet
  (`fastjet::ClusterSequence`, Cambridge/Aachen), not fastjet-contrib.
  Grooming parameters: `--sd-zcut` (default 0.1), `--sd-beta` (default
  1.0). A jet that never satisfies the Soft Drop condition grooms away to
  a single particle and is excluded from these two histograms (counted
  and reported on stdout, not binned at R_g=0).
- **N-subjettiness tau_1/tau_2/tau_3 (+ tau_21, tau_32)** — one-pass
  winner-take-all k_T axes, the NORMALIZED measure (dimensionless;
  `--nsub-beta`, default 1.0; R0 = `--jet-R`). This genuinely needs
  fastjet-contrib's separate **Nsubjettiness** package (not part of base
  FastJet) — see "Requirements" below. Guarded behind the
  `JET_OBS_HAVE_NSUBJETTINESS` build macro: without it, these five plots
  are simply skipped (one note on stdout), everything else is unaffected.
- **Broadening / width** (generalised angularity λ_β^κ, β=1, κ=1 — the
  IRC-safe case, Eq. 5.11–5.13 of the attached jet-shapes reference) —
  `jet_observables.h::broadening()`, using the **stored** jet axis
  (`eta`/`phi`, same provenance as the stored mass above — never an axis
  re-derived from constituents) and the jet radius `--jet-R`.

`--jet-R` (default 0.4, matching the README's stated PYTHIA jet radius —
**not** hard-coded, pass `--jet-R` to override) sets the jet radius used
both for the broadening normalization (ΔR_i,jet / R) and as the Soft Drop
angular-exponent scale (R0) for R_g/k_T.

**Build note:** because `jet_observables.h`'s Soft Drop groomer uses
`fastjet::ClusterSequence`, `plot_unbias_weights.cc` now requires linking
FastJet too — unlike before, ROOT flags alone are no longer enough (see
"Requirements" and the build commands below).

## Requirements
- ROOT with C++17 support
- A standalone FastJet install (e.g. `fastjet-3.5.0`, built with
  `--enable-cgal=no` or similar at a non-system prefix), with its
  `fastjet-config` tool available. Required by both `unbias_weights.cc`
  (via `subjet_basis.h`) and `plot_unbias_weights.cc` (via
  `jet_observables.h`'s Soft Drop groomer).
- Optionally, fastjet-contrib's **Nsubjettiness** package (a separate
  install from base FastJet) if you want `plot_unbias_weights.cc`'s
  tau1/tau2/tau3/tau21/tau32 crosscheck plots — build with
  `-DJET_OBS_HAVE_NSUBJETTINESS` and link `-lNsubjettiness` (see
  `makefile`'s `NSUB_FLAGS`). Without it, those five plots are
  simply skipped.
- PYTHIA 8 (only to generate test input, see `SETUP.md`).
- For the notebooks: Python with `numpy`, `matplotlib`, `uproot`, `ipykernel`
  (see `SETUP.md`, "Notebooks", for registering the Jupyter kernel).
- A dataset of ROOT files with a tree like `tgenBefore` containing:
  - `nJets` (optional, for array-style trees)
  - `pt`, `eta`, `phi`, `mass`, `weight`
  - `const_pt`, `const_eta`, `const_phi` (constituent arrays)
  - `subjet_pt_R0pXX` (precomputed subjets; optional, reclustered if absent)

## Quick Start

See `SETUP.md` for installing the dependencies on a new machine. Set up the
environment once per shell, and run **everything from `AnalysisCode/`**
(file paths in the macros, config files and scripts are relative to it):

```bash
conda activate unbias                      # if ROOT comes from a conda env (or: conda activate /path/to/env)
export FJI=/path/to/fastjet-install        # FastJet install prefix (contains bin/fastjet-config)
export UNBIAS_INPUT_DIR=/path/to/MCOutput/ # directory with the input ROOT files
cd AnalysisCode
```

In a script or other non-interactive shell where `conda activate` doesn't
work, use `export PATH=/path/to/conda-env/bin:$PATH` instead; that is enough
to build and run the analysis.

All generated files go into `Output/` at the top of the repository (next to
`AnalysisCode/`, created automatically and git-ignored): ROOT, config and CSV
files in `Output/files/`, plots in `Output/plots/`. From `AnalysisCode/` these
are `../Output/files/` and `../Output/plots/`, as used in the commands below.

### 1) Build the toy biased/unbiased samples, per pT bin
`driveBins.C` drives `startBasis.C` once per pT bin,
each writing its own output ROOT file and its own config file (and, unless
pointed at an existing CSV, its own default EEC terms file). The checked-in
example sets up two bins (100–140 GeV and 140–180 GeV) sharing the same
subjet radii and the same example EEC term grid
(`eec_terms_example.csv`, which reproduces the original
compiled default grid exactly):

```bash
root -l -b -q driveBins.C
```

The input directory is taken from `$UNBIAS_INPUT_DIR`, or pass it directly:
`root -l -b -q 'driveBins.C("/path/to/MCOutput/")'`. Every `.root` file in
that directory is read, so keep unrelated ROOT files out of it. If the
directory is wrong or empty, the macro stops with an error (0 entries).

Edit `driveBins.C` to change the pT windows, bias
parameters, or to point a bin at its own subjet radii / EEC terms file once
you want the bins to diverge.

To build a single bin by hand instead (use your real input directory; a
wrong one gives 0 entries):

```bash
root -l -q 'startBasis.C("/path/to/MCOutput/", "../Output/files/startBasis_output.root", 100, 140, 8.0, 0.1, 12345, -1.0, "../Output/files/unbiasing_config.env", "0.10,0.20", "", "../Output/plots")'
```

(the last argument is the plot directory, default `.`).

Outputs, per bin (in `Output/files/`, the plot in `Output/plots/`):
- `startBasis_<bin>.root` with trees:
  - `tX`: unbiased X jets
  - `tY`: Y jets
  - `tYprime`: oversampled Y
  - `tRef`: reference (X + Y)
  - `tBiased`: biased sample (downsampled X + Y')
  - `tPP`: same content as `tRef`, kept for backward compatibility
  - `tWeights`: analytic class weights (`wX`, `wYprime`) for the toy test
  - every flat tree above carries scalar `eta`/`phi`/`mass` branches per
    jet (alongside `pt`/`weight`/`const_pt`/`const_eta`/`const_phi`/
    `subjet_pt_R0pXX`), which is what lets
    `plot_unbias_weights.cc`'s jet-mass and broadening crosschecks read
    the target sample's jet kinematics directly, with no changes needed
    here.
- `unbiasing_config_<bin>.env`: the shared TEnv config for this bin
  (`BinCenter`/`PtLow`/`PtHigh`/`SubjetTermsFile`/`EECTermsFile`)
- `jetPtShift_TChainReader_<date>.pdf`

### 2) Compute unbiasing weights, per pT bin
Build (requires linking against FastJet). The simplest way is `make`, which
finds `fastjet-config` via `$FJI` (or `PATH`, or `make FASTJET_CONFIG=...`)
and builds both `unbias_weights` and `plot_unbias_weights`:

```bash
make
```

or by hand (FastJet flags first, so they win over any other FastJet, e.g.
one inside a conda env):

```bash
c++ -std=c++17 -O2 unbias_weights.cc \
    $($FJI/bin/fastjet-config --cxxflags --libs) \
    -Wl,-rpath,$FJI/lib \
    $(root-config --cflags --libs) \
    -o unbias_weights
```

`runUnbiasing.sh` runs the binary once per pT bin. The `-Wl,-rpath` flag
(included in the `makefile`) bakes FastJet's `lib/` directory into the binary.
Without it, a FastJet install at a non-system prefix must be found through
`LD_LIBRARY_PATH` (`DYLD_LIBRARY_PATH` on macOS; `LD_LIBRARY_PATH` is ignored
there). Note that a second FastJet (e.g. inside a conda env) can then be
loaded by mistake, which segfaults on a version mismatch, hence the rpath.

```bash
./unbias_weights \
  --input ../Output/files/startBasis_100_140.root \
  --tree tBiased \
  --target-input ../Output/files/startBasis_100_140.root \
  --target-tree tRef \
  --config ../Output/files/unbiasing_config_100_140.env \
  --pt-min 100 --pt-max 140 \
  --subjet-source fastjet \
  --out ../Output/files/unbias_weights_100_140.root \
  --mode run
```

`--target-input` defaults to `--input`, so one file suffices. `--config`
must point at that bin's config file — it is what supplies the bin center,
subjet radii, and EEC term grid (see "Per-bin configuration" above); there
is no built-in fallback if it's missing.

Outputs (in `Output/files/`):
- `unbias_weights_<bin>.root` with tree `tweights` containing `w_unbias`, `w_base`,
  `w_total`, and `g_basis`; plus `meta` and `tbasis_target`. `tweights` also
  carries `eta`/`phi`/`mass` branches when the source tree had them (see
  "Jet-substructure crosschecks" above) -- all-or-nothing, source jets only.

### 3) Validate with plots, per pT bin
Build (already done by `make` above) and run (or use `runPlotUnbiasedWeights.sh`):

```bash
c++ -std=c++17 -O2 plot_unbias_weights.cc \
    $($FJI/bin/fastjet-config --cxxflags --libs) \
    -Wl,-rpath,$FJI/lib \
    $(root-config --cflags --libs) \
    -o plot_unbias_weights

./plot_unbias_weights \
  --input ../Output/files/unbias_weights_100_140.root \
  --target-input ../Output/files/startBasis_100_140.root \
  --target-tree tRef \
  --config ../Output/files/unbiasing_config_100_140.env \
  --pt-min 100 --pt-max 140 \
  --plot-dir ../Output/plots \
  --out ../Output/files/unbias_weights_plots_100_140.root
```

`--plot-dir` sets where the plot files are saved (created if missing; default `.`).

(`plot_unbias_weights.cc` doesn't recluster subjets -- it only reads
already-computed subjet-moment output -- but it DOES now need FastJet for
its own Soft Drop groomer, see "Jet-substructure crosschecks" above, so
unlike before it needs the FastJet link too.)

Outputs, every plot labeled on-canvas and in the file name with its pT bin
(e.g. "100 < p_T < 140 GeV", `_100_140` suffix), derived from `--pt-min`/
`--pt-max` so the label can never drift from the window actually plotted
(plots in `Output/plots/`, the ROOT file given by `--out` in `Output/files/`):
- `plot_unbias_pT_check_<bin>.pdf`
- `plot_unbias_weights_weights_<bin>.pdf`
- `plot_eec_compare_<bin>.pdf`
- `plot_jet_mass_<bin>.pdf` (skipped if `mass` is missing on either sample)
- `plot_rg_<bin>.pdf`, `plot_kt_<bin>.pdf` (Soft Drop)
- `plot_broadening_<bin>.pdf` (skipped if `eta`/`phi` is missing on either sample)
- `plot_tau1_<bin>.pdf`, `plot_tau2_<bin>.pdf`, `plot_tau3_<bin>.pdf`,
  `plot_tau21_<bin>.pdf`, `plot_tau32_<bin>.pdf` (only if built with
  `-DJET_OBS_HAVE_NSUBJETTINESS`)
- `plot_theta_basis_weighted_compare_<bin>.pdf`

Optional `--tag <name>` appends `_<name>` to every plot file name and to the
default `--out` name (e.g. `--tag lognormal` gives
`plot_eec_compare_100_140_lognormal.pdf`).

### Alternative: log-normal bias
Instead of the default power-law bias, `startBasis.C` can downsample X jets
with a log-normal keep probability in pT (`biasType=1`, see `AnalysisCode/BIAS.md`
for the formula and parameters). The full chain for it, both pT bins, with
every output tagged `_lognormal`:

```bash
./runLognormal.sh          # uses $UNBIAS_INPUT_DIR, or: ./runLognormal.sh /path/to/MCOutput/
```

`plot_pt_bias.ipynb` plots the biased vs unbiased pT spectra and the
expected ratio for both bias types.

## Files
- `PYTHIA/ppjets_root.cc`: generate pp jets at a single jet radius (default R=0.4), store constituents + (optionally) precomputed C/A subjets over R = 0.01…0.20
- `PYTHIA/ppjets_yoda.cc`: same generation with YODA histogram output
- `AnalysisCode/startBasis.C`: build one pT bin's biased/unbiased toy samples; writes that bin's TEnv config (bin center, pT window, subjet radii, EEC terms file path)
- `AnalysisCode/driveBins.C`: driver macro running `startBasis.C` once per pT bin (currently: 100–140 GeV, 140–180 GeV)
- `AnalysisCode/driveBinsLognormal.C`: same, with the log-normal X bias (per-bin `mu`, `sigma`); outputs tagged `_lognormal`
- `AnalysisCode/runLognormal.sh`: full log-normal chain (samples, unbiasing weights, plots) for both pT bins
- `AnalysisCode/BIAS.md`: how the power-law and log-normal pT biases are applied
- `AnalysisCode/plot_pt_bias.ipynb`: biased vs unbiased pT spectrum and expected ratio, for both bias types
- `AnalysisCode/BASIS.md`: the basis functions used in the fit, their cuts and normalisation, and where each is in the code
- `Input/eec_basis.csv`: EEC term grid used by the drivers (`A,B,m,E`)
- `Input/subjet_basis.csv`: subjet terms used by the drivers (`R,n`)
- `Input/eec_terms_example.csv`: example per-bin EEC term grid (reproduces the original compiled default grid)
- `AnalysisCode/basis_functions.h`: configurable basis framework (subjet moments + EEC), per-bin config-file readers (`read_bin_center`/`read_subjet_terms_csv`/`read_eec_terms_from_config`), EEC and subjet terms CSV readers/writers
- `AnalysisCode/subjet_basis.h`: subjet reclustering — two interchangeable C/A engines (homemade, standalone-FastJet); requires linking against FastJet
- `AnalysisCode/jet_observables.h`: jet-substructure **crosscheck-only** observables used by `plot_unbias_weights.cc` (never the fit) — Soft Drop R_g/k_T (base FastJet only), N-subjettiness (optional fastjet-contrib), and the broadening/generalised-angularity width
- `AnalysisCode/unbias_weights.cc`: learn unbiasing weights (Adam optimizer); also forwards jet-level `eta`/`phi`/`mass` into its output when the source tree has them
- `AnalysisCode/plot_unbias_weights.cc`: validate unbiasing with pT/EEC/basis/jet-substructure plots, labeled per pT bin
- `AnalysisCode/plot_loss_from_nohup.py`: plot loss vs iteration from logs
- `AnalysisCode/runUnbiasing.sh`: example unbiasing command, run once per pT bin
- `AnalysisCode/runPlotUnbiasedWeights.sh`: example plotting command, run once per pT bin
- `AnalysisCode/makefile`: build targets for `unbias_weights` and `plot_unbias_weights` (ROOT + FastJet, optional `NSUB_FLAGS` for Nsubjettiness)
- `AnalysisCode/todo.md`: running to-do list for this analysis chain

## Notes
- `--adam-lr auto` (default) computes a safe learning rate based on max |g|.
- `--subjet-R` (default 0.1) selects a single subjet radius; `--subjet-radii`
  takes a comma-separated list, each radius with `--subjet-powers`. If neither
  is passed, the subjet terms come from `--subjet-terms`, or else from
  `--config`'s `Unbiasing.SubjetTermsFile` (older configs: `Unbiasing.SubjetRadii`).
- `--subjet-source` (`auto` | `precomputed` | `recluster` | `fastjet`)
  chooses whether to read the stored subjet branches, recluster with the
  homemade C/A engine, or recluster with the standalone-FastJet engine.
- `--config <file>` (default `unbiasing_config.env`) selects the per-bin TEnv
  config file; it must carry `Unbiasing.BinCenter`, `Unbiasing.SubjetTermsFile`
  (or `Unbiasing.SubjetRadii`), and `Unbiasing.EECTermsFile`, or the run aborts.
- `--mode debug` prints per-iteration gradient and covariance diagnostics.
- For array-style trees, `nJets` + arrays are expected; for flat trees, `pt` is a scalar.
- `plot_unbias_weights.cc`'s jet-substructure crosscheck flags: `--jet-R`
  (default 0.4), `--sd-zcut`/`--sd-beta` (Soft Drop, default 0.1/1.0),
  `--nsub-beta` (N-subjettiness, default 1.0), plus purely-cosmetic binning
  flags `--mass-bins`/`--mass-max`, `--rg-bins`, `--kt-bins`/`--kt-max`,
  `--tau-bins`/`--tau-max`, `--broadening-bins`/`--broadening-max`.

## Citation