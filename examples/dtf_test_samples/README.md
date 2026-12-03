# Testing k4DTF on FCC-ee samples

This directory is for testing the decay-tree fitter on full FCC-ee events:
Pythia8 + EvtGen + Delphes (IDEA card) with EDM4hep output. It generates
signal samples, builds and fits candidates with FCCAnalyses, and checks the
results against MC truth. For what k4DTF is and how to build it, see the
[main README](../../README.md).

| Step | What | Tool |
|---|---|---|
| 1 | Generate signal samples | `generation/generate.sh` |
| 2 | Build candidates, match them to MC truth, fit them → one entry per event | `analysis/stage1_dtf_inputs.py` (FCCAnalyses) |
| 3 | Fit again stand-alone → one row per candidate with fitted and true values and pulls | `k4dtf-validate` |
| 4 | Check the pulls: core width, tails, χ² probability | `k4dtf_pulls.py` |

Step 3 needs only k4DTF and ROOT, so after a change to the fitter you rerun
steps 3 and 4 on the same stage-1 ntuple.

## Decay modes

Each mode includes its charge conjugate.

| Mode | Descriptor | Node labels (pre-order) | Tests |
|---|---|---|---|
| `Bd2DstPi` | `B0 -> (D*(2010)- -> (D~0 -> K+ pi-) pi-) pi+` | `B Dst D0 D0_K D0_pi Dst_pi B_pi` | three levels; D* resonance at the B vertex with a soft pion; displaced D0 |
| `Bu2D0K_D02KPi` | `B- -> (D0 -> K- pi+) K-` | `B D0 D0_K D0_pi B_K` | the simplest two-vertex chain |
| `Bu2D0K_D02KSPiPi` | `B- -> (D0 -> (KS0 -> pi+ pi-) pi+) K-` | `B D0 KS KS_pip KS_pim D0_pip D0_pim B_K` | as above, but with a long-lived KS |
| `Bu2D0Pi_D02KPiPi0` | `B- -> (D0 -> K- pi+ (pi0 -> gamma gamma)) pi-` | `B D0 D0_K D0_pi D0_pi0 pi0_g1 pi0_g2 B_pi` | as above, but with a neutral |
| `Bd2D0Pi0_D02KK` | `B0 -> (D~0 -> K- K+) (pi0 -> gamma gamma) ` | `B D0 D0_Km D0_Kp D0_pi0 pi0_g1 pi0_g2` | example where DTF necessary for B0 vertex |

Every event has one signal B; the other b hadron decays generically, so there
are also combinatorial background candidates. Each mode has two fits:
`DTF` (no constraints) and `DTFPV` (D0 mass, π0 mass if present, primary
vertex).

## Quick start

```bash
# Key4hep: the nightlies give Delphes photon clusters with position and errors
source /cvmfs/sw-nightlies.hsf.org/key4hep/setup.sh

# k4DTF, from the repository root
cmake -B build -DCMAKE_INSTALL_PREFIX=$PWD/install && cmake --build build -j8 && cmake --install build
k4_local_repo

# 1. 10k events, seed 1 -> samples/p8_ee_Zbb_ecm91_EvtGen_Bu2D0K_seed1.root
examples/dtf_test_samples/generation/generate.sh Bu2D0K 10000 1 samples

# 2. candidates, truth, fits (--signal-only: truth-matched candidates only, much faster)
fccanalysis run examples/dtf_test_samples/analysis/stage1_dtf_inputs.py -j 4 \
    -i samples/p8_ee_Zbb_ecm91_EvtGen_Bu2D0K_seed1.root \
    -o dtf_inputs_Bu2D0K.root -- --mode Bu2D0K --signal-only

# 3. stand-alone fits, without and with the PV constraint
k4dtf-validate --input dtf_inputs_Bu2D0K.root --output val_Bu2D0K_DTF.root \
    --descriptor "B- -> (D0 -> K- pi+) K-" --labels B,D0,KD0,piD0,KB
k4dtf-validate --input dtf_inputs_Bu2D0K.root --output val_Bu2D0K_DTFPV.root \
    --descriptor "B- -> (D0 -> K- pi+) K-" --labels B,D0,KD0,piD0,KB \
    --mass-constraint 421 --pv

# 4. pulls side by side
k4dtf_pulls.py val_Bu2D0K_DTF.root:DTF val_Bu2D0K_DTFPV.root:DTFPV --plots pulls_Bu2D0K.pdf
```

If your Pythia card is not the one in `generation/`, pass its luminous region
to step 2, e.g. `--beamspot 5.96 0.0238 397` for `Beams:sigmaVertex{X,Y,Z}`
= 5.96e-3, 23.8e-6, 0.397 mm (the values are in µm).

## What to check, and what to expect

Go from the inputs to the fit; each step relies on the previous one.

1. **Input pulls** (`<leaf>_pull{D0,Phi,Omega,Z0,TanLambda}`,
   `<photon>_pullE`): the measured tracks and clusters against MC truth,
   independent of the fit. They should be standard normal. If not, the
   inputs or the conventions are wrong, and nothing downstream can be right.
2. **Primary vertex** (`pv_pull_{x,y,z}`): the PV used in the constraint
   against the true PV. In Z → bb̄ events these are wider than 1, because
   displaced tracks from the other b hadron and from charm decays enter the PV
   fit. Rerun step 2 with `--pv truth` (PV from MC-truth prompt tracks only) to
   see this: then they are standard normal.
3. **χ² probability**: flat, with 1% below 0.01. A spike near 0 means
   inconsistent inputs.
4. **Fitted quantities** (`<node>_pullP`, `_pullVtx_{x,y,z}`, `_pullCtau`):
   - In `DTF` (no PV) the vertex and c·τ pulls should be standard normal.
   - In `DTFPV` the vertex and c·τ pulls inherit the PV's: wider than 1 with
     the reconstructed PV, standard normal with `--pv truth`.
   - Momentum pulls of composites have a negative tail from decays that
     radiated photons (PHOTOS): the truth matcher accepts them, but the fit
     cannot see the photon. Rerun step 2 with `--radiation` and compare with
     `k4dtf_pulls.py ... --split "radiatedE < 0.001"`.
   - With both `--pv truth` and no radiation, the fitted pulls are standard
     normal for the charged modes, and for `Bu2D0Pi_KPiPi0` with photons from
     the current IDEA card.

`k4dtf_pulls.py` flags the two kinds of problem separately: `core-wide`
(errors too small everywhere; the tails are as the core predicts) and
`tails>3` / `neg-tail` (a core of 1 with outliers).

For the expected resolutions and the best achievable precision, the toy
cross-check prints DTF against an independent global fit and the Cramér–Rao
bound: `./build/test/test_k4DTF "[crosscheck]"` (see the main README).

## Stage 1 (`analysis/stage1_dtf_inputs.py`)

Options go after `--`:

| Option | Default | Effect |
|---|---|---|
| `--mode` | `Bd2DstPi` | decay mode (table above) |
| `--signal-only` | off | build candidates only from particles of the signal decay (MC truth) and keep only fully matched candidates; much faster for high multiplicities, no background |
| `--pv candidate\|event\|truth` | `candidate` | PV for the constraint: refitted for each candidate without its tracks; one PV per event from all primary tracks; or (diagnostic) from tracks of MC particles made at the true PV |
| `--beamspot X Y Z` | `4.5 0.02 300` | luminous region [µm] for the PV fit; must match the Pythia card |
| `--radiation` | off | write the photons radiated in each decay (PHOTOS) |
| `--photon-errors file\|model` | `file` | photon errors from the file, or from the `CALORIMETER` model (only for files from older cards, see Photons) |
| `--max-candidates` | 10000 | per event |
| `--no-cc` | off | do not build the charge-conjugate mode |
| `--keep-empty` | off | keep events without candidates |

### Stage-1 ntuple (`events` tree)

One entry per event with at least one candidate. Per-candidate columns are
vectors of length `nCand`; `<L>` is a node label; `-999` marks missing values
and fits that did not converge.

**Event**

| Column | Type | Content |
|---|---|---|
| `nCand` | int | number of candidates (signal ones with `--signal-only`) |
| `Bz` | float | magnetic field [T] (`magFieldBz` from the file) |
| `PV_reco`, `PV_nTracks` | `VertexData`, int | primary-vertex fit of the event (`get_PrimaryTracks`, `VertexFitter_Tk`, beam-spot constraint) |
| `PV_truthReco` | `VertexData` | `--pv truth` only |
| `PV_true_{x,y,z}` | double | true primary vertex [mm] |

**Per candidate**

| Column | Type | Content |
|---|---|---|
| `cand_isCC`, `cand_isSignal`, `cand_nMatched` | int | charge-conjugate mode; every node matched; number of matched nodes |
| `cand_nLeavesInPV` | int | the candidate's tracks in `PV_reco` |
| `cand_PV`, `cand_PVnTracks` | `VertexData`, int | PV used in the constraint and its tracks (0: beam spot only) |
| `<L>_mc` | `MCParticleData` | matched MC particle (PDG 0 if unmatched) |
| `<leaf>_recoIdx`, `<leaf>_reco` | int, `ReconstructedParticleData` | the reconstructed particle, with the descriptor's mass hypothesis |
| `<leaf>_track`, `<leaf>_trueTrack` | `TrackState` | measured helix (fit input) and the exact helix of the MC particle |
| `<photon>_cluster` | `ClusterData` | cluster as given to the fit (position, energy, errors) |
| `<node>_M` | float | invariant mass before the fit [GeV] |
| `<node>_trueProdVtx_{x,y,z}`, `_trueDecayVtx_{x,y,z}`, `_trueCtau` | double | MC truth [mm] |
| `cand_radiatedE`, `<node>_nRadiated`, `<node>_radiatedE` | float, int, float | `--radiation` only [GeV] |
| `deltaM` | float | `Dst_M - D0_M` (`Bd2DstPi`) |

**Per candidate and fit** (`<fit>` = `DTF`, `DTFPV`)

| Column | Content |
|---|---|
| `<fit>_status`, `_chi2`, `_ndf`, `_nIter`, `_prob` | fit summary; status is the `k4DTF::ErrCode` bit pattern, 0 = success |
| `<fit>_<L>_M`, `_MErr`, `_p{x,y,z}` | fitted mass, its error, momentum |
| `<fit>_<node>_vtx_{x,y,z}`, `_vtxErr_{x,y,z}` | fitted decay vertex [mm] |
| `<fit>_<node>_ctau`, `_ctauErr`, `_L`, `_LErr` | c·τ and decay length [mm] (composites with a lifetime) |

## `k4dtf-validate`

```
k4dtf-validate --input FILE --descriptor DESC --labels L0,L1,... [--output FILE]
               [--mass-constraint PDG[,PDG...]] [--pv] [--signal-only] [--max-events N]
```

It fits every candidate of a stage-1 ntuple again with the stored tracks,
clusters and PV (`cand_PV`, or `PV_reco` for older ntuples), and writes one
row per candidate (`candidates` tree):

- fit summary (`status`, `chi2`, `ndf`, `prob`, `nIter`), `isSignal`,
  `nLeavesInPV`, `pvNTracks`;
- per node: true and fitted mass and momentum, `<L>_pullP`; for composites
  the decay vertex and c·τ with their pulls;
- `pv_pull_{x,y,z}`;
- per leaf, fit independent: `<leaf>_pull{D0,Phi,Omega,Z0,TanLambda}`, or
  `<photon>_pullE`;
- the `--radiation` columns, if present.

## `k4dtf_pulls.py`

```
k4dtf_pulls.py FILE[:LABEL] ... [--split EXPR] [--cut EXPR] [--select REGEX]
               [--plots FILE.pdf] [--csv FILE.csv]
```

For every pull column and data set (each file, and each `--split`
selection), it prints:

- the mean and RMS within ±5;
- an unbinned Gaussian fit to the core, |pull| < 2 (the truncation is in the
  likelihood, so a true width of 1 gives 1);
- the counts beyond 3 and 5, against a unit Gaussian and against the fitted
  core, split into negative and positive;
- flags: `core-wide`, `core-shift`, `tails>3`, `neg-tail`, ...

It also prints the χ² probability: fractions below 1% and 5%, and flatness.
The default selection is `isSignal == 1` and converged fits. Selections are
numpy expressions of the columns, e.g. `--split "(nLeavesInPV == 0) &
(radiatedE < 0.001)"`. It reads the file with uproot if available, else
PyROOT.

## Conventions and details

- **Units**: mm, GeV, T. Masses are those of EvtGen's `evt.pdl`
  (`k4DTF::ParticleTable`).
- **Track parameters** (`edm4hep::TrackState` from k4SimDelphes):
  (D0, φ, ω, Z0, tanλ) at reference point (0,0,0); φ is the momentum azimuth
  at the point of closest approach (PCA); sign(ω) = sign(q·Bz);
  pT = 0.2998e-3 · Bz / |ω|; PCA = (−D0 sin φ, D0 cos φ, Z0). Covariance:
  first 15 elements of `covMatrix`, lower triangle in that order.
- **Reconstructed particles** from Delphes have the pion mass, PDG ±211 and
  no 4-momentum covariance; the fit uses the descriptor's mass hypothesis and
  the track.
- **PID** is MC truth (perfect).
- **Truth matching**: a composite is matched if all its daughters are, they
  share one MC mother with the right PDG code, and that mother has no other
  daughters except photons. The true decay vertex is the production vertex of
  the daughters; for the head, the production vertex is taken before any B0
  oscillation.
- **Primary vertex**: by default refitted for each candidate from the event's
  PV tracks without the candidate's own (otherwise they are used twice); with
  fewer than two tracks left, the beam spot.
- **Photons** are the neutral reconstructed particles whose cluster is in
  `EFlowPhoton`. The fit needs the cluster position and the errors of position
  and energy.
  - **Key4hep nightlies (k4SimDelphes v00-09) with the IDEA card since
    FCC-config #414 (13 November 2026)**: the photon direction is smeared
    around the true impact point with the shower-barycentre resolution (about
    1 mrad at 1 GeV), and the cluster carries exactly those errors. Use them
    (the default).
  - **Older files**: clusters have only the energy (before k4SimDelphes
    v00-09), or Delphes places the photon uniformly within its 0.02 × 0.02
    tower, whose error relative to the true impact point is 0.02/√6, while
    Delphes reports 0.02/√12. Missing positions and errors are taken from
    `CALORIMETER` in the stage-1 script; `--photon-errors model` uses it
    instead of the file's errors.
  - `CALORIMETER` against `card_IDEA.tcl`: `towerSize` = `EtaPhiRes`,
    `smearTowerCenter` = `SmearTowerCenter`, `stochastic`/`constant`/`noise` =
    the terms of `ECalResolutionFormula` (0.03, 0.005, 0.002 GeV),
    `radius`/`halfLength` = ParticlePropagator `Radius`/`HalfLength` in mm.
  - The calorimeter's pointing measurement of the photon direction is not
    used.
  - Merged π0s (both photons in one tower) give no signal candidate.

## Caveats

- `DelphesPythia8EvtGen_EDM4HEP_k4Interface` seeds EvtGen with a fixed value,
  so jobs with different Pythia seeds can share EvtGen random sequences.
  Prefer one long job per mode.
- Delphes track parameters are the true helix smeared with its covariance,
  not the result of a track fit: the input pulls are Gaussian by
  construction, so these samples test the fitter, not the tracking.

## Adding a decay mode

1. Write an EvtGen user decay file with a signal alias (see `generation/*.dec`)
   and add a case to `generate.sh` (signal PDG and alias).
2. Add an entry to `MODES` in `analysis/stage1_dtf_inputs.py`: descriptor, one
   label per node in pre-order, mass windows, fit configurations.
3. Pass the same descriptor and labels to `k4dtf-validate`.
