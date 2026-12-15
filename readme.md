# ICRF TLE Propagation, Maneuver Detection & RPO Analysis Toolbox

A self-contained MATLAB toolbox for propagating Two-Line Element (TLE) sets directly in **ICRF (GCRF/J2000)**, detecting orbital maneuvers between TLE pairs using an uncertainty-aware **Control Distance Metric (Holzinger, Scheeres, and Alfriend, 2012)** with **$J_2$ dynamics and Constant-False-Alarm-Rate (CFAR) gating**, reconstructing continuous, kinematically consistent, maneuver-aware spacecraft states and position covariances from Space-Track GP CSV histories, transforming Target/Chaser trajectories into Target-centered **RIC (Hill/RSW)** relative coordinates, and running rapid Stage 2 **correlated Monte Carlo**, **symmetric 3D & GEO 2D Co-Orbital Persistence**, **clustered counterfactual shadowing**, **multi-archetype calibration**, and **one-click multi-pair batch analysis** (10--100+ satellite pairs) with automated Forward-vs.-Reversed reconciliation for Rendezvous and Proximity Operations (RPO) and space-policy analysis.

---

## Contents

1. AI Disclosure
2. User Guide
3. Full Technical Breakdown

---

## 1. Artificial Intelligence Disclosure

The generation of this codebase was supported by Artificial Intelligence (AI), specifically, by the "Gemini Neon" Large Language Model (LLM).

While all architecture and design decision were made by the author of this repository, AI was used as a support in quickly prototyping solutions and documenting the code (both in )

---

## 2. User Guide

This guide is designed for researchers, policy analysts, and operators who are **not** familiar with the codebase internals. It explains how to set up the toolbox, run analyses on satellite pairs using public Space-Track data, and interpret the resulting scores and output tables without modifying MATLAB functions.

### 2.1 Prerequisites & Quick Setup

1. **Software:** Install **MATLAB** with the **Aerospace Toolbox** (no Statistics and Machine Learning Toolbox is required).
2. **Download & Path:** Clone or download this repository into a local folder (e.g., `rpo_toolbox/`), open MATLAB, and set that folder as your Current Folder (all 13 `.m` files live in the root directory).
3. **Input Data (`data_csv/`):** Download historical General Perturbations (GP) / TLE CSV files for your satellites of interest from [Space-Track.org](https://www.space-track.org/) (`gp_history` class, `REF_FRAME == "TEME"`), and save one CSV per satellite inside `data_csv/`.
   * **Recommended date buffer:** Download TLE histories spanning at least **$\pm 15$ days** before and after your desired analysis window so boundary interpolation and pre-window maneuver clustering remain accurate.
   * **Memory tip for LEO:** LEO pairs run at a 1-minute sampling step (`dt_min = 1`). On a 16 GB RAM laptop, keep LEO analysis windows at **$\le 50$ days** (or reduce `n_mc` if analyzing longer spans). GEO pairs run at 15-minute cadence (`dt_min = 15`) and easily handle multi-month windows.

### 2.2 Option A — Running a Multi-Pair Batch (Recommended)

Use `run_batch_pairs.m` to reproduce the 20-pair benchmark or analyze your own list of satellite pairs in one click.

1. Open **`pairs_manifest.csv`** and list one row per Target/Chaser pair you want to analyze:
   * Set `case_tag` to a unique name (e.g., `athena_luch`). To verify symmetry and inspect directional attribution in both orientations, add a second row named `<case_tag>_reversed` with `target_csv` and `chaser_csv` swapped.
   * Set `dt_min` to **`15`** for GEO, **`5`** for MEO, or **`1`** for LEO.
   * Set `enabled` to `1` to run a row (or `0` to skip it without deleting it).
2. Open **`run_batch_pairs.m`** in MATLAB and press **`F5` (Run)**.
   * On the first run, the toolbox runs Stage 1 (orbital reconstruction) and saves a frozen `.mat` file for each pair inside `cache_stage1/`.
   * On subsequent runs, Stage 1 is skipped automatically (`sw.RUN_STAGE1 = false`), so re-scoring the entire batch takes only a fraction of the initial runtime.
3. Open the **`results/`** folder when finished:
   * **`results/batch_pair_evaluation.csv`** — *Start here.* One compact row per satellite pair combining Forward and Reversed runs, confirming `0.000` symmetry error and displaying core safety, persistence, and attribution summaries side by side.
   * **`results/batch_summary.csv`** — Full 60-column numeric table (one row per directed run), including 95% Monte Carlo confidence intervals and 54-configuration sensitivity bands.
   * **`results/batch_mc_formulas.csv`** — Long-format table of the 12 canonical single-formula observables and their 95% confidence intervals.
   * **`results/batch_full_results.mat`** — Complete lossless MATLAB archive containing per-episode maneuver audit tables (`audit_table`) and full sensitivity tables.

### 2.3 Option B — Exploring a Single Pair Interactively

Use `prototyping_loop.m` when you want to inspect one encounter closely or experiment with custom thresholds in milliseconds.

1. Open **`prototyping_loop.m`**.
2. In **Section 0**, set `active_case` to one of the built-in cases (e.g., `'athena_luch'`, `'mev1_intelsat901'`) or point to your own CSV files and date window.
3. Press **`F5` (Run)** once to reconstruct trajectories (Stage 1) and build the 1,000-run Monte Carlo cache in memory.
4. Read the formatted summary tables printed directly in MATLAB's Command Window (including the episode-by-episode maneuver `audit_table` and 3D/GEO 2D persistence summary).
5. To tweak scoring weights, thresholds, or 1-line formulas without waiting for Stage 1 again, edit **Section 4** and press **`Ctrl+Enter` (Run Section)**—updates complete in milliseconds.

### 2.4 How to Read and Understand the Results

The toolbox intentionally separates **physical collision risk**, **sustained co-orbital shadowing/persistence**, and **maneuver attribution** so analysts do not conflate flight safety with security posture. Read every pair in five steps:

#### Step 1 — Check Data Quality (`confirmed_pct`)
* `confirmed_pct` reports the percentage of the analysis window backed by confirmed trajectory segments (excluding non-intersecting maneuver gaps, such as continuous electric-propulsion transfers).
* High values (`~75%–100%`) mean nearly continuous tracking; lower values (e.g., `41.5%` on MEV-1's continuous Hall-effect orbit raising) indicate that transfer bridges were intentionally masked so synthetic interpolation cannot fabricate false close approaches.

#### Step 2 — Read Index 1: Space Safety Risk (Physical Collision Risk)
* **`min_range_km` & `[min_range_ci_lo, min_range_ci_hi]`:** Closest confirmed 3D separation and its 95% Monte Carlo confidence interval under public-TLE tracking error.
* **`min_d_mahal_sigma` & `time_inside_3sigma_hr`:** Minimum separation normalized by 3D tracking covariance. Values **$< 3.0\sigma$** indicate that the two spacecraft's positional uncertainty ellipsoids physically overlapped (a confirmed collision-envelope intrusion). `time_inside_R_safe_hr` tracks cumulative hours inside the regime safety buffer (`25 km` GEO / `5 km` LEO).
* **`peak_leaky_exposure_hr`:** A decaying-memory cumulative hazard score (48-hour decay) blending proximity, $3\sigma$ overlap, and rotating Hill-frame relative speed. Near `0 hr` means negligible collision hazard; values in the tens of hours indicate sustained close-range flight-safety exposure.
* **Important caveat on `peak_pc`:** Operational probability of collision (`peak_pc`) is **intentionally `NaN`** on TLE-only runs because public TLEs lack owner-operator covariance precision. It is populated only when Conjunction Data Messages (CDMs) are supplied. Do not treat the secondary geometric ceiling (`peak_pc_upper_bound`) as a real collision probability.

#### Step 3 — Read Index 2 (Layers 1 & 2): Symmetric Co-Orbital Persistence (`persist_P_sym`, `persist_tier`, `geo_slot_*`)
Start here to determine whether sustained proximity occurred. These scores are **100% symmetric** (`persist_sym_err == 0` regardless of which satellite is labeled Target or Chaser) and **duration-invariant** (evaluated over sliding 7-day windows in GEO and 1-day windows in LEO):

| Tier (`persist_tier` / `geo_slot_tier`) | Meaning in Plain Language | Typical `P_sym` Range | Operational Examples |
| :--- | :--- | :---: | :--- |
| **`T2_Slot_CoOrbital`** | Sustained presence inside the **inner operational slot** (`< 73.59 km` GEO / `< 5 km` LEO for $\ge 50\%$ of a rolling window) | `~0.70 – 1.00` | Close shadowing, inner-slot intrusion, cooperative servicing (`MEV-1`/`MEV-2`), formation flying (`TerraSAR-X`/`TanDEM-X`), docking (`SJ-21`/`SJ-25`) |
| **`T1_Prox_CoOrbital`** | Sustained presence in the **outer neighborhood** (`< 250 km` GEO / `< 25 km` LEO) without entering the inner slot for $\ge 50\%$ of a window | `~0.43 – 0.47` | Stand-off shadowing (`Athena-Fidus`/`Luch`) or benign adjacent-slot GEO neighbors (`Athena-Fidus`/`PakSat-1R`) |
| **`T0_Transient`** | Less than $50\%$ rolling proximity dwell | `~0.00 – 0.20` | Unrelated orbits, rapid drift-past flybys (`Shijian-17`), brief LEO crossings |
| **`PLANE_MISMATCH`** *(GEO 2D only)* | Longitudinal overlap exceeded $50\%$, but mutual orbital-plane angle `mutual_plane_deg` $> 5.0^\circ$ | — | Defunct high-inclination GEO crossers rejected as non-co-orbital |
| **`INSUFFICIENT_SPAN`** | Analysis window is shorter than one rolling window (`7 d` GEO / `1 d` LEO) while $\ge 50\%$ in proximity | — | Extend the window before drawing persistence conclusions |

* **When to check `geo_slot_P_sym` (GEO pairs only):** If a GEO target is inclined (check `mutual_plane_deg` $> 0.5^\circ$), daily North–South motion can pull 3D `persist_P_sym` down to `T0_Transient` even when an equatorial inspector parks at the exact same longitude. In that case, `geo_slot_P_sym` and `geo_slot_tier` capture the sustained longitude co-habitation (up to $5.0^\circ$ mutual plane angle).

#### Step 4 — Read Index 2 (Layer 3): Operational-Decision Attribution & Know Its Regime Rules
Counterfactual maneuver attribution (`n_hostile`, `hostile_share_nearby`, `flag_active_maintenance`, and the 54-configuration sensitivity bands `sens_hostile_*`) asks *which* satellite actively burned fuel to establish or sustain proximity:
* **In LEO:** Use Forward vs. Reversed comparison as a **high-precision attribution supplement** to `persist_P_sym`. A high `hostile_share_nearby` and `flag_active_maintenance = true` in one direction paired with `0.0%` / `false` in the reversed direction (e.g., `Cosmos 2612` vs. `ICEYE-X36`) cleanly identifies the active chaser. However, `0` detected burns does **not** rule out shadowing if `persist_P_sym` is `T2`—co-launched or low-thrust LEO satellites can maneuver below public-TLE detection floors.
* **In GEO:** Treat directional counterfactual columns as **diagnostic only—do not use them for actor attribution.** Earth's triaxial $J_{22}$ gravity gradient causes routine East–West Station-Keeping (EWSK) on a benign downwind neighbor to look like `SUSTAINMENT` toward its upwind neighbor. In GEO, rely on symmetric `persist_P_sym` / `geo_slot_P_sym` paired with **Index 3 (Transparency)** criteria.

#### Step 5 — Always Pair Physical Scores with Index 3 (Transparency)
A `T2_Slot_CoOrbital` score ($P_{\text{sym}} \approx 0.98\text{--}1.00$) and high Space Safety Risk exposure occur identically for **authorized commercial servicing (`MEV-1`, `MEV-2`)**, **cooperative science formations (`TerraSAR-X`/`TanDEM-X`)**, and **covert military inspectors (`Cosmos 2612`)**. Always interpret physical scores alongside operational and evidential transparency (UN/ITU filings, advance notice, documented operator consent, and SSA reproducibility—detailed in Section 3).

---

## 3. Policy Context & Implications

### Research Context & Three-Index Framework

This repository provides the open-source, deterministic MATLAB prototype developed for:

> **Matthieu Charnay**, *"Characterizing Rendezvous and Proximity Operations: Review of current norms, developments, and challenges; proposal for a new non-machine-learning-based quantitative characterization method"*, Georgia Institute of Technology — **INTA 8803: Space Policy** (December 15, 2026; professor: Dr. Thomas González Roberts). Building on the non-ML verification approach of Georgia Tech's **Engineering Space Policy Laboratory (ESPL)**.

#### Design Principles
To produce an internationally auditable verification baseline suitable for multilateral diplomacy (e.g., UN OEWG on PAROS, UN COPUOS), Space Domain Awareness (SDA) operators, and civil regulators (licensing bodies, CONFERS, ISO), the toolbox enforces five core design principles:
1. **Deterministic & Non-ML:** Every formula, physical threshold, and weight is explicit and human-auditable—avoiding the black-box verification barrier of machine-learning classifiers and the subjectivity of purely qualitative assessments.
2. **Public Data Only:** Operates exclusively on publicly downloadable Space-Track General Perturbations (GP) / TLE histories.
3. **Duration-Invariant:** Primary rolling persistence metrics and normalized activity rates cannot be gamed by padding or truncating the analysis window.
4. **Target/Chaser-Symmetric:** Core persistence and safety metrics are strictly invariant to which satellite is labeled "Target" versus "Chaser" (`persist_sym_err == 0`).
5. **Uncertainty-Aware:** Propagates regime-calibrated public-TLE covariances through a 1,000-run temporally correlated Monte Carlo ensemble to report empirical 95% confidence intervals alongside every deterministic score.

#### Modular Three-Index Architecture (Paper vs. Code Terminology)
| Index | Paper Name | Codebase Module / Field | Status | Role |
| :--- | :--- | :--- | :--- | :--- |
| **Index 1** | **Space Safety Risk** | `score_rpo_prototype.m` (`scores.safety` — *Dangerousness*) | **Prototyped & Validated** | Quantifies acute and cumulative physical collision risk (`min_d_mahal_sigma`, dwell $< 3\sigma$ and $< R_{\text{safe}}$, `peak_leaky_exposure_hr`, CDM-only `peak_pc`). |
| **Index 2** | **Shadowing & Co-Orbital Persistence** | `score_coorbital_persistence.m` (Layers 1–2) & `score_rpo_prototype.m` (`scores.shadowing` — Layer 3 / *Hostility*) | **Prototyped & Validated** *(core contribution)* | Separates transient encounters (`T0`) from outer-neighborhood stand-off (`T1`) and inner-slot co-habitation/docking (`T2`) via symmetric 3D persistence, a GEO 2D radial-longitudinal companion channel, and directional counterfactual attribution. |
| **Index 3** | **Transparency** *(also referred to as **Opacity** in early prototyping)* | Conceptual framework (planned `score_transparency_prototype.m` / `score_opacity_prototype.m`) | **Conceptual Framework Defined** | Evaluates 6 measurable operational and evidential transparency criteria (UN Registry/ITU slot alignment, advance notice, consent, SSA source disclosure, epoch-level data sharing, independent reproducibility) to distinguish cooperative servicing/formations from covert RPOs. |

---

### Three-Layer, Regime-Routed Index 2 Framing (Persistence + Attribution)

Index 2 (Shadowing & Co-Orbital Persistence) combines three complementary Stage 2 layers computed uniformly on every pair:

* **Layer 1 — Universal Symmetric 3D Co-Orbital Persistence (`score_coorbital_persistence.m` — primary Index 2 detector across all regimes):** A fully symmetric, strictly duration-invariant kinematic score $P_{\text{sym}} \in [0, 1]$ (with 95% MC CIs and discrete tiers `T2_Slot_CoOrbital`, `T1_Prox_CoOrbital`, `T0_Transient`, `INSUFFICIENT_SPAN`) measuring sustained 3D co-orbital formation with **zero $J_{22}$ directional bias**.
* **Layer 2 — GEO-Specific 2D Radial-Longitudinal Slot Persistence (`score_coorbital_persistence.m` $\to$ `out.geo_slot`):** A symmetric GEO-only companion channel (plane-gated at $\theta_{\text{plane}} \le 5.0^\circ$) that detects equatorial inspectors parked at the longitude of inclined GEO targets (where daily North–South excursions exceed 3D thresholds while longitude co-location remains sustained).
* **Layer 3 — Non-Symmetric 3D Operational-Decision Attribution (`score_rpo_prototype.m` — Regime-Routed):**
  * **LEO:** `score_rpo_prototype.m` (Counterfactual Shadowing) provides unbiased, high-precision kinematic actor attribution of which satellite actively burned propellant to establish and maintain proximity, supplementing Layer 1 (which remains the primary detector because low-thrust LEO adjustments can fall below public-TLE detection floors).
  * **GEO:** Because Earth's triaxial $J_{22}$ gravity gradient aliases routine parked-phase East–West Station-Keeping (EWSK) into opposite downwind (`SUSTAINMENT`) and upwind (`DEPARTURE`) labels, GEO actor attribution is deferred to the **Transparency / Opacity Index** (ITU orbital slot filing, UN registration, public mission disclosure, CONFERS/operator consent), with GEO counterfactual metrics retained strictly as auditable diagnostics.

---

### Operational & Space-Policy Considerations

#### 1. GEO $J_{22}$ EWSK Directional Aliasing & Why GEO Uses Symmetric Persistence
In GEO, Earth's triaxial $J_{22}$ gravity gradient accelerates every satellite in a given longitude quadrant in the same fixed direction (eastward between $\sim 11.5^\circ\text{ W}$ and $\sim 75^\circ\text{ E}$; westward between $\sim 105^\circ\text{ W}$ and $\sim 11.5^\circ\text{ W}$). Because SDP4 accurately models $J_{22}$, routine bi-weekly East–West Station-Keeping (EWSK) burns always push in the opposite direction. Against a 5-day ballistic no-burn counterfactual, whichever commercial neighbor sits **downwind** consistently bends toward its **upwind** neighbor (`SUSTAINMENT`), while the upwind neighbor's identical EWSK bends away (`DEPARTURE`).
* **Empirical demonstration:** On `athena_paksat_reversed` (benign PakSat-1R downwind of Athena-Fidus at $38^\circ\text{ E}$), PakSat-1R logs `6` hostile episodes (`40.0%` share, `0` departures, robustly across the 54-config sweep), while the exact same PakSat-1R trajectory logs `0` hostile episodes (`8` departures) when placed upwind of Luch in `paksat_luch_reversed`.
* **Architectural solution:** In GEO, `score_coorbital_persistence.m` measures proximity symmetrically (`persist_sym_err == 0`, `geo_slot_sym_err == 0`), cleanly separating `T0_Transient` (`0.000–0.084`), `T1_Prox_CoOrbital` (`0.431–0.460`), and `T2_Slot_CoOrbital` (`0.698–0.847`), leaving authorization and actor attribution to the **Transparency / Opacity Index**. In **LEO**, where no synchronous $J_{22}$ EWSK exists, directional counterfactuals remain unbiased.

#### 2. Space-Track Multi-Day TLE Smearing & Verified Multi-Regime Benchmarks
In GEO, Space-Track fits daily TLEs across multi-day optical arcs, smearing single burns across 2–3 consecutive TLE intervals. `cluster_maneuver_episodes.m` collapses raw triggers prior to clipping so counterfactuals run end-to-end across clean pre/post TLEs.
* **GEO Stand-Off Benchmark (`athena_luch`, Oct 2017–Jan 2018, 82.4 confirmed days):** Low Space Safety Risk (`min_range = 135.57 km [128.22, 139.33]`, `min_d_mahal = 14.38` $\sigma$, `0 hr` $< 3\sigma$ and $< R_{\text{safe}}$, `peak_leaky_exposure = 0.12 hr`, `peak_pc_upper_bound = 8.01e-9`) alongside **`T1_Prox_CoOrbital` Persistence** (`P_sym = 0.431 [0.430, 0.432]`, `94.8%` dwell `< 250 km`, `78.4` orbits, softened harmonic distance `205.87 km`) and diagnostic counterfactual activity (`9` hostile episodes, `3.28 / 30d` across sensitivity band `[3.28, 3.64]`, `52.9%` nearby share; coincidence baseline `p_coinc = 0.229`, `E[React] = 2.06` vs. `3` observed, `p = 0.341`).
* **GEO Inner-Slot Benchmarks (`paksat_luch`, `intelsat36_luch`):** Moderate-to-High Space Safety Risk (`8.42 km` / $7.76\sigma$ / `14.75 hr` exposure and `3.59 km` / $2.36\sigma$ / `18.01 hr` exposure) paired with **`T2_Slot_CoOrbital` Persistence** (`P_sym = 0.833 [0.804, 0.851]` and `0.847 [0.843, 0.849]`).
* **Inclined-GEO Co-Habitation Benchmarks (`intelsat7_luch`, `intelsat901_intelsat7`):** While 3D `P_sym` drops `intelsat7_luch` into `T0_Transient` due to Intelsat 7's daily North–South swing, the plane-gated GEO 2D companion channel (`out.geo_slot`) cleanly elevates `intelsat7_luch` to **`T2_Slot_CoOrbital`** and places benign inclined neighbor `intelsat901_intelsat7` in **`T1_Prox_CoOrbital`**, while rejecting all four `skynet5a_sj17_*` drift-past flybys in `T0_Transient`.
* **LEO Stalking & Control Benchmarks (`iceyex36_cosmos2612`, `terrasarx_tandemx`, `landsat8_pleiades1b`):** On `iceyex36_cosmos2612` (1-min cadence, 46.8 confirmed days), the pipeline detects Extreme Space Safety Risk (`min_range = 45.7 m [25 m, 517 m]`, `min_d_mahal = 0.08` $\sigma$, `45.0 hr` $< 3\sigma$, `44.6 hr` $< R_{\text{safe}}$, `peak_leaky_exposure = 27.56 hr`), **`T2_Slot_CoOrbital` Persistence** (`P_sym = 0.974 [0.848, 0.980]`, `24.0 / 24 hr` peak rolling dwell, `34.9` orbits, softened harmonic distance `2.72 km`), and clean directional LEO counterfactual attribution (`66.7%` nearby hostile share, flags `1/1/0` forward vs. `0.0%`, `1/0/0` reversed—invariant across all 54 sensitivity configurations). Benign formation flying (`terrasarx_tandemx`) and negative controls (`astrosat_metopc`, `landsat8_pleiades1b`) trigger zero false attribution alarms in either orientation.

#### 3. Known Physical Scope Boundaries, Kinematic Limits & Cadence / Memory Discipline
* **Kinematic Indistinguishability of Cooperative vs. Covert RPOs:** Authorized commercial servicing (`MEV-1`/`Intelsat-901`, `MEV-2`/`Intelsat 10-02`) and scientific formations (`TerraSAR-X`/`TanDEM-X`) rank alongside covert RPOs (`SJ-21`/`SJ-25`, `Cosmos 2612`/`ICEYE-X36`) in `T2_Slot_CoOrbital`, and benign adjacent GEO neighbors (`Athena-Fidus`/`PakSat-1R`) score alongside stand-off shadowing (`Athena-Fidus`/`Luch`) in `T1_Prox_CoOrbital`. Orbital kinematics alone cannot establish intent or consent—empirically validating the necessity of **Index 3 (Transparency)**.
* **Brief drift-past flybys ($< 50\%$ of `W_roll`):** By design, `score_coorbital_persistence.m` and `flag_sustained_presence` target *sustained co-orbital shadowing* and classify brief passes (e.g., the four `skynet5a_sj17_*` approaches, `landsat8_pleiades1b`) as `T0_Transient`. Characterizing momentary flyby inspections requires a dedicated companion metric.
* **Inclined GEO targets under 3D Euclidean range (resolved via `out.geo_slot`):** Because 3D `P_sym` includes cross-track separation $\Delta C$, an equatorial GEO inspector parked at the exact longitude of an inclined GEO target ($i > 0.48^\circ$ for `R_prox = 250 km`, $i > 0.14^\circ$ for `R_slot = 73.6 km`—such as `intelsat7_luch` at $i = 1.90^\circ$, $\pm 1{,}398\text{ km}$ daily North–South swing) cannot reach `50%` 3D dwell and scores `T0_Transient` in 3D despite recurring twice-daily nodal passes. In `score_coorbital_persistence.m`, this is resolved by the plane-gated GEO 2D radial-longitudinal companion channel (`out.geo_slot`, $\theta_{\text{plane}} \le 5.0^\circ$), which recovers sustained longitude co-habitation while rejecting steeper cross-plane encounters as `PLANE_MISMATCH`.
* **Public-TLE LEO attribution recall floor:** While LEO counterfactual attribution achieves zero false positives on controls, low-thrust or co-planar proximity adjustments can fall below public-TLE sensitivity (e.g., `Cosmos 2519`/`2521` registers only one detected sustaining episode; co-launched `Cosmos 2581`/`2582` registers zero sustaining burns despite sustained `T2` proximity). Symmetric co-orbital persistence therefore remains the primary detector in both GEO and LEO, with LEO counterfactual attribution serving as a high-precision supplement.
* **Continuous low-thrust electric propulsion:** Stage 1 orbit-intersection gating assumes impulsive burns. On continuous Hall-effect orbit raising (e.g., `MEV-1`/`Intelsat-901`), a larger fraction of transfer epochs is flagged as `unobserved_transfer` compared to impulsive chemical missions (`MEV-2`/`Intelsat 10-02`). While this lowers confirmed coverage, the masking guardrail works as intended by preventing interpolation artifacts from corrupting Stage 2 scores.
* **Public-catalog asymmetry:** National space-object catalogs omit selected military assets (e.g., U.S. GSSAP TLEs are absent from Space-Track's public catalog). Equitable multilateral verification therefore requires combining public catalogs with federated or commercial SSA under the evidential transparency criteria below.
* **Sub-$\sigma$ LEO Rician bias:** Softening `1/r` kernels with $\sqrt{r^2 + \sigma_{\text{soft}}^2}$ removes the $r \to 0$ singularity and substantially mitigates 3D non-central $\chi$ (Rician) inflation below the TLE noise floor (bringing all `iceyex36_cosmos2612` deterministic metrics cleanly inside their 95% MC CIs), though strict mathematical Rician upward bias remains whenever $\Delta r \ll \sigma$.
* **LEO cadence & RAM scaling:** Always use **`dt_min = 1`** for LEO (15-minute cadence aliased `landsat8_pleiades1b`'s `11.13 km` 2-minute pass to `40.94 km`). Because a 58-day 1-minute grid holds `83,521` epochs (~3.7 GB RAM per pair for 6 `double` MC arrays) and unchunked 1,000-run MC arrays can exceed 16 GB consumer laptop memory above ~50 days, cap 1-minute LEO windows at $\le 50\text{ days}$ on 16 GB machines (or reduce `n_mc` for longer spans). Fixed 1-minute sampling is designed for co-orbital/slow-drift RPOs (`< 1 km/s`), not `10–14 km/s` cross-plane conjunction screening.

### Policy Implications by Stakeholder Group

Empirical validation across the 20-pair benchmark yields direct policy takeaways for the three primary decisionmaker communities addressed in the accompanying paper—as well as broader terrestrial sectors reliant on space infrastructure:

* **Multilateral Diplomats (UN OEWG on PAROS & UN COPUOS):** Anchoring deterministic `T0`/`T1`/`T2` persistence tiers in existing physical and regulatory benchmarks (such as ITU $\pm 0.1^\circ$ GEO slots and $3\sigma$ positional uncertainty overlap) avoids unilateral "keep-out zones" inconsistent with Article II of the 1967 Outer Space Treaty, while supplying an objective, auditable baseline to trigger Article IX consultations or verify emerging consent-based commitments (such as peacetime prior-consent requirements for physical docking). Pairing kinematic indices with evidential transparency further incentivizes states to substantiate diplomatic claims with reproducible SSA data.
* **Defense & Space Domain Awareness (SDA) Operators:** Decoupling Space Safety Risk from Shadowing/Co-Orbital Persistence and Transparency helps operators separate acute kinetic collision hazards from stand-off intelligence postures, reducing the risk of miscalculation and unintended escalation. Public-catalog omissions (e.g., U.S. GSSAP) and public-TLE LEO maneuver-detection floors also demonstrate why independent, multi-source commercial or federated SSA is necessary for a shared factual baseline.
* **Civil Regulators & Commercial Industry (Licensing Bodies, CONFERS, ISO):** Because legitimate commercial on-orbit servicing (`MEV-1`, `MEV-2`) and scientific formation flying (`TerraSAR-X`/`TanDEM-X`) score identically to covert military RPOs on physical indicators, regulators and standards bodies have a clear quantitative justification to codify high operational and evidential transparency—advance notice, updated UN/ITU filings, documented operator consent, and shared ephemerides—as licensing safe harbors protecting commercial operations from mischaracterization.
* **Non-Space Critical Infrastructure & Regulators:** Modern telecommunications, timing/navigation, aviation, maritime navigation, and emergency-response services depend directly on uninterrupted GEO and LEO satellite operations; mitigating escalatory RPO ambiguity therefore concerns a wide array of institutions far beyond space-specific agencies.

### Conceptual Transparency Framework (Index 3) & Future Roadmap

To complete the three-index RPO characterization system and resolve the kinematic indistinguishability of legitimate servicing/adjacent-slot operations versus covert RPOs, the accompanying paper outlines a six-criterion **Transparency Indicator** intended for future implementation as a standalone Stage 2 module (following Section 12's `score_my_index.m` template):

| Category | Measurable Criterion | Auditable Check | High Transparency | Low Transparency |
| :--- | :--- | :--- | :--- | :--- |
| **A. Operational Transparency** *(Conduct & Coordination)* | **1. Registry & Slot Alignment** | 1975 Registration Convention filing & ITU GEO slot match (e.g., ITU-CAM) | Timely registration with accurate parameters & authorized GEO slot | Unregistered, severely delayed, or unfiled loitering inside another state's $\pm 0.1^\circ$ slot |
| | **2. Pre-Operation Notification** | Advance public or bilateral notice of RPO window, trajectory, & purpose | Clear advance notice prior to proximity maneuvers | Zero pre- or post-operation notice or mission explanation |
| | **3. Documented Operator Consent** | Bilateral coordination, commercial OOS contract, or CONFERS alignment | Explicit consent from the approached operator (especially for docking) | Unsolicited approach or physical contact without consent |
| **B. Evidential Transparency** *(Verification & Reproducibility)* | **4. SSA Source Identification** | Whether states making or refuting claims name their SSA source/sensor | Explicit identification of public, commercial, or national SSA provider | Unsourced diplomatic claims or flat denials without technical basis |
| | **5. Epoch-Level Data Provision** | Provision of epoch-matched ephemerides, TLEs, or CDMs for the encounter | Shared orbital data/CDMs covering the exact maneuver and dwell window | No supporting orbital parameters released |
| | **6. Independent Reproducibility** | Whether third-party analysts can corroborate distance, dwell, & maneuvers | Independently reproducible via public or shared SSA catalogs | Unreproducible (e.g., catalog-excluded objects or shadow-phase maneuvers) |

*(Includes structured legal/operational bypass provisions—such as exempting authorized adjacent-slot GEO neighbors from advance bilateral notice and permitting bilateral a posteriori certification for non-public coordination.)*

#### Planned Extensions
1. **Prototype Index 3 (`score_transparency_prototype.m`):** Score the six transparency criteria against UN Registry records, ITU GEO filings, CONFERS disclosures, and state SSA releases across the 20-pair benchmark.
2. **Commercial & Federated SSA Integration:** Ingest commercial SSA tracks and owner-operator ephemerides/CDMs to populate operational `peak_pc`, close public-catalog asymmetries, and lower LEO maneuver-detection floors.
3. **Continuous Low-Thrust & Brief-Flyby Extensions:** Extend Stage 1 orbital reconstruction beyond impulsive orbit-intersection gating to handle continuous electric propulsion (e.g., MEV-1) and add a dedicated companion metric for rapid drift-past flyby inspections.

---

## 4. Full Technical Breakdown

### Architecture & Stage Boundary

The codebase enforces a strict separation between **frozen orbital physics (Stage 1)** and **rapid policy & metric prototyping (Stage 2)**:

* **Stage 1 (Frozen Physics Cache — `obs`):** Produces threshold-free, kinematically consistent Target/Chaser trajectories, propagated $3 \times 3 \times N$ relative position covariances (`obs.rel.P_rel_ric`), Hill-frame relative velocities (`obs.rel.rel_speed_ric`), transfer-bridge masks (`obs.confirmed_mask`, `obs.s_tgt.unobserved_transfer`), full unclipped CDM trigger arrays (`obs.s_tgt.cdm`, `obs.s_chs.cdm`), and deduplicated TLE tables (`obs.tgt_tle_tbl`, `obs.chs_tle_tbl`). Run **once** per pair and save to disk (`.mat`).
* **Stage 2 (Policy, Uncertainty & Scoring — `< 20 ms` Single-Pair Iteration & One-Click Batch):** Consumes `obs` directly in RAM without re-running Stage 1. Handles multi-day TLE maneuver episode clustering, counterfactual orbit propagation (cached in RAM), live anisotropic CW noise floors, correlated Monte Carlo 95% confidence intervals, discrete threshold-sensitivity sweeps, the standalone symmetric **Co-Orbital Persistence Index** (`score_coorbital_persistence.m`, covering both universal 3D and GEO 2D radial-longitudinal channels), 4-archetype calibration comparisons, and manifest-driven batch runs across 10–100+ pairs via `run_batch_pairs.m`.

Keeping Stage 1 frozen guarantees identical underlying astrodynamics across every policy experiment, threshold sweep, negative-control test, and multi-pair batch re-run.

### Requirements & Setup

* **MATLAB** (base MATLAB + **Aerospace Toolbox**: `tleread`, `propagateOrbit`, `ijk2keplerian`).
* **No Statistics and Machine Learning Toolbox required:** Satterthwaite–Welch CFAR quantiles (`gammaincinv`), exact binomial coincidence tail p-values (`betainc`), and empirical Monte Carlo percentiles all run in base MATLAB.
* Keep all 13 toolbox `.m` files in the same root folder (or on your MATLAB path):
  * **Stage 1 — Core Propagation, Maneuver Detection & Data Generation (Frozen)**
    * `propagate_tle_teme.m` — Vectorized single- or multi-TLE SGP4/SDP4 propagator outputting ICRF Cartesian vectors *(filename preserved for backward compatibility)*.
    * `detect_maneuver_tle_pair.m` — Standalone pairwise maneuver detector (72-state $J_2$ STM + Lyapunov Gramian, correlated covariance, CFAR gating) and intersection-gated burn-epoch isolator.
    * `get_expected_orbital_state.m` — Single-pass vectorized CSV state & covariance estimator with deduplication, per-interval maneuver gating, $C^1$ cosine/MEE blending with kinematic velocity consistency, and non-intersecting transfer flagging.
    * `teme_to_ric.m` — Target-centered rectilinear (Hill/CW) and curvilinear RIC converter with optional $J_2$ nodal-precession rate, unwrapped phase angles, and propagated relative covariances.
    * `extract_rpo_observables.m` — Stage 1 pure data-generation driver producing synchronized Target/Chaser datasets, RIC observables, and deduplicated TLE tables in a single pass.
  * **Stage 2 — Shared Defaults, Clustering, Uncertainty, Prototyping & Batch Execution**
    * `get_regime_defaults.m` — Single shared Stage 2 source of truth for GEO/MEO/LEO physical zones (including fixed nominal GEO `R_slot_m = 73.59 km` and `geo_slot_max_plane_deg = 5.0 deg`), TLE noise sigmas, `1/r` softening floors (`sigma_soft_km`), rolling persistence fractions, policy flag gates, clustering gaps, reaction windows, and sensitivity-sweep grids.
    * `cluster_maneuver_episodes.m` — Collapses multi-day smeared Space-Track CDM triggers into distinct physical maneuver episodes *before* analysis-window clipping, and computes $J_2$-invariant 1-orbit periodic mean $\Delta a_{\text{net}}$.
    * `generate_rpo_mc_ensemble.m` — Builds a reusable `(n_mc x N)` correlated Monte Carlo ensemble (`mc`) plus matching deterministic struct (`mc.nom`) in RAM for rapid formula testing.
    * `eval_rpo_metric.m` — Evaluates any custom vectorized 1-line `@(s)` formula across both `mc.nom` and `mc`, with unbiased `0/0 = NaN` handling, `det == 0 -> NaN` relative-CI guarding, conditional 95% CIs, relative uncertainty (`CI +/-%`), and finite-draw entry fraction (`valid_draw_frac`).
    * `score_rpo_prototype.m` — Policy-defensible Stage 2 multi-step scorer for **Space Safety / Dangerousness** (vectorized across deterministic + `mc`, CDM-only `peak_pc` + secondary `peak_pc_upper_bound`) and **Counterfactual Shadowing / Hostility** (clustered episodes, self-validating counterfactual cache, live anisotropic noise floors, continuous-time rolling presence gate, p-value-gated reactivity, coincidence baseline, and 23-column `audit_table`).
    * `score_coorbital_persistence.m` — Standalone Stage 2 symmetric, strictly duration-invariant **Co-Orbital Persistence Index** (universal 3D `P_sym`, tiers `T0`–`T2` / `INSUFFICIENT_SPAN`, universal `mutual_plane_deg`, plane-gated GEO 2D radial-longitudinal slot companion `out.geo_slot`, chunked continuous-time rolling MC 95% CIs, and zero $J_{22}$ directional bias). Primary Index 2 across all regimes.
    * `prototyping_loop.m` — Master cache-aware driver script connecting Stage 1 (`obs`), Stage 2A (12 canonical noise-softened 1-line CI formulas), Stage 2B (`score_rpo_prototype`), Stage 2C (cached discrete sensitivity sweeps), Stage 2D (`score_coorbital_persistence`), and 4-archetype calibration runs. Serves as the single source of truth for both interactive `< 20 ms` `Ctrl+Enter` iteration and isolated `BATCH_MODE` batch calls.
    * `run_batch_pairs.m` — One-click manifest-driven batch driver that loops over 10–100+ Target/Chaser pairs defined in `pairs_manifest.csv`, executes Stage 1 only for uncached pairs, invokes `prototyping_loop.m` inside an isolated function workspace per pair, logs failures without halting, performs automated Forward-vs.-Reversed reconciliation, and exports CSV/MAT results to `results/`.
    * `pairs_manifest.csv` — Flat CSV table listing Target/Chaser pairs, CSV paths, UTC windows, sampling steps (`dt_min = 15` GEO, `dt_min = 1` LEO), archetypes, and `enabled` flags consumed by `run_batch_pairs.m`.

#### Recommended Directory Layout (For Multi-Pair Batch Runs)

```text
rpo_toolbox/
├── *.m                         % All 13 Stage 1 & Stage 2 toolbox scripts/functions
├── prototyping_loop.m          % Single-pair interactive driver & batch worker
├── run_batch_pairs.m           % One-click batch runner
├── pairs_manifest.csv          % Pair manifest (10, 20, 100+ rows)
├── data_csv/                   % Space-Track GP CSVs (one per satellite; shared across pairs)
├── cache_stage1/               % Auto-created frozen obs_<case_tag>.mat Stage 1 caches
└── results/                    % Auto-created CSV tables, pair evaluation, error log & MAT archive
```

#### Conventions Used Everywhere

* **Reference Frame:** Input Space-Track GP CSVs must satisfy `REF_FRAME == "TEME"` (standard Space-Track TLE definition). All propagated inertial state vectors and covariances are returned in **ICRF** (`'inertial'` in `propagateOrbit`), eliminating manual ITRF $\to$ PEF $\to$ TEME EOP round-trip errors and TEME-of-date precession ($\sim 50.3''/\text{yr}$). Fields `.r_teme` and `.v_teme` are retained on output structs as backward-compatible aliases of `.r_icrf` and `.v_icrf`. Relative states from `teme_to_ric` are returned in Target-centered **RIC**.
* **Time Standard:** All timestamps are standardized to **UTC**. Unzoned `datetime` values and unzoned ISO-8601 strings are interpreted as UTC; zoned `datetime` objects and strings with `'Z'` or `+/-HH:MM` offsets are automatically converted to UTC.
* **Units Summary:**
  * Positions, semi-major axis $a$, semi-latus rectum $p$ (`mee(1)`), `dr_terminal`, `da_terminal`, `da_net_m`, `d_min_burn`, `range`, `sigma_ric`, `sigma_range_lin`: **meters ($\text{m}$)**
  * Velocities, `delta_v`, `range_rate`, `rel_speed_*`, `v_I_sec_*`, `v_I_close_*`, `blend_vel_corr_mag`: **meters per second ($\text{m/s}$)**
  * Classical Keplerian angles (`i`, `RAAN`, `omega`, `true_anomaly`, `truelon`, `arglat`, `lonper`), relative angles (`d_theta_deg`, `d_theta_unwrapped_deg`, `d_phi_deg`), and `mutual_plane_deg`: **degrees ($^\circ$)** *(note: `obs.s_tgt.i` and `obs.s_chs.i` are already in degrees—do not apply `rad2deg`)*
  * Modified Equinoctial true longitude $L$ (`mee(6)`): **radians ($\text{rad}$)**
  * Target angular rates `omega_ric`, `omega_vec_ric`, `n_tgt_rads`: **radians per second ($\text{rad/s}$)**
  * Optimal control cost `J_star`, `J_det`, `J_thresh`: $\text{m}^2/\text{s}^3$; Control Distance Metric `d_c`: $\text{m}/\text{s}^{3/2}$

---

### Which Function Should I Use? (Full 13-File Architecture Summary)

| File | Stage | Code Structure | Purpose | Primary Inputs |
| :--- | :--- | :--- | :--- | :--- |
| **`propagate_tle_teme.m`** | 1 | Main function + 2 local helpers | Propagate one or more TLEs directly to ICRF at one or many UTC timestamps | One TLE (or $1 \times K$ struct array) + UTC timestamp(s) |
| **`detect_maneuver_tle_pair.m`** | 1 | Main function + 13 local helpers | Test whether a maneuver occurred between two TLEs, isolate `t_burn`, and test orbit intersection | Two TLEs of the same NORAD ID |
| **`get_expected_orbital_state.m`** | 1 | Main function + 13 local helpers | Reconstruct continuous, maneuver-aware ICRF states and position covariances from a Space-Track GP CSV | Space-Track GP CSV path + scalar or $1 \times N$ target epochs |
| **`teme_to_ric.m`** | 1 | Main function + 3 local helpers | Convert synchronized Target and Chaser inertial states (and covariances) into Target-centered RIC | Two state structs (scalar, SoA, or AoS) or four $3 \times N$ inertial arrays |
| **`extract_rpo_observables.m`** | 1 | Main function + 4 local helpers (1 nested callback) | Build a complete, threshold-free RPO dataset (`obs`) for a Target/Chaser pair | Target CSV, Chaser CSV, `t_start`, `t_end`, `dt` |
| **`get_regime_defaults.m`** | 2 | Single standalone function | Return regime-consistent GEO/MEO/LEO zones, noise floors, softening scales, plane caps, policy flag thresholds, and sweep grids | `a_med_m` and/or `regime_override` |
| **`cluster_maneuver_episodes.m`** | 2 | Main function + 5 local helpers | Merge smeared raw CDM triggers into physical maneuver episodes before clipping + compute periodic `da_net_m` | `cdm_arr`, `tle_tbl`, `t_start`, `t_end`, `opts` |
| **`generate_rpo_mc_ensemble.m`** | 2A | Main function + 3 local helpers | Generate reusable `(n_mc x N)` correlated MC trajectories + matching `mc.nom` in RAM | `obs` + optional `mc_opts` |
| **`eval_rpo_metric.m`** | 2A | Single standalone function | Score any 1-line `@(s)` formula across deterministic + MC runs with unbiased NaN/CI and `det == 0` handling | `mc` + `@(s)` handle + label |
| **`score_rpo_prototype.m`** | 2B | Main function + 14 local helpers | Vectorized Space Safety / Dangerousness + clustered Counterfactual Shadowing / Hostility scorer | `obs`, `cfg`, optional `cdm_table`, optional `mc` |
| **`score_coorbital_persistence.m`** | 2D | Main function + 11 local helpers | Symmetric, strictly duration-invariant 3D + GEO 2D Co-Orbital Persistence Index (`P_sym`, `geo_slot`, `mutual_plane_deg`, tiers, 95% MC CIs) | `obs`, optional `cfg`, optional `mc` |
| **`prototyping_loop.m`** | 1–2 | Main script (5 `%%` sections) + 10 local helpers | Master cache-aware driver for single-pair `< 20 ms` prototyping & `BATCH_MODE` worker | Edit Section 0 (case/switches) and Section 4 (formulas/knobs) |
| **`run_batch_pairs.m`** | 1–2 | Main script (4 `%%` sections) + 5 local helpers | One-click batch runner across 10–100+ pairs with Stage 1 caching, workspace isolation, Fwd/Rev reconciliation & CSV/MAT export | `pairs_manifest.csv` + `sw` switches in Section 0 |

---

### Stage 1 — Core Propagation & Observable Extraction (Frozen)

#### 1. `propagate_tle_teme`

```matlab
[r_icrf, v_icrf, tle_struct] = propagate_tle_teme(tle_input)
[r_icrf, v_icrf, tle_struct] = propagate_tle_teme(tle_input, times_utc)
```

Propagates one or more TLEs using Aerospace Toolbox's `propagateOrbit` (automatically selecting **SGP4** for orbital periods $< 225\text{ min}$ and **SDP4** for deep-space orbits $\ge 225\text{ min}$, including $J_{22}$ resonance and lunisolar gravity) directly into MATLAB's **`'inertial'` (ICRF/GCRF)** frame.

Key features:
* **Zero EOP round-trip risk:** Directly requesting `'inertial'` avoids manual ITRF $\to$ PEF $\to$ TEME rotations and eliminates silent fallback risks from missing or out-of-range IERS EOP files.
* **Vectorized multi-TLE & multi-epoch support:** Accepts a $1 \times K$ array of `tleread` structs and automatically deduplicates/sorts unsorted timestamp arrays before remapping outputs back to the caller's exact input order.
* **Thread-safe temporary files:** Uses `tempname` + `onCleanup`, making it safe for `parfor` and read-only directories.

| Argument | Size / Type | Description |
| :--- | :--- | :--- |
| `tle_input` | `struct` / `string` / `cellstr` / `table` | Scalar or $1 \times K$ `tleread` struct array, 2- or 3-line TLE string/cell array, or 1-row Space-Track CSV table (`TLE_LINE1`, `TLE_LINE2`). |
| `times_utc` *(optional)* | `datetime` / `string` / `char` | Scalar or vector of target UTC epochs. If omitted ($K=1$), evaluates at `tle_struct.Epoch`. |
| `r_icrf`, `v_icrf` | $3 \times N$ ($K=1$) or $3 \times N \times K$ ($K>1$) | ICRF position ($\text{m}$) and velocity ($\text{m/s}$). |
| `tle_struct` | $1 \times K$ `struct` | Parsed `tleread` struct array (reuse across calls to avoid temporary file I/O). |

---

#### 2. `detect_maneuver_tle_pair`

```matlab
res = detect_maneuver_tle_pair(tle1, tle2)
res = detect_maneuver_tle_pair(tle1, tle2, opts)
```

Determines whether an unmodeled orbital maneuver occurred between two TLEs of the same satellite, isolates `t_burn`, and tests whether the pre- and post-burn orbits physically intersect.

##### Methodology
1. **Validation & Ordering:** Asserts matching `SatelliteCatalogNumber` and automatically orders chronological epochs ($t_2 \ge t_1$, recording `inputs_swapped`).
2. **Short- & Long-Gap Guards:** Skips CDM when $\Delta t < \text{cdm\_min\_gap\_sec}$ (default $600\text{ s}$) to prevent revision-noise false alarms. When the gap spans $> 110$ orbital revolutions (computed using semi-major axis $a$ rather than epoch radius $r_0$), falls back cleanly to terminal $\Delta a$ and $\Delta r$ checks.
3. **Eccentricity-Aware Grid & 72-State $J_2$ STM + Lyapunov Gramian:**
   * Scales canonical units by $LU = a_{\text{approx}}$ and adjusts sampling density for eccentric perigee passage: $\text{pts/rev} = \lceil 36\sqrt{(1+e)/(1-e)^3}\rceil$ (capped at $8001$ points).
   * Integrates the $6 \times 6$ STM $\dot{\boldsymbol{\Phi}}_{xx} = \mathbf{A}\boldsymbol{\Phi}_{xx}$ and symmetric $6 \times 6$ controllability Gramian $\dot{\mathbf{W}}_c = \mathbf{A}\mathbf{W}_c + \mathbf{W}_c\mathbf{A}^T + \mathbf{B}\mathbf{B}^T$ along a cubic-spline SGP4/SDP4 reference trajectory, including the $J_2$ gravity gradient (`opts.include_j2_stm = true`).
   * Factorizes $\mathbf{W}_c$ via Cholesky (`chol`) with a condition-number guard (`rcond(L) < 1e-7`) that gracefully falls back to `dr`/`da` instead of crashing batch runs.
   * Recovers exact minimum-energy cost $J^*$, Control Distance Metric $d_c = \sqrt{2 J^*}$, equivalent continuous $\Delta V$, and peak control epoch `t_peak_u` via the zero-inversion symplectic adjoint identity $\boldsymbol{\Phi}_{pp}(\tau) = -\mathbf{J}\boldsymbol{\Phi}_{xx}(\tau)\mathbf{J}$.
4. **Correlated TLE Covariance:**
   * **Near-circular orbits ($e \le 0.1$):** Builds a $6 \times 6$ inertial RIC covariance incorporating both the negative energy coupling $P_{\text{ric}}(1,5) = -n\sigma_R^2$ (preserving $\operatorname{Var}(\delta a) = \sigma_a^2$) and the Transport-Theorem timing coupling $P_{\text{ric}}(2,4) = -n\sigma_I^2$.
   * **Eccentric orbits ($0.1 < e < 0.98$):** Maps a diagonal covariance in $[a, f, g, h, k, L]$ through a central-difference Jacobian into Cartesian ICRF, preserving $\operatorname{Var}(a) = \sigma_a^2$ identically at arbitrary eccentricity.
5. **Scale-Invariant Satterthwaite–Welch CFAR Detection Rule:**
   * Computes $\mathbf{M} = \mathbf{L}^{-1}\mathbf{P}_{\delta x}\mathbf{L}^{-T}$ and normalizes by $\operatorname{Tr}(\mathbf{M})$ prior to squaring to eliminate canonical-unit underflow.
   * Approximates the weighted $\chi^2$ null distribution $2J^* = \sum_{i=1}^6 \lambda_i z_i^2$ with effective degrees of freedom $k_{\text{eff}} \in [1, 6]$ and computes $J_{\text{thresh}}$ in base MATLAB via `gammaincinv(alpha, k_eff/2, 'upper')`.
   * Triggers `cdm_hit` when $(J^* > J_{\text{thresh}}) \land (\Delta V > \text{cdm\_dv\_thresh})$ (or legacy ratio when `opts.use_cfar_thresh = false`), and `da_hit` when $|\Delta a_{\text{terminal}}| > \text{da\_maneuver\_thresh}$.
6. **Endpoint-Preserving Burn Isolation & Intersection Gate:** Evaluates $\|\mathbf{r}_{\text{prev}}(t) - \mathbf{r}_{\text{next}}(t)\|$ in ICRF, retains both interior local minima and the true global minimum (including interval endpoints), refines `t_burn` via `fminbnd` to $1\text{ s}$ tolerance, and tests `orbits_intersect = (d_min_burn <= d_intersect_tol)` where default `d_intersect_tol = 3 * sqrt(2) * norm(sig_r)`. Multiple near-global crossings set `burn_time_ambiguous = true` and record `t_cand_range`.

| Key Output Field (`res`) | Type / Units | Description |
| :--- | :--- | :--- |
| `maneuver_detected`, `trigger_reason` | `logical` / `string` | Verdict and reason (`"none"`, `"cdm"`, `"da_jump"`, `"cdm_and_da"`, `"short_gap_skipped"`, `"long_gap_*"`, `"illcond_*"`). |
| `J_star`, `d_c`, `delta_v` | $\text{m}^2/\text{s}^3$, $\text{m}/\text{s}^{3/2}$, $\text{m/s}$ | Minimum-energy control cost, CDM, and equivalent continuous $\Delta V$. |
| `J_det`, `detect_ratio`, `J_thresh`, `cfar_ratio`, `k_eff` | $\text{m}^2/\text{s}^3$ / dimensionless | Expected noise cost, legacy ratio $J^*/J_{\text{det}}$, CFAR threshold, $J^*/J_{\text{thresh}}$, and effective DOF. |
| `dr_terminal`, `da_terminal` | $\text{m}$ | Terminal position discrepancy and semi-major-axis jump at $t_2$. |
| `t_burn`, `d_min_burn`, `d_intersect_tol` | `datetime` / $\text{m}$ | Estimated burn epoch, minimum separation at `t_burn`, and intersection tolerance. |
| `orbits_intersect`, `n_burn_candidates`, `burn_time_ambiguous`, `t_cand_range` | `logical` / `double` / `datetime` | Intersection verdict, candidate crossing count, ambiguity flag, and candidate time span. |

---

#### 3. `get_expected_orbital_state`

```matlab
final_state = get_expected_orbital_state(csv_filepath, target_epochs)
final_state = get_expected_orbital_state(csv_filepath, target_epochs, opts)
```

Estimates continuous ICRF states, osculating orbital elements, and propagated $3 \times 3$ position covariances across scalar or full-mission epoch arrays in a single pass.

1. **CSV Guardrails & Deduplication (Once):** Enforces `REF_FRAME == "TEME"` and single `NORAD_CAT_ID`, sorts chronologically, clusters epochs within `dedup_window_sec` (default $60\text{ s}$), and keeps the latest revision by `CREATION_DATE` (tie-broken by highest `GP_ID`). The deduplicated table is returned in `final_state.tle_tbl_dedup`.
2. **Per-Interval Maneuver Gating:** Runs `detect_maneuver_tle_pair` once per active TLE interval:
   * **Intersecting Maneuver (`orbits_intersect == true`):** Hard-switches cleanly at `t_burn` (`"maneuver_switch_prev"` for $t \le t_{\text{burn}}$, `"maneuver_switch_next"` for $t > t_{\text{burn}}$) and sets `post_maneuver_flag = true` on post-burn epochs and the immediately following interval.
   * **Non-Intersecting Maneuver (`orbits_intersect == false`):** Bridges smoothly in MEE (preventing artificial teleportation jumps), flags `unobserved_transfer = true` (`blending_mode = "maneuver_unobserved_transfer"`), and computes the exact Gaussian-mixture position covariance:
     $$\mathbf{P}(t) = w_1\mathbf{P}_1(t) + w_2\mathbf{P}_2(t) + w_1 w_2\,(\mathbf{r}_1 - \mathbf{r}_2)(\mathbf{r}_1 - \mathbf{r}_2)^T$$
   * **Unmaneuvered Interval:** Applies a $C^1$ cosine taper $w_1(\tau) = \frac{1}{2}(1 + \cos\pi\tau)$, $w_2 = 1 - w_1$, selecting Cartesian vs. posigrade MEE blending strictly per interval.
3. **Kinematic vs. Osculating Velocity Consistency:** Stores uncorrected osculating velocity in `.v_osc_icrf` and includes the exact taper derivative term $\dot{w}_1(\mathbf{r}_{\text{prev}} - \mathbf{r}_{\text{next}})$ (or MEE chain-rule equivalent) in `.v_icrf` when `opts.kinematic_blend_vel = true` (default).
4. **Conservative Covariance Propagation:** Propagates energy-correlated Hill-frame TLE covariance forward/backward via closed-form CW STM and combines quiet blended intervals using the convex upper bound $\mathbf{P}(t) = w_1\mathbf{P}_1(t) + w_2\mathbf{P}_2(t)$.

| Key Output Field (`final_state`) | Dimensions / Type | Description |
| :--- | :--- | :--- |
| `frame` | `string` | `"ICRF"` |
| `epoch_utc` | $1 \times N$ `datetime` | Target UTC epochs in caller's input order. |
| `r_icrf`, `v_icrf` *(aliases `r_teme`, `v_teme`)* | $3 \times N$ `double` | ICRF positions ($\text{m}$) and kinematically consistent velocities ($\text{m/s}$). |
| `v_osc_icrf`, `blend_vel_corr_mag` | $3 \times N$, $1 \times N$ | Uncorrected osculating velocity ($\text{m/s}$) and blending velocity-correction diagnostic ($\text{m/s}$). |
| `P_r_icrf`, `tle_age_sec` | $3 \times 3 \times N$, $1 \times N$ | Propagated ICRF position covariance ($\text{m}^2$) and time to nearest bounding TLE ($\text{s}$). |
| `a`, `e`, `i`, `RAAN`, `omega`, `true_anomaly`, `truelon`, `arglat`, `lonper`, `mee` | $1 \times N$ / $6 \times N$ | Osculating Keplerian elements (deg, m) and Walker et al. (1985) MEE ($[p;f;g;h;k;L]$). |
| `blending_mode` | $1 \times N$ `string` | `"exact"`, `"cosine_cartesian"`, `"cosine_mee"`, `"maneuver_switch_prev"`, `"maneuver_switch_next"`, `"maneuver_unobserved_transfer"`, `"extrapolated_prev"`, `"extrapolated_next"`. |
| `maneuver_detected`, `unobserved_transfer`, `burn_time_ambiguous`, `post_maneuver_flag` | $1 \times N$ `logical` | Per-epoch maneuver and data-quality flags. |
| `t_burn`, `cdm_idx`, `cdm`, `tle_tbl_dedup` | — | Burn epochs, interval indices, unique CDM structs, and deduplicated TLE table. |

---

#### 4. `teme_to_ric`

```matlab
rel = teme_to_ric(s_target, s_chaser)
rel = teme_to_ric(s_target, s_chaser, 'IncludeJ2', true/false)
rel = teme_to_ric(r_target, v_target, r_chaser, v_chaser)
rel = teme_to_ric(r_target, v_target, r_chaser, v_chaser, 'IncludeJ2', true/false)
```

Converts synchronized Target and Chaser inertial states into Target-centered **RIC (Radial, In-track, Cross-track)** coordinates.

* **Optional $J_2$ Frame Rotation (`IncludeJ2`):** Adds the radial nodal-precession rate $\omega_R = \frac{r_t}{h_t}(\mathbf{a}_{J_2}\cdot\hat{\mathbf{C}})$ to $\boldsymbol{\omega}_{\text{RIC}}$ (`rel.omega_vec_ric = [omega_R; 0; omega_C]`). Defaults to `true` for struct inputs and `false` for raw 4-array inputs — **Stage 2 always passes `'IncludeJ2', obs.meta.stage1_opts.include_j2` explicitly on every 4-array call** to prevent silent mismatches.
* **Unwrapped Curvilinear Coordinates:** Outputs continuous `r_curv_unwrapped` and `d_theta_unwrapped_deg` alongside wrapped `r_curv` and `d_theta_deg`.
* **Uncertainty & Flag Forwarding:** Computes `P_rel_ric` ($3 \times 3 \times N$), `sigma_ric`, `sigma_range_lin`, and forwards combined `unobserved_transfer` and `post_maneuver_flag`.

---

#### 5. `extract_rpo_observables` (Stage 1 Driver)

```matlab
obs = extract_rpo_observables(target_csv, chaser_csv, t_start, t_end, dt)
obs = extract_rpo_observables(target_csv, chaser_csv, t_start, t_end, dt, opts)
```

Runs `get_expected_orbital_state` in a single pass per satellite, transforms to Target-centered RIC via `teme_to_ric`, and packages the frozen Stage 1 contract:
* `obs.meta` (including `target_csv`, `chaser_csv`, `t_start`, `t_end`, `dt`, `frame`, `include_j2`; `prototyping_loop.m` additionally attaches `stage1_opts` and `case_tag`), `obs.t_grid`
* `obs.s_tgt`, `obs.s_chs`, `obs.rel` (with `P_rel_ric`, `rel_speed_ric`, `r_ric`, `r_curv`, `range`, `range_rate`)
* `obs.confirmed_mask = ~rel.unobserved_transfer` — primary mask excluding synthetic non-intersecting transfer bridges
* `obs.tgt_tle_tbl`, `obs.chs_tle_tbl` — deduplicated Space-Track TLE tables consumed by Stage 2 clustering and counterfactuals

---

### Stage 1 Options & Automatic Regime Defaults

| Regime | Semi-Major Axis $a$ | `tle_sigma_r` `[R, I, C]` ($\text{m}$) | `tle_sigma_v` Hill `[vR, vI, vC]` ($\text{m/s}$) | `tle_sigma_a` ($\text{m}$) | `cdm_dv_thresh` ($\text{m/s}$) | `da_maneuver_thresh` ($\text{m}$) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **LEO** | $a < 10{,}000\text{ km}$ | `[200, 1500, 300]` | `[0.22, 0.04, 0.12]` | `25` | `0.10` | `1000` |
| **MEO / HEO** | $10{,}000 \le a < 35{,}000\text{ km}$ | `[300, 2000, 400]` | `[0.06, 0.03, 0.10]` | `50` | `0.08` | `800` |
| **GEO** | $a \ge 35{,}000\text{ km}$ | `[300, 2500, 500]` | `[0.022, 0.015, 0.030]` | `80` | `0.05` | `500` |

Key Stage 1 tuning options (`opts` / `opts.toolbox_opts`):
* `cdm_false_alarm_rate` (default `1e-3`): Target CFAR tail probability $\alpha$ for the Satterthwaite–Welch test.
* `use_cfar_thresh` (default `true`): Set `false` to revert to legacy `J*/J_det > cdm_detect_ratio_thresh`.
* `include_j2_stm` (default `true`): Toggle $J_2$ gravity gradient inside the CDM STM/Gramian ODE.
* `burn_intersect_sigma` (default `3.0`) / `burn_intersect_tol` (default `[]`): Controls orbit-intersection gating for single-impulse switching vs. `"maneuver_unobserved_transfer"`.
* `kinematic_blend_vel` (default `true`): Includes $\dot{w}\Delta\mathbf{r}$ in `.v_icrf` so relative velocities match position derivatives inside blended gaps.

---

### Stage 2 — Regime Defaults, Episode Clustering & Policy Scorers

#### 6. `get_regime_defaults`

```matlab
def = get_regime_defaults(a_med_m)
def = get_regime_defaults([], "GEO")
```

Single shared Stage 2 parameter table consumed by `cluster_maneuver_episodes`, `score_rpo_prototype`, `score_coorbital_persistence`, and `prototyping_loop` so physical radii, noise floors, softening scales, plane-mismatch caps, policy flag gates, and sweep grids never drift out of sync across scripts or multi-regime batch runs.

All Stage 2 callers pass the **pair-symmetric semi-major axis** `a_med = mean([median(obs.s_tgt.a, 'omitnan'), median(obs.s_chs.a, 'omitnan')], 'omitnan')`, and GEO `R_slot_m` is pinned to the fixed nominal geostationary ITU radius $42{,}164\text{ km} \times \operatorname{deg2rad}(0.1^\circ) = 73.590\text{ km}$ so swapping Target and Chaser yields exact symmetry even on drifting GEO objects.

| Parameter | **LEO** ($a < 10{,}000\text{ km}$) | **MEO** ($10{,}000 \le a < 35{,}000\text{ km}$) | **GEO** ($a \ge 35{,}000\text{ km}$) |
| :--- | :--- | :--- | :--- |
| `sigma_r_m` `[R, I, C]` ($\text{m}$) | `[200, 1500, 300]` | `[300, 2000, 400]` | `[300, 2500, 500]` |
| `sigma_a_m` ($\text{m}$) | `25` | `50` | `80` |
| `sigma_soft_km` (`1/r` softening floor) | `1.5 km` | `2.0 km` | `2.5 km` |
| `R_safe_scale_m` (Space Safety / Dangerousness) | `5 km` | `10 km` | `25 km` |
| `V_crit_ms` (Hill-frame speed ref) | `25.0 m/s` | `10.0 m/s` | `1.5 m/s` |
| `R_slot_m` (inner operational slot box) | `5 km` | `25 km` | `42164e3 * deg2rad(0.1)` (`73.590 km`) |
| `R_prox_m` (outer neighborhood) | `25 km` | `100 km` | `250 km` ($\sim 0.34^\circ$ RF beamwidth) |
| `W_roll_days` (rolling persistence window) | `1 day` (`24 hr`) | `2 days` (`48 hr`) | `7 days` (`168 hr`) |
| `pres_roll_frac` / `slot_roll_frac` | `0.50` / `0.50` ($\ge 12\text{ hr/1d}$) | `0.50` / `0.50` ($\ge 24\text{ hr/2d}$) | `0.50` / `0.50` ($\ge 84\text{ hr/7d}$) |
| `geo_slot_max_plane_deg` (GEO 2D plane cap) | `NaN` | `NaN` | `5.0 deg` |
| `flag_active_ep_min` / `flag_active_share_min` | `2` / `0.25` | `2` / `0.25` | `2` / `0.25` |
| `flag_reactive_min` / `flag_reactive_p_max` | `2` / `0.10` | `2` / `0.10` | `2` / `0.10` |
| `cf_horizon_days` | `0.75 d` (`18 hr`) | `2.0 d` | `5.0 d` |
| `cluster_gap_hr` (`gap_grid_hr`) | `2.5 hr` (`[2, 2.5, 3]`) | `6.0 hr` (`[4, 6, 9]`) | `18.0 hr` (`[12, 18, 24]`) |
| `min_react_lag_hr` / `react_win_hr` | `0.5 hr` / `12 hr` | `1.5 hr` / `24 hr` | `4.0 hr` / `48 hr` |
| `react_grid_hr` (sensitivity sweep) | `[6, 12, 18]` | `[12, 24, 36]` | `[24, 48, 72]` |
| `min_close_gain_m` / `min_drift_red_ms` | `2 km` / `0.50 m/s` | `5 km` / `0.25 m/s` | `10 km` / `0.10 m/s` |
| `tgt_min_da_m` (Target significance) | `250 m` | `400 m` | `500 m` |

---

#### 7. `cluster_maneuver_episodes`

```matlab
episodes = cluster_maneuver_episodes(cdm_arr, tle_tbl, t_start, t_end, opts)
```

Collapses multi-day smeared Space-Track CDM triggers into distinct physical maneuver episodes:
1. **Cluster Before Clipping:** Runs on the full unclipped `obs.s_tgt.cdm` or `obs.s_chs.cdm` array first, then retains episodes overlapping `[t_start, t_end]` (pass `[], []` to keep all episodes unclipped—used for Target causal lookback just before `t_start`).
2. **Tight Merge Rule (Prevents Single-Linkage Chaining):** Sorts flagged intervals chronologically and merges consecutive triggers when contiguous (`next.t1 <= curr_max_t2`) or separated by $\le \text{cluster\_gap\_hr}$ (default 18 hr GEO, 6 hr MEO, 2.5 hr LEO).
3. **Clean Boundary TLEs & Non-Overlapping Guarded Buffers:** Anchors each episode to `t_pre_clean` (first constituent `t1`) and `t_post_clean` (last constituent `t2`). Exposes separate optional `settle_buffer_tles` (post-burn causal OD settle steps, default `0`) and `pre_buffer_tles` (pre-burn steps, default `0`), both enforced by strict no-cross guards that never step into an adjacent cluster or invert consecutive episode timelines.
4. **Representative Epoch (`t_ep_rep`):** Computes the $\Delta V$-weighted centroid of constituent `t_burn` values (falling back to the midpoint of `[t_pre_clean, t_post_clean]` if any `t_burn` is missing).
5. **$J_2$-Invariant 1-Orbit Periodic Mean $\Delta a$ (`da_net_m`):** Propagates `t_pre_clean` and `t_post_clean` across a half-open periodic stencil of $N \in [32, 48]$ points (default `36`):
   $$t_{\text{stencil}} = t_{\text{ep,rep}} + \left(-0.5 : \frac{1}{N} : 0.5 - \frac{1}{N}\right) T_{\text{orb}}$$
   and sets `da_net_m = a_post_m - a_pre_m`, cancelling LEO's $\sim 9.25\text{ km}$ $J_2$ $\cos(2u)$ wave without closed-endpoint aliasing or raw TLE `MEAN_MOTION` drag/Kozai-Brouwer biases.
6. **Audit Metadata:** Records `n_raw_intervals`, `dv_peak_ms`, `dv_sum_ms`, `any_non_intersecting`, and `is_significant_tgt_ep`.

---

#### 8. `score_rpo_prototype`

```matlab
scores = score_rpo_prototype(obs)
scores = score_rpo_prototype(obs, cfg, cdm_table, mc)
```

Encapsulates Space Safety / Dangerousness and Counterfactual Shadowing in open, duration-invariant physical units (no saturating `0–100` curves), using pair-symmetric `a_med` for regime inference:

##### A. Space Safety Risk / Dangerousness (`scores.safety`)
* **Rotating Hill-Frame Velocity Everywhere:** Uses `obs.rel.rel_speed_ric` (eliminating the $\sim 14.6\text{ m/s}$ GEO $\boldsymbol{\omega}\times\mathbf{r}$ inertial-speed artifact at 200 km while converging smoothly to exact collision velocity as $r \to 0$).
* **Confirmed-Mask Enforcement:** Masks `range`, `r_ric`, `range_rate`, and `rel_speed_ric` by `obs.confirmed_mask`.
* **True 3D Correlated Mahalanobis Distance:** Evaluates $d_{\text{mahal}}(k) = \sqrt{\mathbf{r}_{\text{ric}}(k)^T \mathbf{P}_{\text{rel,ric}}(k)^{-1} \mathbf{r}_{\text{ric}}(k)}$ from Stage 1's `obs.rel.P_rel_ric` (falling back to static `sigma_r_m` only if missing/singular or when `mc` was built with `store_ric = false`).
* **Exact Zero-Order-Hold (ZOH) Leaky Integrator:** Evolves exposure on arbitrary step sizes $\Delta t_k$ via $E_k = E_{k-1}e^{-\Delta t_k/\tau} + g_k \tau(1 - e^{-\Delta t_k/\tau})$ with half-step initialization at $k=1$ and pure exponential decay (no hazard injection) on unconfirmed epochs.
* **Honest $P_c$ Separation (`peak_pc` vs. `peak_pc_upper_bound`):**
  * `scores.safety.peak_pc` is populated **only when real owner-operator CDMs are provided** (`cdm_table` non-empty, `pc_source == "CDM"`). On TLE-only runs, `peak_pc = NaN` (`pc_source == "TLE_only_no_CDM"`).
  * `scores.safety.peak_pc_upper_bound` retains the covariance-free Alfano worst-case geometric ceiling $\min(1, (R_{\text{HBR}} / \max(r_{\min}, R_{\text{HBR}}))^2 e^{-1})$ (with `ci95.peak_pc_upper_bound`) strictly as a secondary upper bound—never to be cited as an operational collision probability. TLE-only safety rankings should lead with covariance-aware `min_d_mahal_sigma`, `time_inside_3sigma_hr`, and `peak_leaky_exposure_hr`.
* **Unified Vectorized MC Path:** Passing `mc` (or `cfg.mc`) runs the exact same vectorized kernel across `(n_mc x N)` draws and populates `scores.safety.ci95` for every metric (`min_range_km`, `min_d_mahal_sigma`, `peak_pc`, `peak_pc_upper_bound`, `time_inside_3sigma_hr`, `time_inside_R_safe_hr`, `peak_h_inst`, `peak_leaky_exposure_hr`).
* **Fast Sweep Bypass:** Setting `cfg.skip_safety = true` skips Section 2 cleanly (returning `scores.safety = struct()`) while keeping shared `confirmed_mask` and `dt_hr_vec` active for Section 3—used by Section 4C's sensitivity sweep.

##### B. Operational-Decision Attribution / Counterfactual Shadowing (`scores.shadowing`)
*(High-precision kinematic actor-attribution supplement in **LEO**; diagnostic-only in **GEO** due to $J_{22}$ EWSK aliasing.)*

* **Clean Propagation & Self-Validating 9-Field Cache (`cf_cache`):** Propagates clean pre-episode vs. post-episode Chaser TLEs over `[t_post_clean, min(t_post_clean + cf_horizon, next_ep.t_pre_clean, t_end)]` with matched `'IncludeJ2'`, plus a full 3D unclamped horizon projection whenever truncated or shorter than one Target orbital period (`cf_short_span == true`). Caches pure kinematics (`events`, unclipped `tgt_episodes_all`, `chs_episodes`) keyed on 9 propagation-affecting fields (`case_tag`, `t_start`, `t_end`, `cf_horizon_days`, `cluster_gap_hr`, `settle_buffer_tles`, `pre_buffer_tles`, `n_stencil`, `include_j2`). Any mismatch triggers automatic recomputation with a console notice.
* **100% Live Policy Evaluation (Zero Re-Propagation):** All noise floors, deadbands, causal pairings, weights (`w_approach = 1.5`, `w_sustainment = 1.0`, `w_reactive = 1.5`), and thresholds execute live in `< 5 ms`:
  * **Anisotropic Unrefreshed CW Noise Floors:** Computes $\sigma_{\Delta\bar{r}}$ (exact correlated mean-age formula), $\sigma_{\Delta r_{\min}}$ (dual-$t_{\min}$ formula with consistent Chaser+Target anisotropic $\mathbf{\Sigma} = \operatorname{diag}(\sigma_R^2,\sigma_I^2,\sigma_C^2)$ accounting for same-interval vs. distinct-interval Target covariance), and $\sigma_{v,\text{sec}} = \frac{3}{2} n_{\text{tgt}}\sqrt{2}\sigma_a$.
  * **Same-Epoch 1-Orbit Signed Drift & Co-Longitude Deadband:** Anchors `v_I_sec_pre` and `v_I_sec_post` over a shared periodic 1-orbit stencil at `t_post_clean`, evaluates closing drift using `-sign(I_post)` when outside the $2\sigma_I$ deadband and non-straddling (`sign(I_post) == sign(I_pre_post)`), and records `NaN` in `audit_table` whenever the deadband drift-magnitude branch runs.
  * **Braking-Capture Guard & Precedence:** Normal spans evaluate `is_braking_capture` (in-neighborhood, `mean_range_post <= R_prox`, statistically significant drift arrest, and post-burn `not_receding_post`) ahead of `is_departure`, preventing textbook loiter-insertion braking burns from being mislabeled as `DEPARTURE` while eliminating sub-noise false positives on neutral adjacent-slot burns.
  * **Four-Gate `REACTIVE` & Coincidence Baseline:** Dynamically pairs each Chaser episode against the exact causal-eligible significant Target pool (`elig_tgt_causal`, whose `[min_react_lag_hr, react_win_hr]` window overlaps `[t_start, t_end]`), preventing tiny or simultaneous Target ticks from masking earlier major burns. Exports symmetric nearby denominator `hostile_maneuver_share` (`n_hostile / n_nearby_chs_episodes`, including inward approaches and outward avoidance burns across `1.5 * R_prox`), dual reactivity metrics (`reactive_tgt_response_frac` $\in [0, 1]$ and `reactive_ep_per_tgt_ep` $\ge 0$), supporting coincidence baseline (`p_coinc`, `expected_reactive`, `excess_reactive_count`, `excess_reactive_per_30d`, exact upper-tail `binom_p_value` via `betainc`), open `/30d` confirmed and in-proximity rates, confirmed dwell fractions $< R_{\text{slot}}$ and $< R_{\text{prox}}$, continuous-time rolling peak proximity dwell (`peak_roll_dwell_prox_hr`, `W_roll_hr`, `short_window_for_presence` via local helper `compute_peak_rolling_dwell_1d` using sorted `unique(t_hr)` + left/right-anchored linear interpolation), and a **23-column `audit_table`**.
  * **Duration-Invariant & Significance-Gated Boolean Flags (from `get_regime_defaults`):**
    * `flag_sustained_presence`: `peak_roll_dwell_prox_hr >= pres_roll_frac * W_roll_hr` ($\ge 84\text{ hr/7d}$ GEO, $\ge 24\text{ hr/2d}$ MEO, $\ge 12\text{ hr/1d}$ LEO). Replaces the legacy cumulative `72 hr` / `25%` gate—fixing both LEO false negatives and inclined-GEO cumulative false positives, and agreeing 100% with `score_coorbital_persistence.m`'s `T1`/`T2` threshold.
    * `flag_active_maintenance`: `flag_sustained_presence && (n_hostile >= 2) && (hostile_maneuver_share >= 0.25)`.
    * `flag_elevated_reactivity`: `(n_reactive >= 2) && (coinc.excess_reactive > 0) && isfinite(coinc.binom_p_value) && (coinc.binom_p_value <= 0.10)`.

---

#### 9. `score_coorbital_persistence` (Stage 2D — Symmetric 3D & GEO 2D Co-Orbital Persistence Index)

```matlab
out = score_coorbital_persistence(obs)
out = score_coorbital_persistence(obs, cfg)
out = score_coorbital_persistence(obs, cfg, mc)
```

A standalone, fully symmetric, strictly duration-invariant Stage 2 scorer (`out.cache = []`, zero propagation required) that quantifies co-orbital persistence with **exact machine-precision Forward/Reversed symmetry (`persist_sym_err == 0`, `geo_slot_sym_err == 0`)** and unified 1,000-run Monte Carlo 95% CIs. It computes three outputs on every pair:
1. **Universal 3D Euclidean persistence** (`out.P_sym`, `out.tier`, `out.ci95`) — primary Index 2 detector across all regimes.
2. **Universal mutual orbital-plane angle** (`out.mutual_plane_deg`) — confirmed median angle (degrees) between the Target and Chaser specific angular momentum vectors $\mathbf{h}_t = \mathbf{r}_t \times \mathbf{v}_t$ and $\mathbf{h}_c = \mathbf{r}_c \times \mathbf{v}_c$.
3. **GEO-only 2D radial-longitudinal slot companion channel** (`out.geo_slot`) — plane-gated channel detecting equatorial inspectors parked at the longitude of inclined GEO targets.

##### Methodology
1. **Symmetric Pair Setup:** Infers regime and orbital period $T_{\text{orb}}$ from `a_med = mean([median(obs.s_tgt.a, 'omitnan'), median(obs.s_chs.a, 'omitnan')], 'omitnan')` and pulls regime scales (`R_slot_m`, `R_prox_m`, `W_roll_days`, `sigma_soft_km`, `pres_roll_frac`, `slot_roll_frac`, `geo_slot_max_plane_deg`) from `get_regime_defaults(a_med)`.
2. **Exact Continuous-Time Rolling Schedule (Chunked for Low RAM):** `build_rolling_schedule` sorts/deduplicates timestamps via `unique(t_hr)` and automatically selects an exact integer-offset fast path (`sliding_uniform`) on uniform grids (e.g., 1-min LEO, 15-min GEO) or precomputed left- and right-anchored `discretize` linear-interpolation indices (`sliding`) on non-uniform grids. `eval_persistence_block` evaluates chunks of `mc_chunk_rows = 100` rows at a time, keeping temporary RAM `< 100 MB` even on 83,521-epoch 1-minute LEO grids.
3. **Three Strictly Duration-Invariant Rolling Terms** (all invariant to both far-field and outer-neighborhood window padding):
   * **Peak Rolling Neighborhood Dwell Fraction ($f_{\text{prox}} \in [0, 1]$):** Peak fraction of any $W_{\text{roll}}$ window spent confirmed with $r \le R_{\text{prox}}$.
   * **Peak Rolling Slot-Intrusion Fraction ($f_{\text{slot}} \in [0, 1]$):** Peak fraction of any $W_{\text{roll}}$ window spent confirmed with $r \le R_{\text{slot}}$.
   * **Peak Rolling Noise-Softened Log-Closeness ($C_{\text{roll}} \in [0, f_{\text{prox}}]$):** With $R_{\text{eff}} = \sqrt{R_{\text{prox}}^2 + \sigma_{\text{soft}}^2}$, defines instantaneous closeness:
     $$c_{\text{inst}}(\tau) = \mathbf{1}\!\left[\text{conf}(\tau) \land r(\tau) \le R_{\text{prox}}\right] \cdot \operatorname{clip}_{[0, 1]}\!\left(\frac{\ln(R_{\text{eff}} / \sqrt{r(\tau)^2 + \sigma_{\text{soft}}^2})}{\ln(R_{\text{eff}} / \sigma_{\text{soft}})}\right)$$
     and takes its peak rolling average $C_{\text{roll}} = \frac{1}{W_{\text{roll}}} \max_t \int_t^{t+W_{\text{roll}}} c_{\text{inst}}(\tau)\,d\tau$.
4. **Composite Score ($P_{\text{sym}} \in [0, 1]$) & Discrete Tiers:**
   $$P_{\text{sym}} = \frac{w_{\text{prox}}\,f_{\text{prox}} + w_{\text{slot}}\,f_{\text{slot}} + w_{\text{close}}\,C_{\text{roll}}}{w_{\text{prox}} + w_{\text{slot}} + w_{\text{close}}}, \qquad (w_{\text{prox}}, w_{\text{slot}}, w_{\text{close}}) = (0.40, 0.30, 0.30)$$
   * **`T2_Slot_CoOrbital`**: $f_{\text{slot}} \ge 0.50$ (sustained inner-slot intrusion, close hovering, formation flying, or docking)
   * **`T1_Prox_CoOrbital`**: $f_{\text{prox}} \ge 0.50$ and $f_{\text{slot}} < 0.50$ (sustained outer-neighborhood co-habitation / adjacent slot / stand-off shadowing)
   * **`INSUFFICIENT_SPAN`**: window span $< W_{\text{roll}}$ while full-clip confirmed proximity fraction $\ge 0.50$
   * **`T0_Transient`**: $< 50\%$ rolling proximity dwell (brief flybys, non-co-orbital passes)
   * **`UNCONFIRMED`**: zero confirmed tracking time
5. **GEO-Only 2D Radial-Longitudinal Slot Companion Channel (`out.geo_slot`):**
   * Evaluates the identical rolling persistence kernel on the symmetric radial-longitudinal separation:
     $$r_{\text{GEO,slot}}(t) = \sqrt{\left(\|\mathbf{r}_c(t)\| - \|\mathbf{r}_t(t)\|\right)^2 + \left(a_{\text{GEO}}\,|\Delta\lambda(t)|\right)^2}$$
     where $a_{\text{GEO}} = 42{,}164\text{ km}$ (rejecting graveyard-orbit satellites via the radial term) and $\Delta\lambda(t) = \operatorname{atan2}(\sin(\lambda_c - \lambda_t), \cos(\lambda_c - \lambda_t))$ is the wrapped right-ascension/longitude difference in radians.
   * **Plane-Mismatch Guardrail (`geo_slot_max_plane_deg = 5.0 deg`):** Encompasses commercial inclined-GEO operations while preventing high-inclination, high-velocity crossings from scoring as co-orbital shadowing. If a pair would otherwise flag `T1`/`T2`/`INSUFFICIENT_SPAN` while `mutual_plane_deg > max_plane_deg`, `geo_slot.tier` is set to **`PLANE_MISMATCH`** and both `geo_slot.flag_sustained_prox` and `geo_slot.flag_sustained_slot` are forced `false`.
   * **Chunked MC CIs (`geo_slot.ci95`):** When `mc.R`, `mc.I`, and `mc.C` are present, `build_geo_slot_range_mc` reconstructs perturbed Chaser ICRF positions directly from Target RIC in `mc_chunk_rows` blocks to compute empirical 95% CIs on `geo_slot`. On non-GEO regimes (MEO/LEO), `out.geo_slot` fields remain `NaN` / `""` / `false`.

| Key Output Field (`out`) | Type / Units | Description |
| :--- | :--- | :--- |
| `P_sym`, `tier` | `double` $\in [0,1]$, `string` | Universal 3D composite symmetric persistence index and discrete persistence tier. |
| `flag_sustained_prox`, `flag_sustained_slot` | `logical` | Boolean flags matching 3D `T1`/`T2` rolling thresholds. |
| `mutual_plane_deg` | $\text{deg}$ | Confirmed median mutual orbital-plane angle between Target and Chaser. |
| `f_prox_roll`, `f_slot_roll`, `c_roll` | `double` $\in [0,1]$ | The three duration-invariant rolling building blocks of `P_sym`. |
| `peak_roll_dwell_prox_hr`, `peak_roll_dwell_slot_hr` | $\text{hr}$ | Peak rolling confirmed dwell inside `R_prox` and `R_slot`. |
| `r_harm_soft_km` | $\text{km}$ | Readable full-window noise-softened harmonic distance inside `R_prox` (`NaN` when zero dwell; avoids full-chunk `hypot` allocation). |
| `dwell_prox_orbits`, `dwell_slot_orbits` | orbits | Total confirmed Target/Chaser mean orbital periods spent inside `R_prox` and `R_slot`. |
| `ci95` | `struct` | Empirical 95% MC CIs for `P_sym`, `f_prox_roll`, `f_slot_roll`, `c_roll`, `peak_roll_dwell_*_hr`, `r_harm_soft_km` (plus `r_harm_valid_draw_frac`), and `dwell_*_orbits`. |
| `geo_slot` | `struct` | GEO-only 2D radial-longitudinal companion struct (`P_sym`, `tier` incl. `PLANE_MISMATCH`, `flag_sustained_*`, `f_*_roll`, `c_roll`, `r_harm_soft_km`, `peak_roll_dwell_*_hr`, `dwell_*`, `max_plane_deg`, `plane_mismatch`, `ci95`). |
| `meta`, `cache` | `struct`, `[]` | Regime, symmetric `a_med_m`, `T_orb_hr`, physical scales, `geo_slot_max_plane_deg`, weights, `short_window_flag`, and empty cache slot. |

---

### Stage 2 Rapid Prototyping Guide (`prototyping_loop.m`)

#### 10. Driver Layout & Daily Workflow

`prototyping_loop.m` is split into five numbered MATLAB sections (`%%`) plus bottom-of-file local helpers. It operates identically whether run directly for a single case (`BATCH_MODE = false`) or invoked automatically by `run_batch_pairs.m` (`BATCH_MODE = true`):

| Section | Role | When It Runs |
| :--- | :--- | :--- |
| **`%% 0. 4-Archetype Case-Study Selector & Switches`** | Selects `active_case` from `get_case_registry()` and sets toggles (`RUN_STAGE1`, `RUN_STAGE1_AUDIT`, `REBUILD_MC`, `RUN_MC_SANDBOX`, `RUN_PROTOTYPE_SCORER`, `RUN_SENSITIVITY_SWEEP`, `RUN_COORBITAL_PERSISTENCE`, `RUN_BENCHMARK_BATCH`). Bypassed when `BATCH_MODE == true` so `run_batch_pairs.m` injects `cdef` and switches directly. | Every full run (`F5`) in interactive mode. |
| **`%% 1. Stage 1`** | Calls `extract_rpo_observables`, auto-creates `obs_file`'s parent folder if missing, saves `obs` to disk, and clears stale Stage 2 caches (`mc`, `cf_cache`, `sens_gap_caches`, `pers_cache`). | Only when `RUN_STAGE1 == true` or `obs_file` is missing. |
| **`%% 2. Load & Audit`** | Loads frozen `obs` if absent or if `case_tag` changed (`~strcmp(...)`), clearing `mc`, `cf_cache`, `sens_gap_caches`, and `pers_cache`. | Once per session or case switch. |
| **`%% 3. In-Memory Caches`** | Builds `mc` (1,000 correlated trajectories, ~0.4 s GEO) and `cf_cache` (clustered counterfactuals, ~1 s) in RAM. | Once per session (or when `REBUILD_MC == true`). |
| **`%% 4. Rapid Iteration Sandbox`** | Guards optional workspace variables (`cf_cache`, `mc`, `sens_gap_caches`, `BATCH_MODE`, `extra_scores`) and builds pair-symmetric `mc_meta`.<br>**4A:** 12 canonical, noise-softened 1-line formulas + 95% CIs (`mc_results`).<br>**4B:** `score_rpo_prototype` (`res`, `w_reactive = 1.5`) + summary & `audit_table` printout (suppressed in `BATCH_MODE`).<br>**4C:** 54-config discrete sensitivity sweep (`sens_tbl`, using persisted `sens_gap_caches` + `skip_safety = true`).<br>**4D:** `score_coorbital_persistence` (`res_pers` attached to `extra_scores.coorbital_persistence`) + `print_persistence_summary` (including `mutual_plane_deg` and GEO 2D `geo_slot` companion; suppressed in `BATCH_MODE`).<br>**Batch:** Optional 4-archetype comparison (`run_archetype_batch`). | Press **`Ctrl+Enter` (Run Section)** inside Section 4 (`< 20 ms` after first 4C cache warm-up), or runs automatically per pair in `BATCH_MODE`. |

> **Core Single-Pair Workflow:** Press **`F5`** once per MATLAB session (or after changing `active_case`). After that, edit **only Section 4** and press **`Ctrl+Enter`** to iterate in milliseconds. Section 4 guards missing workspace caches so `Ctrl+Enter` never throws undefined-variable errors.

---

#### 11. Prototyping with 1-Line CI Formulas (Section 4A)

Section 4A evaluates vectorized `@(s)` anonymous functions across both `mc.nom` (`1 x N` deterministic) and `mc` (`n_mc x N` correlated MC ensemble) via `eval_rpo_metric` and prints tables **automatically**. Every evaluated metric is appended to `mc_results`, which `run_batch_pairs.m` also exports automatically to `results/batch_mc_formulas.csv`—meaning any 1-liner added, edited, removed, or grouped here immediately propagates to multi-pair batch runs with **zero edits to `run_batch_pairs.m`**.

##### Canonical Labels & Noise-Softened `1/r` Kernels
* **12 Canonical Formula Names:** Section 4A uses fixed, regime-independent formula names (e.g., `'Dwell fraction < R_slot [-]'`, `'Peak rolling dwell < R_prox [hr]'`) rather than interpolating numeric radii/days into label strings. Regime and physical scale metadata (`regime`, `R_slot_km`, `R_prox_km`, `W_roll_days`) are exported as separate columns in `batch_mc_formulas.csv` via `mc_meta`, preventing label fragmentation during cross-regime pivoting and plotting.
* **Noise-Softened Distance Kernel:** All five `1/r`-based formulas use `hypot(s.range(:, m)/1e3, sigma_soft_km)` (and `1 / R_prox_eff_km` in hinge terms so hinges vanish identically at $r = R_{\text{prox}}$), preventing $r \to 0$ singularities and mitigating 3D Rician noise distortion on sub-$\sigma$ LEO approaches.
* **Clean Zero-Value Relative CIs (`eval_rpo_metric.m`):** `rel_ci_half_pct` falls back to the MC median **only** when `isnan(det_val)` (true conditional `0/0` metrics like harmonic distance). Whenever `det_val == 0` (e.g., zero slot dwell whose MC draws straddle `R_slot`), `eval_rpo_metric` returns `NaN` consistently in both the Command Window (`N/A`) and `batch_mc_formulas.csv`. Console tables format values with `%9.4g` so small nonzero hazards (e.g., `1.841e-05`) do not visually round to `0.0000`.

##### Available Inputs Inside `@(s)`
* **Trajectory fields on `s`:** `s.range` ($\text{m}$), `s.rel_speed_ric` ($\text{m/s}$), `s.range_rate` ($\text{m/s}$, negative = closing), and `s.R`, `s.I`, `s.C` ($\text{m}$, when `store_ric = true`).
* **Precomputed Section 4A variables:** `m` (`1 x N` confirmed mask), `dt_hr` (`n_valid x 1` trapezoidal weights in hours), `dt_hr_full` (`1 x N`), `T_conf_hr` (total confirmed hours), `R_slot_km`, `R_prox_km`, `R_safe_m`, `W_roll_days`, `W_roll_hr`, `sigma_soft_km`, `R_prox_eff_km`.
* **Built-in local helpers (at bottom of `prototyping_loop.m`):**
  * `quantile_rows(M, p)` — row-wise percentile across columns (noise-resistant alternative to `max`).
  * `max_rolling_integral(X_valid, m, dt_hr_full, W_roll_hr)` — peak sliding-window time integral (gives duration-invariant peak intensity that isn't diluted by quiet padding).

##### How to Add, Disable, or Categorize 1-Liners
* **Add:** Append a 2-line `'Canonical Label', @(s) ...;` pair inside `danger_formulas` or `presence_formulas`, then press **`Ctrl+Enter`**.
* **Disable/Delete:** Comment out (`%`) or delete both lines of the pair; it is automatically omitted from `batch_mc_formulas.csv`.
* **Add a Category:** Define a new cell array (e.g., `geometry_formulas`) below `presence_formulas` and append one row `{'CATEGORY HEADER', geometry_formulas}` to `groups`.

##### Four Rules for Bug-Free 1-Liners
1. **Always reduce across dimension `2`:** Every `@(s)` must return an `(n_runs x 1)` column vector (`min(..., [], 2)`, `max(..., [], 2)`, `* dt_hr`).
2. **Always use element-wise `./` and `.*` between `(n_runs x 1)` vectors:** Matrix `/` solves a linear system and corrupts CIs to `[0, 0]`.
3. **Integrate with `* dt_hr`, never `trapz`:** Multiplying `(n_runs x n_valid) * (n_valid x 1)` respects `m = mc.valid_mask` without bridging across unconfirmed transfer gaps.
4. **Keep custom helper functions at the very bottom of `prototyping_loop.m`:** MATLAB requires all script-local functions to stay at the end of the file.

---

#### 12. Adding Another Complex Multi-Step Scorer (Using `score_coorbital_persistence.m` as Template)

Create a standalone `.m` file whenever a prototype requires **stateful loops**, **maneuver-episode logic**, **custom orbit propagation**, or **external metadata** (such as a future `score_transparency_prototype.m` / `score_opacity_prototype.m` reading UN/ITU/CONFERS transparency records). `score_coorbital_persistence.m` serves as the live reference implementation of this pattern:

##### Step 1: Create `score_my_index.m` Following the Stage 1/2 Contract
* Accept `(obs, cfg, mc)` (plus any optional metadata table).
* Infer regime symmetrically using `a_med = mean([median(obs.s_tgt.a, 'omitnan'), median(obs.s_chs.a, 'omitnan')], 'omitnan')` and pull shared defaults from `get_regime_defaults(a_med)`.
* Respect `obs.confirmed_mask`, `obs.rel.rel_speed_ric`, and `obs.rel.P_rel_ric`; reuse `cluster_maneuver_episodes` if maneuver episodes are needed.
* Return `out.cache = []` (if lightweight) or a self-validating `out.cache = struct('data', ..., 'cache_key', key)` (if heavy).

##### Step 2: Wire It Into `prototyping_loop.m` (Batch-Ready 3 Hooks)
1. **Section 0 (Interactive switches inside `if ~exist('BATCH_MODE','var') || ~BATCH_MODE`):** Add `RUN_MY_INDEX = true;`.
2. **Sections 1 & 2 (Cache cleanup):** Add `my_cache` to both `clear` lines.
3. **Section 4 (Add a `4E` block after `4D`):** Guard both `RUN_MY_INDEX` and `my_cache`, omit physical radii so multi-regime batch runs stay automatic, attach to `extra_scores.my_index = res_my`, and wrap console printouts in `if ~BATCH_MODE`.

Because `run_batch_pairs.m` collects `extra_scores` automatically, `pair_details(k).extra_scores.my_index` is immediately archived in `results/batch_full_results.mat` for every pair with **zero edits to `run_batch_pairs.m`**.

##### Step 3 *(Optional)*: Promote Key Scalars Into `results/batch_summary.csv`
Once output fields stabilize, append the new column name(s) to the **end** of `summary_vars` in Section 3 of `run_batch_pairs.m` (preserving existing column indices) and extract them with `NaN`/`""` fallbacks inside `pack_summary_row(...)`.

---

#### 13. 4-Archetype Calibration Suite (`get_case_registry` & `RUN_BENCHMARK_BATCH`)

`get_case_registry()` at the bottom of `prototyping_loop.m` defines four contrasting public-TLE calibration benchmarks evaluated under identical regime-invariant Stage 2 policy parameters (`cfg_base` omits `R_slot_m`, `R_prox_m`, and `R_safe_scale_m` so GEO/MEO/LEO defaults resolve automatically per case):

1. **`athena_luch` — Adversarial GEO Stalker:** Expected profile: *Low Space Safety Risk, T1 Stand-Off Co-Orbital Persistence*.
2. **`geo_adj_control` — Adjacent-Slot Commercial GEO Negative Control ($0.2^\circ\text{--}0.3^\circ$, $\sim 150\text{--}220\text{ km}$):** Stress-tests adjacent-slot separation (`athena_paksat` serves as a real-world instance in `pairs_manifest.csv`).
3. **`geo_colocated_opacity` — Co-Located Cooperative Commercial GEO ($\sim 35\text{ km}$ box):** Demonstrates why public transparency/coordination (**Transparency / Opacity**) is required to distinguish coordinated co-location from covert stalking.
4. **`mev1_intelsat901` — High-Proximity Cooperative Servicing:** Expected profile: *High Space Safety Risk* ($3\sigma$ intrusion) and *T2 Inner-Slot Co-Orbital Persistence*, motivating **Transparency / Opacity** to protect legitimate servicing.

Switch `active_case` in Section 0 and press **`F5`** to inspect any individual case, or set `RUN_BENCHMARK_BATCH = true` to print the side-by-side comparison table across all available `.mat` files.

---

#### 14. One-Click Multi-Pair Batch Runner (`run_batch_pairs.m`)

`run_batch_pairs.m` scales the entire Stage 1 $\to$ Stage 2 pipeline to 10, 20, or 100+ Target/Chaser pairs with a single **`F5`** press while keeping `prototyping_loop.m` as the sole source of truth for formulas and policy knobs.

##### High-Level Architecture & Execution Logic
1. **Single Source of Truth (Zero Formula Drift):** Rather than duplicating Stage 2 code, `run_batch_pairs.m` invokes `prototyping_loop.m` directly for every enabled pair. Any edit to Section 4A formulas, Section 4B `cfg_base` weights/thresholds, or Section 4D complex scorers is automatically reflected across the entire batch.
2. **Isolated Function Workspace per Pair:** Each pair runs inside the local helper `run_single_pair_isolated(cdef, sw)`, which injects `BATCH_MODE = true`, the pair's `cdef`, and the `sw` switches, then executes `prototyping_loop;`. Because MATLAB executes the script in the helper's private scope:
   * Loop variables (`p`, `manifest`, etc.) can never collide with script variables.
   * Stale caches (`mc`, `cf_cache`, `sens_gap_caches`, `pers_cache`) can never leak between pairs.
   * Heavy objects (`obs` and the 1,000-run `mc` ensemble) are freed from RAM as soon as each pair finishes, keeping memory flat across 100+ pairs.
3. **Automatic, Resumable Stage 1 Caching:** Every pair maps deterministically to `cache_stage1/obs_<case_tag>.mat`. Stage 1 runs **only** if that `.mat` file is missing or `sw.RUN_STAGE1 == true`. If a 100-pair run is interrupted partway through, pressing `F5` again skips Stage 1 for every already-cached pair.
4. **Per-Pair Fault Tolerance & Automated Fwd/Rev Reconciliation:** Each pair runs inside `try / catch` (failures log to `results/batch_errors.csv` without halting the batch). After all pairs finish, `build_pair_reconciliation` automatically matches every `<case>` with `<case>_reversed` to export `results/batch_pair_evaluation.csv`.

##### Input Format: `pairs_manifest.csv`
Create a comma-separated file named `pairs_manifest.csv` in the toolbox root folder with one row per Target/Chaser pair (always include matching `<case_tag>` and `<case_tag>_reversed` rows to populate `batch_pair_evaluation.csv`):

```csv
case_tag,archetype,target_csv,chaser_csv,t0,t1,dt_min,enabled
athena_luch,Adversarial_GEO_Stalker,ATHENA_FIDUS.csv,LUCH_OLYMP2017.csv,2017-10-10T00:00:00Z,2018-01-17T00:00:00Z,15,1
athena_luch_reversed,Adversarial_GEO_Stalker_Reversed,LUCH_OLYMP2017.csv,ATHENA_FIDUS.csv,2017-10-10T00:00:00Z,2018-01-17T00:00:00Z,15,1
athena_paksat,Innocent_GEO_Adjacent_Slot,PAKSAT_1R.csv,ATHENA_FIDUS.csv,2017-10-10T00:00:00Z,2018-01-17T00:00:00Z,15,1
athena_paksat_reversed,Innocent_GEO_Adjacent_Slot,ATHENA_FIDUS.csv,PAKSAT_1R.csv,2017-10-10T00:00:00Z,2018-01-17T00:00:00Z,15,1
iceyex36_cosmos2612,Adversarial_LEO_Stalker,ICEYE_X36.csv,COSMOS_2612.csv,2026-09-16T00:00:00Z,2026-11-03T00:00:00Z,1,1
iceyex36_cosmos2612_reversed,Adversarial_LEO_Stalker_Reversed,COSMOS_2612.csv,ICEYE_X36.csv,2026-09-16T00:00:00Z,2026-11-03T00:00:00Z,1,1
```

| Column | Required Type | Description & Validation Rules |
| :--- | :--- | :--- |
| `case_tag` | Unique string | Identifier used for `cache_stage1/obs_<case_tag>.mat` and all output tables. Use filename-safe characters (letters, digits, underscores). Duplicate `case_tag` values among enabled rows abort early. |
| `archetype` | String | Ground-truth behavioral category (e.g., `Adversarial_GEO_Stalker`, `Adversarial_LEO_Stalker`, `Innocent_GEO_Adjacent_Slot`, `Inclined_GEO_Nodal_Crossing`, `GEO_Drift_Flyby`, `Cooperative_GEO_Servicing`, `Innocent_LEO_Formation_Flying`, `Innocent_LEO_Brief_Flyby`, `Innocent_LEO_Different_Orbit`). |
| `target_csv`, `chaser_csv` | String | Space-Track GP CSVs (resolved directly if path exists; otherwise relative to `data_csv/`). Download with a $\pm 15$-day buffer around `[t0, t1]` so edge interpolation and pre-window Target clustering are clean. |
| `t0`, `t1` | ISO-8601 UTC | Analysis window start and end timestamps (standardized to UTC via `parse_utc_datetime`). Cap 1-minute LEO windows at $\le 50\text{ days}$ on 16 GB RAM consumer hardware (or $\le 60\text{ days}$ / reduced `n_mc` depending on available memory). |
| `dt_min` | Numeric ($\text{min}$) | Stage 1 sampling cadence: standardize on **`15`** for GEO, **`5`** for MEO, and **`1`** for LEO (15-min LEO cadence severely aliases fast passes). |
| `enabled` | `1` / `0` (logical) | Set to `1` to include the pair or `0` to stage future pairs without triggering missing-CSV errors. |

##### Batch Configuration Switches (Section 0 of `run_batch_pairs.m`)

| Variable / Switch | Default | Effect |
| :--- | :--- | :--- |
| `MANIFEST_FILE`, `CSV_DIR`, `STAGE1_CACHE_DIR`, `RESULTS_DIR` | `'pairs_manifest.csv'`, `'data_csv'`, `'cache_stage1'`, `'results'` | Input manifest, CSV search directory, Stage 1 cache folder, and output directory (auto-created if missing). |
| `sw.RUN_STAGE1` | `false` | `false`: run Stage 1 only when `cache_stage1/obs_<case_tag>.mat` is missing. `true`: force-recompute Stage 1 for every enabled pair. |
| `sw.RUN_STAGE1_AUDIT` | `false` | Print Stage 1 summary and per-interval CDM audit diagnostics during the batch. |
| `sw.REBUILD_MC` | `false` | Forwarded to `prototyping_loop.m` (in isolated `BATCH_MODE`, `mc` is built fresh per pair whenever Stage 2 needs it). |
| `sw.RUN_MC_SANDBOX` | `true` | Execute Section 4A 12 canonical 1-line formulas + 95% CIs and export `results/batch_mc_formulas.csv`. |
| `sw.RUN_PROTOTYPE_SCORER` | `true` | Execute Section 4B `score_rpo_prototype` and export `results/batch_summary.csv`. |
| `sw.RUN_SENSITIVITY_SWEEP` | `true` | Execute Section 4C 54-config discrete sensitivity sweep and populate min/max sensitivity columns in `batch_summary.csv`. |
| `sw.RUN_COORBITAL_PERSISTENCE` | `true` | Execute Section 4D `score_coorbital_persistence` and populate the 9 3D `persist_*` columns plus the 5 GEO 2D slot & mutual-plane columns (`geo_slot_*`, `mutual_plane_deg`) in `batch_summary.csv` and `batch_pair_evaluation.csv`. |

##### Output Files (`results/`)

At completion, `run_batch_pairs.m` prints a compact 10-column preview table to the Command Window (`case_tag`, `archetype`, `regime`, `min_range_km`, `persist_P_sym`, `persist_tier`, `geo_slot_P_sym`, `geo_slot_tier`, `mutual_plane_deg`, `flag_active_maintenance`) and saves up to five files in `results/`:

1. **`results/batch_summary.csv`** *(1 row per succeeded pair $\times$ **60 columns**)*
   * **Metadata & Coverage (5):** `case_tag`, `archetype`, `regime`, `confirmed_pct`, `confirmed_days`
   * **Space Safety / Dangerousness (8):** `min_range_km`, `min_range_ci_lo`, `min_range_ci_hi`, `min_d_mahal_sigma`, `peak_pc` *(CDM-only; `NaN` on TLE-only runs)*, `time_inside_3sigma_hr`, `time_inside_R_safe_hr`, `peak_leaky_exposure_hr`
   * **Hostility / Shadowing Episode & Class Counts (10):** `n_tgt_ep`, `n_tgt_sig_ep`, `n_chs_ep`, `n_nearby_chs_ep`, `n_reactive`, `n_approach`, `n_sustainment`, `n_departure`, `n_neutral`, `n_hostile`
   * **Hostility / Shadowing Rates, Shares, Coincidence, Dwell & Flags (11):** `hostile_ep_per_30d`, `weighted_pts_per_30d`, `hostile_share_nearby`, `tgt_resp_frac`, `excess_reactive_per_30d`, `binom_p_value`, `dwell_slot_frac`, `dwell_prox_frac`, `flag_sustained_presence`, `flag_active_maintenance`, `flag_elevated_reactivity`
   * **Stage 2C Sensitivity Bands & Timing (5):** `sens_hostile_30d_min`, `sens_hostile_30d_max`, `sens_hostile_share_min`, `sens_hostile_share_max`, `runtime_sec`
   * **Promoted Stage 2B Diagnostics (7, cols 40–46):** `peak_pc_upper_bound`, `hostile_ep_per_30d_in_prox`, `p_coinc`, `expected_reactive`, `n_tgt_causal_elig`, `dwell_prox_hr`, `peak_roll_dwell_prox_hr`
   * **Stage 2D Universal 3D Co-Orbital Persistence (9, cols 47–55):** `persist_P_sym`, `persist_P_sym_ci_lo`, `persist_P_sym_ci_hi`, `persist_tier`, `persist_f_prox_roll`, `persist_f_slot_roll`, `persist_c_roll`, `persist_r_harm_soft_km`, `persist_orbits_prox`
   * **Stage 2D GEO 2D Slot Companion & Plane Angle (5, cols 56–60):** `geo_slot_P_sym`, `geo_slot_P_sym_ci_lo`, `geo_slot_P_sym_ci_hi`, `geo_slot_tier`, `mutual_plane_deg`
2. **`results/batch_pair_evaluation.csv`** *(automated Forward-vs.-Reversed reconciliation — 1 row per matched pair $\times$ **20 columns**)*
   * Columns: `base_pair`, `archetype`, `regime`, `min_range_km`, `min_d_mahal_sigma`, `persist_P_sym`, `persist_sym_err`, `persist_tier`, `fwd_hostile_30d`, `rev_hostile_30d`, `delta_hostile_30d`, `fwd_share`, `rev_share`, `delta_share`, `fwd_flag_maint`, `rev_flag_maint`, `geo_slot_P_sym`, `geo_slot_sym_err`, `geo_slot_tier`, `mutual_plane_deg`.
   * Verifies exact 3D and GEO 2D `P_sym` symmetry (`persist_sym_err == 0`, `geo_slot_sym_err == 0`) and summarizes directional maneuver asymmetry automatically.
3. **`results/batch_mc_formulas.csv`** *(long-format Stage 2A output — 1 row per `(pair, formula)` $\times$ **12 columns**)*
   * Columns: `case_tag`, `archetype`, `regime`, `R_slot_km`, `R_prox_km`, `W_roll_days`, `formula`, `det`, `ci_lo`, `ci_hi`, `rel_ci_half_pct`, `valid_draw_frac`.
   * Uses 12 canonical formula labels across all regimes and pairs; adapts automatically to any Section 4A edits.
4. **`results/batch_errors.csv`** *(written only if one or more pairs fail)*
   * Columns: `case_tag`, `archetype`, `error_id`, `message`.
5. **`results/batch_full_results.mat`** *(complete lossless MATLAB archive)*
   * Contains `summary_tbl`, `pair_eval_tbl`, `mc_long_tbl`, `error_tbl`, `sw`, and the struct array `pair_details` with fields `case_tag`, `archetype`, `res` (full `score_rpo_prototype` output including every pair's 23-column `audit_table` and full `safety.ci95`), `mc_results`, `sens_tbl` (full 54-row sensitivity table), and `extra_scores` (including `extra_scores.coorbital_persistence`).
   * Quick post-run inspection example:
     ```matlab
     S = load('results/batch_full_results.mat');
     idx = find(string({S.pair_details.case_tag}) == "athena_luch", 1);
     disp(S.pair_details(idx).res.shadowing.audit_table);          % 23-column episode audit
     disp(S.pair_details(idx).extra_scores.coorbital_persistence); % Full 3D + GEO 2D persistence struct + ci95
     ```

##### Summary: Extending Formulas & Scorers Across Batch Runs

| Modification | Edit `prototyping_loop.m`? | Edit `run_batch_pairs.m`? | Where Output Appears |
| :--- | :--- | :--- | :--- |
| Add / edit / delete a 1-liner (Section 4A) | Yes (2-line `'Label', @(s)` entry) | **No** | `batch_mc_formulas.csv` & `pair_details(k).mc_results` |
| Add / remove a 1-liner category (`groups`) | Yes (1 cell array + 1 row in `groups`) | **No** | `batch_mc_formulas.csv` & `pair_details(k).mc_results` |
| Tune `cfg_base` / `cfg_pers` weights or thresholds (4B / 4D) | Yes | **No** | `batch_summary.csv`, `batch_pair_evaluation.csv` & `pair_details` |
| Add a new complex scorer (Section 4E) & archive full output | Yes (Section 12 hooks + `extra_scores.<name> = res_my`) | **No** | `pair_details(k).extra_scores.<name>` in `batch_full_results.mat` |
| Export new complex scorer scalars to flat CSV | No | **Yes** (append columns in `summary_vars` & `pack_summary_row`) | `batch_summary.csv` |

---

### Experimental Validation & Computational Performance (20-Pair Benchmark)

The toolbox was validated across **20 distinct real-world satellite pairs** (**14 GEO, 6 LEO**) executed in both Forward and Reversed Target/Chaser orientations (**40 directed runs**, each with 1,000 correlated Monte Carlo realizations and a 54-configuration discrete sensitivity sweep). The benchmark spans **4 major spacefaring blocs** (Europe, Russia, China, USA) and **11 behavioral archetypes** (GEO and LEO inspectors, inclined GEO co-habitation, cooperative commercial servicing, GEO docking, benign adjacent GEO neighbors, benign close LEO formation flying, brief GEO and LEO flybys, and unrelated orbits).

All **40/40 directed runs** completed with zero failures on a standard consumer laptop (**16 GB RAM**) in **44.6 minutes** from scratch:

| Pipeline Stage | GEO (`15 min` cadence, 28–122 days, 28 runs) | LEO (`1 min` cadence, 28–48 days, 12 runs) | Share of Total Runtime |
| :--- | :--- | :--- | :--- |
| **Stage 1** (Orbital reconstruction & CDM) | `23.4 s` / run | `80.2 s` / run | `60.4%` (`26.9 min`) |
| **Stage 2** (1,000 MC runs + 54-config sweep + persistence) | `18.4 s` / run | `45.3 s` / run | `39.6%` (`17.7 min`) |
| **Total Run (From Scratch)** | **`41.8 s` / run** | **`125.5 s` / run** | **`100%` (`44.6 min`)** |

Once Stage 1 `.mat` caches are written to disk, interactive Stage 2 scoring without the 54-configuration sweep runs in milliseconds, enabling transparent independent verification on standard consumer hardware accessible to small states, NGOs, and UN bodies.

---

### Technical & Astrodynamic Implementation Notes

#### 4. Directional Minimum Detectable $\Delta V$ (MDV)
* **In-track burns ($\Delta a \neq 0$):** Even a $0.02\text{--}0.05\text{ m/s}$ GEO burn produces $\sim 550\text{--}1370\text{ m}$ of $\Delta a$ and $\sim 5\text{--}13\text{ km/day}$ of secular along-track drift, making it reliably detectable.
* **Radial / Cross-track burns ($\Delta a \approx 0$):** A $0.02\text{ m/s}$ non-tangential GEO burn produces only $\sim 270\text{ m}$ of displacement (below public TLE noise); reliable non-tangential GEO detection begins around $\sim 0.10\text{--}0.25\text{ m/s}$. Purely radial/cross-track burns on sub-orbit spans therefore appear `NEUTRAL`, which is physically unavoidable with public TLEs.

#### 5. Using `obs.confirmed_mask` vs. `post_maneuver_flag`
* **`obs.confirmed_mask` (`~rel.unobserved_transfer`):** Primary mask for confirmed closest-approach, dwell, persistence, and exposure metrics; excludes only non-intersecting transfer bridges.
* **`post_maneuver_flag`:** Informational marker indicating that *either* Target or Chaser maneuvered within the preceding 1–2 intervals. Can cover $> 70\%$ of active GEO timelines—do **not** use it as a hard exclusion mask.

#### 6. Regime-Specific Notes
* **GEO:** Never plot or assert on raw `RAAN`, `omega`, or `true_anomaly` for near-circular equatorial payloads ($e \approx 0, i \approx 0$); use `r_icrf`, `v_icrf`, `mee`, or `truelon`.
* **LEO:** Below $\sim 500\text{ km}$, geomagnetic storms can induce $10\text{--}50\text{ km/day}$ of unmodeled drag (making linear CW $\sigma_a\Delta t$ noise floors a conservative lower bound during high solar activity). Raise `da_maneuver_thresh` or tighten `cdm_false_alarm_rate` as needed. On pure cross-track LEO burns, orbits cross $\sim 30$ times/day (`burn_time_ambiguous == true`).
* **Retrograde Equatorial Singularity ($i = 180^\circ$):** `cart2mee_vec` uses posigrade MEE (singular only at $i = 180^\circ$; polar and sun-synchronous orbits are completely well-conditioned).