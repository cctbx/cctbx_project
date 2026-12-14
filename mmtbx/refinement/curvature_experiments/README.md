# Curvature experiments

Analysis scripts behind the study of second derivatives (curvatures) of
the maximum-likelihood (ML) target for reciprocal-space refinement. They
derive and check the curvature formulas, measure the resulting matrices
and run refinement trials with curvature-based steps. They are research
scripts, not tests: nothing here is registered in `run_tests.py`. Five
pieces that later stages or the document depend on have regression tests
in `mmtbx/regression/`: the per-atom block calculator of
`stage2/atom_blocks.py` (`tst_curvature_experiments_atom_blocks.py`),
the data u-block assembly of `stage3/adp_occ.py`
(`tst_curvature_experiments_adp_occ.py`), the occupancy
variables, bounds and group-sum constraints of `stage5/occ_groups.py`
(`tst_curvature_experiments_occ_groups.py`), the joint target, matrix
assembly and trial machinery with occupancies of `stage5/joint_trials.py`
(`tst_curvature_experiments_joint_trials.py`) and the safeguarded
solvers of `stage5/joint_solvers.py`
(`tst_curvature_experiments_joint_solvers.py`).

## Running

Run every script with the dispatcher of this checkout's build, from an
empty working directory. Outputs (`.out` text, `.json` traces) are
written to the current directory.

```sh
mkdir -p /tmp/curv && cd /tmp/curv
<root>/build/bin/libtbx.python \
  <root>/modules/cctbx_project/mmtbx/refinement/curvature_experiments/stage2/atom_blocks.py
```

Requirements:

- numpy for all scripts; scipy for `newton_check.py`, the four Rice and
  intensity-likelihood scripts of stage 1, `b_only_check.py` and
  `restrained_trials.py`.
- The curvature code of the `feature/add_curvatures` branch
  (`mmtbx.refinement.curvatures`, the joint and scaled calculators).
- `phenix_regression` for the four real-data structures of stage 4
  (`small_set.py`, `restrained_trials.py`, `b_only_check.py`,
  `gen_trials.py`).
- A Phenix installation for the scripts that use phenix.refine's weight
  rule (`combined.py`, `restrained_trials.py`, `b_only_check.py`):
  `mmtbx.refinement.weights` shakes the sites with
  `phenix.refinement.memory_eraser`.

The 1yjp scripts use the model in `iotbx/regression/data` and the
fixtures of `mmtbx/regression/tst_refinement_curvatures.py` and
`tst_mmtbx_refinement_wrappers_1.py`.

## Run order

Stages 1 to 4 build on each other in the order below. Within a stage
the scripts are independent unless a note says otherwise. Times are for
one run on a busy laptop.

**Preliminary minimizer experiments.** 1yjp with synthetic data and no
restraints: does a curvature diagonal or a Newton-type step help the
L-BFGS family? These came first and do not depend on the stages.

| Script | What it does | Time |
|---|---|---|
| `h0_xyz.py` | Coordinate refinement: L-BFGS-B and plain L-BFGS, with and without scaling by the Gauss-Newton diagonal, and with that diagonal as the starting inverse Hessian. Options select wide B values, shake size, floored diagonals and disabled convergence tests. | 2 min per run |
| `h0_bq.py` | The same comparison for B-only (`--b`) and occupancy-only (`--q`) refinement. | 1-2 min per run |
| `h0_xyzb.py` | Joint coordinate and B refinement against the two-step loop, with scaled variables. | 2 min |
| `newton_check.py` | Why the diagonal fails with wide B, and damped Gauss-Newton and Levenberg-Marquardt steps with the full matrix. Reads the `h0_xyz.py --b-spread` trace from the working directory if present. | 1 min |
| `newton_exact_step.py` | Gauss-Newton matrix against the exact Hessian from finite differences, and one exact Newton step. | 30 s |
| `rate_report.py` | Rates and fixed-budget values from `h0_xyz.py` traces given on the command line. | 1 s |

**Stage 1: one reflection.** Curvature of the amplitude and intensity
likelihoods as a function of a single calculated structure factor.

| Script | What it does | Time |
|---|---|---|
| `bessel_check.py` | Accuracy of scitbx's I1/I0 ratio and its derivative against a log-space power series. | 1 s |
| `mprime_asymptotic.py` | Large-argument expansion of the derivative of I1/I0 and the accuracy of both branches. | 4 s |
| `rice_per_reflection.py` | Observed, expected (Fisher) and phase-direction curvature of the Rice and centric amplitude likelihoods against signal strength. | 2 s |
| `rice_fisher_mc.py` | Monte Carlo Fisher information of the Rice likelihood against the constant D²/V. | 5 s |
| `mli_per_reflection.py` | servalcat's squared-score curvature for the intensity likelihood against the exact and expected values. | 8 s |
| `mli_closed_form.py` | Closed-form derivatives of the intensity likelihood, checked by quadrature. Imports the two scripts above. | 1 s |
| `fixture_stats.py` | Per-reflection statistics of the ML target on the 1yjp test fixture. | 3 s |

**Stage 2: one atom and pairs of atoms.** The data part of the Hessian.

| Script | What it does | Time |
|---|---|---|
| `fc_derivatives_fd.py` | First and second derivatives of one atom's structure-factor contribution in x, B and q, against direct summation and finite differences. | 5 s |
| `atom_blocks.py` | The 5×5 per-atom block (x, y, z, B, q), data and model terms, against finite differences of Phenix's gradient. Used by later stages. | 5 s |
| `atom_coupling.py` | Blocks between atoms, their phase average, and how the coupling decays with distance. | 7 s |
| `code_formulas.py` | The per-atom curvature formulas of Phenix, servalcat and the intensity-target branch against the exact block. | 5 s |

**Stage 3: restraints and the combined matrix.**

| Script | What it does | Time |
|---|---|---|
| `restraint_blocks.py` | Hessian of each geometry restraint type, Gauss-Newton and exact, against finite differences of cctbx's gradients. | 7 s |
| `assembly.py` | Assembles the full geometry Hessian including symmetry copies; sparsity, null space and conditioning. | 7 s |
| `adp_occ.py` | Hessian of the isotropic ADP restraints and the occupancy constraints. | 10 s |
| `combined.py` | Checks that the branch reproduces phenix.refine's weighted target and gradient, then checks the combined data-plus-restraint matrix. | 10 s |

**Stage 4: measurements and refinement trials.**

| Script | What it does | Time |
|---|---|---|
| `wideb.py` | Conditioning of the combined matrix on 1yjp as the spread of B values grows, at the true and a shaken model. | 20 s |
| `small_set.py` | The same measurements on four real structures (1yjo, 1akg, 3jqh, 1d56). Defines that structure set. | 9 min |
| `gen_tables.py` | LaTeX table rows from the `wideb` and `small_set` outputs in the working directory. | 1 s |
| `restrained_trials.py` | Restrained refinement of the four structures from shaken starts: today's L-BFGS-B against scaled L-BFGS, damped Gauss-Newton and servalcat's step, with Phenix's or servalcat's weight. `--smoke` runs one short macro-cycle; `--structures=`, `--variants=` and `--starts=` select a subset. | 40 s with `--smoke` on 1yjo; about 2 h for the full set |
| `b_only_check.py` | Shows that the deposited model is not the minimum of the target, which is why the trials measure distances to a converged reference. | 45 s |
| `gen_trials.py` | LaTeX table rows and a summary from `restrained_trials.py` json files given on the command line. | 5 s |

**Stage 5: restrained joint refinement with occupancies.** Review item R1
(`curvature_review_R1_plan.md` in the tree root). Experiments on the
four structures of stage 4, with `restrained_trials.py` left untouched
so that its stored results stay comparable.

| Script | What it does | Time |
|---|---|---|
| `occ_groups.py` | Occupancy variables: waters and alternate-conformer groups from a hierarchy, the placement of atoms on shared variables, box bounds with the 1/s cap for atoms stored as general positions on symmetry elements, the augmented-Lagrangian group-sum terms with servalcat's multiplier update, the Euclidean projection onto box and sum, constrained stationarity measures, Phenix's elimination map as the cross-check, and perturbed starts. A module used by the stage 5 scripts; no output of its own. | - |
| `joint_trials.py` | The restrained joint target of stage 4 over (sites, u_iso, q) with the occupancy variables and the augmented-Lagrangian terms, the data gradient from the target functor's packed gradient unpacked per scatterer by its flags, the Gauss-Newton matrices with the occupancy columns reduced by the placement, and the coupling levels of the sparse forms (q-q full/group/diag, x-q and u-q full/conformer/atom/none; the sparse forms are not positive semidefinite by construction). Also the positive semidefinite `partition` comparator, the schedules (joint; x-u then q; sequential), the block calculators, the shift limits, the inner and outer stopping rules, the final repair reported before and after, the reference solution and the starts cached with a provenance record, the metrics and the cell driver. Steps 2 to 4 of the R1 plan. `--smoke` runs one short macro-cycle of every default cell; `--structures=`, `--cells=`, `--starts=`, `--infeasible`, `--budget=` (evaluations pooled over a cell) and `--out=` select the runs; `--q-solvers=`, `--q-prefix=` and `--q-budget=` run the isolated q-solver comparison from one x-u checkpoint per start (`--q-checkpoints=` reuses the prefix records saved by an earlier job); `--ref-macro-cycles=` sets the reference's macro-cycle budget (part of its cache provenance); `--until-converged` runs every cell under the reference's convergence rule until it passes or the macro-cycle or evaluation limit censors it; `--kappa=`, `--lbfgs-iterations=` and `--lbfgs-tol=` (the L-BFGS-B blocks also stop at the matrix solvers' inner measure) set the protocol, which every result record carries together with the setup policy (every run in a fresh model and fmodel, so that the fit at its start depends on the start alone). The weights are the reference's; scales, multipliers and pair lists are re-estimated per macro-cycle. | minutes with `--smoke` on 1yjo |
| `joint_solvers.py` | The safeguarded solvers of the trials: the conjugate-gradient solve with curvature, near-zero and nonfinite detection and a status (stage 4's routine returns an uphill step from an indefinite matrix), the damped solve by Cholesky attempts with a diagonal floor and a degeneracy status, the acceptance test on the displacement after clipping and box projection, restoration of a rejected trial, the inner stopping measure, the diagnostics counters and the cycle drivers. Matrices as numpy arrays; no output of its own. | - |
