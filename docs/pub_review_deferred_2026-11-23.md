# Deferred-Item Pass: mmrmlm (18-mmrm-vs-lm-simple)
*2026-11-23 12:50 PST*

Source log: `docs/pub_review_remediation_2026-08-20.md` (answering
`docs/pub_review_whitepaper_2026-08-16.md`). It is the only
`pub_review_remediation_*` log in the workspace. The later referee
pass (`analysis/report/referee-remediation-log-2026-11-17.md`) is
used as evidence of later work, not as a second inventory; its
still-open items are carried into section 5. All November work,
including that pass, is uncommitted in the working tree, so
RESOLVED-SINCE rows cite files and that log rather than a commit.
Commits since 2026-08-20 (`e61b9ba`, `01b1c9a`, `c39e683`,
`d036ca3`, `83b8c73`, `ca1826f`) were checked; none resolves a
deferred item except `d036ca3` (partial, row 8).

## 1. Inventory

Compound bullets in the August log are split so that each row has
one class.

| # | Item (August Deferred bullet) | Class |
|---|---|---|
| 1 | Kenward-Roger small-sample correction, Setting 1 | RESOLVED-SINCE |
| 2 | Kenward-Roger correction, Setting 2 (random slopes) | AUTHOR-DECISION |
| 3 | Implement cLDA (Setting 3) | AUTHOR-DECISION |
| 4 | Minor 11a: cite ICH E9(R1) | RESOLVED-SINCE |
| 5 | Minor 11b: cite Twisk et al. (2018) | DO-NOW (done) |
| 6 | Minor 3: Table 2 `se_ratio` repeated on both rows | DO-NOW (done) |
| 7 | Minor 5: Figure 2 `scales = "free"` | NO-LONGER-APPLIES |
| 8 | Minor 10: duplicate figure and cache trees | AUTHOR-DECISION |
| 9 | Session info from the simulation run, in the container | LONG-RUN |

Evidence for the non-DO-NOW rows:

- Row 1: `sim_prepost_inference()` in `R/sim_kernels.R`, the
  `smalln` block of `analysis/scripts/run_simulations.R`,
  `analysis/data/derived_data/sim_results_prepost_smalln.rds`, and
  Table 3 / "Setting 1 add-on: small-sample inference" in
  `analysis/report/report.Rmd` (`mmrm::mmrm` with Kenward-Roger at
  10, 15, 30 per arm). Referee log 2026-11-17, item M5.
- Row 4: `ich2019e9r1` exists in `analysis/report/references.bib`
  and is cited in Introduction, "Modern MMRM practice". Referee log
  2026-11-17, "Missing and questionable references".
- Row 7: `grep scales report.Rmd` returns nothing. Figure 2
  (`fig-se-comparison`) is now a single-panel boxplot of the paired
  MMRM/ANCOVA SE ratio by scenario (referee log 2026-11-17, minor
  10), so the faceting the whitepaper criticized no longer exists.
- Row 8: `d036ca3` untracked `analysis/report/cache/` only. Root
  `cache/` (27 files), root `figure/` (3 PDFs) and the nested
  `analysis/report/report_files/report_files/figure-latex/` remain
  tracked (`git ls-files`).

## 2. Done now

- **Row 6, Table 2 SE ratio once per scenario.** `[verified]`.
  `table-three-tp` chunk now blanks `se_ratio` on the second method
  row within each `sigma_b`; the `se_ratios` object feeding Headline
  findings is unchanged. The caption now defines the column as the
  ratio of mean model-based SEs. Before editing, I checked that this
  ratio-of-means and the mean paired ratio cited in the prose agree
  to three decimals (0.994, 0.997, 1.000 for both, computed from
  `sim_results_three_tp.rds`), so the prose reference to Table 2 is
  consistent. Rendered `report.tex` lines 827-832 show the ratio on
  the first row only. File: `analysis/report/report.Rmd`.
- **Row 5, Twisk et al. (2018).** `[verified]`. Entry
  `twisk2018different` added to `analysis/report/references.bib` from
  the Crossref record for doi 10.1016/j.conctc.2018.03.008
  (Contemporary Clinical Trials Communications 10:80-85; six authors,
  initials only as Crossref gives them; British title spelling kept
  as published). Cited for topic only, one sentence after
  `@coffman2016condition` in Introduction. Rendered reference list
  includes it (`report.tex` line 1417).
- **Row 9, preparatory part.** `[applied, parse-checked only]`.
  `analysis/scripts/run_simulations.R` now writes
  `analysis/data/derived_data/sim_session_info.txt` (timestamp,
  blocks run, `n_sims`, `sessionInfo()`) at the end of each run. It
  takes effect on the next run only; no output was regenerated. The
  script parses (`parse()`); it was not executed.

Verification run after all edits:

- `Rscript -e "pkgload::load_all('.'); tinytest::run_test_dir('inst/tinytest')"`:
  20 of 20 pass.
- `bash tools/render.sh analysis/report/report.Rmd`: all 31 chunks
  ran, `Output created: report.pdf`, staged as
  `analysis/report/share/report-2026-11-23-1250-ca1826f-wip.pdf`
  with a `share/MANIFEST.md` row. One benign LaTeX float warning.
  This is also the first render since the 2026-11-17 referee
  revision, which closes that log's "Render" deferred item (Table 3
  and the new Figure 2 compile).

## 3. Long runs

- **Row 9: rerun simulations inside the pinned container and record
  the session.**
  Commands, from the inner repo root:

  ```
  make r
  Rscript -e "renv::install('mmrm'); renv::snapshot()"
  Rscript analysis/scripts/run_simulations.R
  ```

  Estimated time: a timed trial of 50 replications gave 1.05 s
  (Setting 1, one scenario) and 0.90 s (Setting 2, one scenario) on
  the loaded host, extrapolating to about 6.3 min for Setting 1 and
  1.8 min for Setting 2. The small-sample block took about 4 CPU
  minutes (31 min wall on a heavily loaded host) per the 2026-11-17
  log. Total roughly 12 to 15 min unloaded; Settings 1 and 2 must run
  in one session because they share one RNG stream. Afterwards:
  compare the new `.rds` files with the shipped ones (bitwise
  identity is plausible but not assured across `nlme` versions);
  re-render (all manuscript numbers are inline R, so tables and
  prose follow automatically); and rewrite the Reproducibility
  paragraph to say the run was done in the container and to point
  to `sim_session_info.txt`, optionally adding an appendix chunk that
  prints it.

## 4. Author decisions

- **Row 2, Kenward-Roger for Setting 2.** Options: (a) leave as
  Future research item 7, as now; (b) add a KR arm via `pbkrtest` on
  an `lme4` refit, or `mmrm` with a structured covariance matching
  the random-slopes model. Evidence: Setting 2's point estimates are
  identical by the Zyskind argument and the summary-statistic method
  already has an exact $t_{n-2}$ reference, so a KR arm changes only
  the random-slopes interval. Recommendation: (a); the scientific
  payoff is small relative to a new kernel and grid.
- **Row 3, cLDA (Setting 3).** Options: implement `sim_clda()` with
  missing baselines, or keep the current literature-only framing.
  Evidence: the manuscript is consistently rescoped to two settings
  and Condition 3 is labeled "not simulated here". Recommendation:
  keep the rescoped framing for this paper; cLDA with missing
  baselines is a separate study.
- **Row 8, byproduct trees.** Untracking needs staging, which this
  pass may not do. Suggested commands: `git rm -r --cached cache
  figure analysis/report/report_files/report_files`, then add
  `/cache/`, `/figure/` and `analysis/report/report_files/` to
  `.gitignore`. Note that today's render through `tools/render.sh`
  rewrote both `report_files/figure-latex/` and the nested
  `report_files/report_files/figure-latex/`, so the nesting is
  produced by the render path itself (inferred: pandoc's
  `--extract-media report_files` run from the report directory),
  not by a stray old render. Recommendation: untrack and ignore all
  three; fixing the nesting belongs in the vendored zzcollab
  wrapper, not here.
- **Title change from the 2026-11-17 pass** ("When Do Joint and
  Random-Effects Models Reduce to Fixed-Effect Alternatives? ...")
  was flagged there for author veto; still pending.

## 5. New issues found

- **False reproducibility sentence (fixed).** `[verified by
  render]`. The Reproducibility section said the R and package
  versions "are recorded in `renv.lock`". The lockfile pins R 4.6.0
  and `nlme` 3.1-169 and has no `mmrm` entry, while the host now
  runs R 4.6.2, `nlme` 3.1.171 and `mmrm` 0.3.19; the versions used
  for the August run were never recorded. The paragraph now states
  this and what exact reproduction requires.
- **Whitepaper minor 6 was only partly fixed in August (fixed
  now).** `[verified by tests and render]`. `results-prepost` and
  `table-smalln` still used a bare `3` as the coverage target; both
  now use a named `gamma_true_prepost`.
- **Table number formatting (not fixed).** `round()` drops trailing
  zeros, so Tables 1 and 2 show entries such as `0.89 (0.002)` and an
  SE ratio of `1`. Use `sprintf('%.3f', ...)` or
  `formatC(..., format = 'f', digits = 3)` in the table chunks.
- **Byproduct `analysis/report/report.log`** is left untracked by
  the render; add it to `.gitignore`.
- **Open items carried from the 2026-11-17 referee log** (not in the
  August log): Frost, Kenward, and Fox (2008) equation numbers 6 and
  8 and "standard errors are very similar" unchecked against the
  paper; Senn et al. (2000) compound-symmetry claim unchecked;
  `mmrm` missing from `renv.lock` (see section 3); `sim_prepost()`
  roxygen still describes the old cell-means fit; FDA 2023
  covariate-adjustment guidance not added.
- **Whitepaper items neither fixed nor deferred in August:** minor 2
  (Frost homogeneity condition) and minor 4 (`n_valid` not shown)
  are now resolved (condition removed per the 2026-11-17 log; "N
  excluded" columns in Tables 1 to 3). The (c)-tier "worked
  real-data or realistic synthetic example" was never addressed and
  remains an author choice.

Files changed in this pass: `analysis/report/report.Rmd`,
`analysis/report/references.bib`,
`analysis/scripts/run_simulations.R`, and render outputs
(`analysis/report/report.pdf`, `report.tex`, `report_files/**`,
`share/MANIFEST.md`, new `share/report-2026-11-23-1250-ca1826f-wip.pdf`,
untracked `report.log`). Nothing was staged or committed.
