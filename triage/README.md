# Which patches merit a second look?

Geometric checks can rule out an intersection or a bad fit, yet a plausible surface can still land on the wrong layer. This optional module ranks **already reviewable** proposals within a scroll. It never approves a patch. Do not change or remove any geometric veto. Check the actual scan and neighbouring turns.

## Test

This retrospective analysis reuses the neighboring-winding study's fixed openings. The 100 µm criterion, size range and outcome are described in [PLAN.md](PLAN.md). Only the logistic model is fitted here. Each of three evaluation folds uses two whole scrolls for fitting (360 problems), holding out the other scroll (180 problems) for ranking. Inputs are eleven observable properties of the masked fit. The withheld coordinates are used for the outcome only. The original geometry solver's development included two other turns of PHerc0139. These are exploratory comparisons on three specimens, with dependence between nearby openings.

Out of 540 masked repairs, 233 passed the original geometric and guide checks. Fifty-one of these deviate from the hidden trace by more than 100 µm at one or more sites along the reference normal. With extra attention available for one quarter of the proposals per scroll (rounded up), how many of those 51 cases would be inspected first?

| Scroll | Offered | Large discrepancy | Priority slots | Model captures | Iterations first | Random expectation |
|---|---:|---:|---:|---:|---:|---:|
| PHerc0139 | 67 | 19 | 17 | 11 | 9 | 4.82 |
| PHerc0172 | 125 | 10 | 32 | 10 | 8 | 2.56 |
| PHerc1667 | 41 | 22 | 11 | 10 | 11 | 5.90 |
| Total | 233 | 51 | 60 | 31 | 28 | 13.28 |

The strongest single cue (descending iteration count) beat the learned order on PHerc1667. Other single cues captured 24 (angle), 23 (edge) and 16 (weak guide support). **Twenty problem cases remain outside the first 60.** A positive score is a relative ranking signal. Scores are uncalibrated, depend on the solver and cannot certify physical sheet identity, recovered ink, or expert time saved.

**Current export check.** A [separate replay](../evidence/README.md#replaying-the-current-exporter) removed one PHerc0139 proposal, leaving 66, 125 and 41 offers. Restricting the same out-of-fold scores to these 232 proposals without refitting left 51 large discrepancies, 60 priority slots and the same capture counts for every ordering. The random expectation changes to 13.36. The table above and stored metrics retain the original study population.

**Could a quick CT read help?** In a [one-block comparison](block/README.md) on those 232 copies, ranking by local intensity caught only 10 of the 51 cases in 60 slots. Averaging the CT and held-out model ranks caught 23. We kept this unsuccessful alternative out of the inspection command.

## Usage

With NumPy available, run `python study.py` to repeat every fold, compare the result with [metrics.json](metrics.json), all 540 [out-of-fold scores](out_of_fold.csv) and the final [deployment model](model.json). `--write` deliberately regenerates those three files; the program checks both input CSV digests first. The model used at inference was refit on all 540 examples. Reported metrics use only held-out predictions. All measurements, including the pre-filter results, are in the JSON file.

The final repair release added 900 `half` control rows to `crossings.csv` after this analysis was frozen. The extended file SHA-256 is `5410d9fbaf9934eedcfbbf3518e796ea2c21918dfbc89a062b8343cf563b9300`. The study verifies that removing only those rows yields the exact original digest in the plan before reading any outcomes. No new training or evaluation cases are introduced.

`python priority.py --step-um 187.24 patch-a.json patch-b.json` consumes JSON reports from the accompanying `repair.py`. The spacing is the physical distance between **mesh samples**, in micrometres. Use the same solver settings, specimen and physical scale within a ranking batch. The studied sizes are 341–529 masked sites, with nominal grid spacing 144–187 µm. Treat new shapes as unvalidated. The current command excludes panels, CT fits, deliberately selected measured refits and reports without the new same-chart check. Each positive contribution indicates a term that raised the score relative to the fitted intercept; correlated inputs make these terms non-causal. A feature beyond the observed range is listed.

The underlying meshes are from *Vesuvius Challenge – CT Scans of Herculaneum Papyri* (Angelotti et al., CC BY-NC 4.0). Derived results are for noncommercial research, with full attribution in the accompanying repair package. AI coding assistants prepared this experiment and documentation.
