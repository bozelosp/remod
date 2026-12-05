# Making REMOD’s published experiments reproducible

Updated 4 December 2026. The original computational comparison used REMOD revision `e2d9784`.

REMOD now runs the CA3 retraction and basolateral amygdala (BLA) growth studies from a cell roster, an ordered recipe and a declared measurement convention. [Run the studies](../README.md#replay-the-reference-studies) · [Final thesis, chapter II](https://www.didaktorika.gr/eadd/handle/10442/57328)

## What survives from the paper

AuRA independently recomputed the six published relative changes from the archived per-cell statistics, using the 25 CA3 and 26 BLA control-report filenames to match outcomes. All six matched the reports under each cohort’s `copy/downloads/statistics` directory within 0.017 percentage points. The `*_cells_remodeled` directories matched zero of six within the study’s 0.05-point rounding allowance. A directory name alone would have selected a different intervention. [REMOD paper, tables 1–4 and figures 6–7](https://www.frontiersin.org/journals/neuroanatomy/articles/10.3389/fnana.2015.00156/full)

| Outcome | Vyas experiment | REMOD paper | Recovered from archived reports |
| --- | ---: | ---: | ---: |
| CA3 apical length | −29% | −28.31% | −28.327% |
| CA3 basal length | −16% | −15.78% | −15.774% |
| CA3 apical branch points | −31% | −31.98% | −31.985% |
| CA3 basal branch points | −16% | −15.74% | −15.743% |
| BLA dendritic length | +25% | +25.42% | +25.435% |
| BLA branch points | +11% | +10.95% | +10.955% |

The experimental CA3 values are changes in means for long-shaft pyramidal cells. The experimental BLA values are changes in medians. REMOD used alternative NeuroMorpho reconstructions and its archived scalar effects are changes in cohort means. For example, the BLA experimental control length was 1,330 µm and the REMOD control averaged 4,040 µm. These records support comparison of relative effects. They leave the cellular mechanism and the original experimental geometries open. [Vyas et al., table 1 and figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6758130/) · [Final thesis, pp. 31–40, tables 2.3–2.6](https://www.didaktorika.gr/eadd/handle/10442/57328)

The full data support recovery of historical scalar results. All 26 BLA edited SWCs are available. For CA3, the same-named SWCs beside the matching output reports are byte-identical to their controls. The August 2015 counting code reproduces the historical branch convention on every available control and on the archived BLA edits. For example, the BLA distinct fork mean is 23.73 before and 26.58 after. The paper gives 25.98 and 28.825. [Archive methods and recipe provenance](../examples/SOURCES.md#historical-recipes)

## What the published recipe can achieve today

The published CA3 recipe removes 17% of apical tips and shortens another 10% by 18%. It removes 15% of basal tips and shortens another 5% by 5%. The 25 control trees contain 797 apical tips and 761 distinct apical forks. REMOD’s per-cell rounding selects 135 apical tips in total. Deleting a tip can eliminate at most one fork. Shrinking a surviving tip preserves its fork, and these trees have no direct apical-to-basal edges through which basal tip deletion could remove an apical fork. The upper bound on distinct apical fork loss is **135 / 761, or 17.74%**, for a single pass. The historical table reports a 31.98% reduction under its measurement convention. Studio displays the bound for the published recipe. [Published CA3 recipe](https://www.frontiersin.org/journals/neuroanatomy/articles/10.3389/fnana.2015.00156/full) · [Current selector](../core_utils.py) · [Edit operations](STUDIO.md#remodeling-operations)

Historical tip counts diagnose a separate intervention discrepancy. The CA3 archive loses **249 apical tips**. Every cell loses more than the published removal step can remove. The recovered batch script adds another 19% removal after the first pass, raising the maximum loss to 261. This explains how the larger change becomes attainable across every cell. The historical selector also excluded short tracings from its random draws. That rule alone cannot increase the per-cell removal count. A specific historical edited CA3 tree or saved selection is still needed to reconstruct an individual edit. [CA3 source records](../examples/ca3/study.json)

The benchmark runs the current Studio engine on every control cell using three fixed seed schedules. Each step selected from the then-current tree. The two BLA settings shared all cell and step seeds. The table gives the range across schedules of the percent change in matched completers’ cohort means.

| Current recipe | Completed cell-runs | Length change | Distinct fork change |
| --- | ---: | ---: | ---: |
| CA3, apical | 75 / 75 | −13.74% to −12.86% | −17.48% to −16.43% |
| CA3, basal | same 75 / 75 | −12.71% to −11.54% | −16.13% to −15.84% |
| BLA, published 70% extension | 73 / 78 | +23.64% to +25.49% | +11.99% to +12.03% |
| BLA, archived 77% extension | same 73 / 78 | +24.82% to +26.75% | +11.99% to +12.03% |

The same five BLA attempts stopped under both settings when the local direction cone could not generate an outward step. Two stopped during branching and three during extension. The three schedules completed 25, 26 and 22 cells respectively. The one full-roster schedule gave length gains of 25.49% at 70% extension and 26.75% at 77%. Proximity to the published scalar can therefore coexist with different edit histories. [Current growth contract](STUDIO.md#remodeling-operations)

## Implemented in REMOD

**Reference studies.** Both rosters, the six archived outcomes, source hashes and both BLA recipes are bundled with the tool. The CLI recovers the historical results in one command. Accession, condition and experimental species are documented separately. [Study instructions](../README.md#replay-the-reference-studies) · [Source attribution](../examples/SOURCES.md)

**Ordered recipes and paired outcomes.** The CLI and Studio share the same runner. It records each edit against its input geometry, reports paired summaries with denominators, and lets a researcher inspect a selected cell or failed growth segment in 3D. A user can also supply a custom recipe or roster. [Replay definitions](STUDIO.md#paired-studies)

## Remaining research directions

Chapter II describes manually selecting control cells. A future cohort builder could select local reconstructions by cell class, tracing completeness, baseline length and fork count, and save that selection before fitting. The recovered aggregation reproduces 69 of 77 comparable CA3 plotting-table entries. Eight outer-shell entries in the edited cohort remain unexplained. [Radial figure audit](../experiments/cycle2/README.md#what-the-archive-establishes) · [Final thesis, pp. 31–35](https://www.didaktorika.gr/eadd/handle/10442/57328)

### Growth and electrophysiology

The thesis proposes turning angles and taper that vary with distance from the soma. Pooled empirical angles gave the best distributional score in both Smith reconstructions and improved on the fixed 5° cone in 22 of 24 additional cells. Allowing unrestricted inward growth slightly worsened mean scores in the Claiborne and Lee archives. Testing a rule for inward growth needs more inward-facing terminal paths. [Endpoint distributions](../experiments/README.md#forecasting-a-distribution-of-possible-endpoints) · [Inward growth comparison](../experiments/README.md#does-allowing-inward-growth-help) · [Additional reconstructions](../experiments/cycle2/README.md#growth-forecasts-on-24-additional-reconstructions) · [Final thesis, pp. 24–28](https://www.didaktorika.gr/eadd/handle/10442/57328)

The first passive NEURON experiment compared five interventions against each cell’s original morphology. At matched dendritic length, terminal pruning gave higher input resistance than uniform apical shortening in four of five cells. The follow-up matched surface area as well as length and measured responses at three basal input sites. With both quantities matched, pruning gave higher input resistance in eight of nine cells. Local caliber and axial resistance can still differ. Testing these predictions against recorded responses would address biological validity. [Length-matched comparison](../experiments/README.md#what-changes-at-fixed-dendritic-length) · [Length- and area-matched comparison](../experiments/cycle2/README.md#passive-function-at-matched-length-and-area)

## Evidence

The published values and archived root-to-tip records predate the modern replay. Selecting the matching archive directory and testing the recovered 2015 batch script were retrospective comparisons. The versioned benchmark carries the six historical endpoints and the earlier 231 replay outcomes. The final thesis references use the author’s copy dated 31 January 2025, SHA-256 beginning `838f08b365dd5e53`. Reproducing the original radial figures, identifying the exact historical CA3 trees, and testing electrical effects in living cells each require different evidence. [Frozen benchmark](../benchmarks/README.md)
