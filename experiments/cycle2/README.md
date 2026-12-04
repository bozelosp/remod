# REMOD follow-up experiments, 4 December 2026

This cycle checks the published radial figures against the surviving cell measurements, tests two endpoint forecasts on additional reconstructions, and asks whether pruning and shortening differ electrically at matched dendritic length and surface area. The archived figure audit is retrospective. The growth and simulation protocol was saved before running the new cases. [Protocol](protocol.json) · [Earlier experiments](../README.md)

![CA3 basal shell lengths, endpoint forecast scores and individual somatic input-resistance differences](comparison.png)

## What the archive establishes

**BLA extension.** After removing the SWC comments, we matched all 21,854 original samples to the 26 edited trees using typed parent–child coordinates at the historical writer’s precision. In all 26 cells an original terminal continued as a single new cable. Across those 130 continuations, the added arc length was **76.988–77.012%** of the original terminal branch length, with a median of **77.001%**. The calculation excludes 74 original terminals that acquired a fork. The archived geometry establishes which setting was applied to measurable extensions. The paper and the final thesis both give 70%. The reason for that difference remains open. [Branch measurements](history.json) · [REMOD paper](https://doi.org/10.3389/fnana.2015.00156) · [Final thesis, chapter II](https://www.didaktorika.gr/eadd/handle/10442/57328)

**CA3 radial profiles.** The 2015 `multiple_files.py` at `a00522a` stored a mean and population SD in place of each shell’s individual values. It summarized those two numbers again when writing the output. This second calculation reproduces 69 of 77 comparable condition–shell entries across the four CA3 plotting tables, including the reported spread, within 0.01. Direct cell summaries match none of those entries. All eight exceptions are outer shells in the edited cohort. In an exploratory check, assigning a zero to every absent cell–shell measurement also left all eight unexplained. Cell counts at each radius are in the data. [Shell-by-shell comparison and input hashes](history.json)

Four sampled control markers in the published Figure 6 agree with the twice-summarized values. At 150 µm on the basal side, Figure 6A shows approximately **950 µm**. The archived plotting table gives **950.08 µm** and the mean across the 25 cells is **1,442.61 µm**. Figure 7B has a different result. At the 60, 80 and 100 µm BLA shells, the sampled white box centers lie within 8 µm of the direct cell medians and more than 145 µm above the saved twice-summarized medians. These are spot checks of the reconstructed control panels. The six whole-cell effects in the reference benchmark use separate scalar measurements. The original edited CA3 coordinates and random draws remain unresolved. [Pixel coordinates and axis calibration](paper-markers.json) · [REMOD paper, Figures 6 and 7](https://www.frontiersin.org/journals/neuroanatomy/articles/10.3389/fnana.2015.00156/full) · [Archive provenance](../../examples/SOURCES.md)

## Growth forecasts on 24 additional reconstructions

We fitted the pooled angle and taper distribution on 3,939 observed steps from 21 reference CA3 cells. The test excluded both reference rosters, the Smith examples and exact duplicate tracing geometry. Each of 24 additional cells supplied four masked 15 µm tips. For both forecasts, failed draws returned the starting point at the cut. The ensemble energy score measures distances to the observed endpoint and accounts for dispersion among generated endpoints. A smaller score is better. All averages give each cell equal weight. [Per-tip scores, failure seeds and input hashes](transfer.json)

| Outcome | Fixed 5° | Pooled angles |
| --- | ---: | ---: |
| Ensemble energy score | 5.67 µm | 4.33 µm |
| Mean distance of one draw from the observed tip | 6.65 µm | 8.30 µm |
| Failed draws out of 3,072 | 128 | 131 |

Pooled angles improved the ensemble score in 22 of 24 cells. Restricting the comparison to all 67 tips on which both ensembles completed every draw still favored pooled angles in 21 of 24 cells, with scores of 3.94 versus 5.10 µm. The fixed-angle model gave the smaller error for a single draw on average. These static reconstructions test endpoint prediction. Shared animals, differences in cell type, the biological time course of growth and a separate effect of taper remain unresolved.

## Passive function at matched length and area

The original five CA3 cells and four additional eligible reconstructions each received terminal pruning and uniform apical shortening. Four of the 123 additional files screened met the selection criteria. Both interventions removed the same cable length within cell. A second pair adjusted each arm’s apical radii to the midpoint of the two lateral surface areas. Both pairs shared passive parameters and basal recording geometry. Each cell supplied three basal synaptic locations, with target path distances of 50, 100 and 150 µm, and two spatial discretizations. The 216 simulations comprise repeated measurements of nine cells. [NEURON measurements and screened roster](electrical.json) · [Simulation code](electrical.py)

| Cohort | Median Δ input resistance, length matched | Median Δ input resistance, length and area matched | Positive with both matched | Median Δ somatic EPSP at the 100 µm target, both matched |
| --- | ---: | ---: | ---: | ---: |
| Original five | +0.190 MΩ | +0.399 MΩ | 5/5 | +9.77 µV |
| Four additional | +0.056 MΩ | +0.213 MΩ | 3/4 | +4.71 µV |

Differences are terminal pruning minus uniform shortening. Cell `12299402.CNG` gave **−0.085 MΩ** after matching area. All nine resistance differences retained their sign on the finer mesh and exceeded the sum of both arms’ refinement shifts. NEURON’s largest total-area mismatch was 0.00191 µm², below three parts in 100 million in relative terms. All 160 stored values for the original length-only arms at the primary site matched the prior measurements exactly. Matching total area still permits local diameter and axial resistance to differ. The results describe passive simulated cells. Active conductances and experimental patch-clamp responses remain untested. [Original measurements](../results/passive.json)

AuRA independently recomputed the resistance contrasts from the two sets of mesh measurements. It recovered a pooled median of **+0.278 MΩ**, resolved differences in 9/9 cells and measured zero when the shortening arm was compared with itself. Replaying the sealed commands reproduced both raw result hashes and all metrics. The audit recorded eight command receipts and zero integrity errors. The model-based result is ready for scientific review. [Verification receipt](verification.json) · [AuRA project builder](aura.py)

## Reproduce the results

Run the following from the REMOD root. The private source directory must contain the original `ca3_cells`, `bla_cells` and corresponding `*_cells_remodeled` directories for the historical and additional-cell runs. The numerical results, input hashes and raster readings are included here. The BLA extension check alone uses only the bundled reconstructions. The scientific runs used Python 3.12, NumPy 2.5.5 and NEURON 9.0.2. The figure uses Matplotlib.

```sh
python -m experiments.cycle2.history "$REMOD_ARCHIVE" --output history.json
python -m experiments.cycle2.transfer "$REMOD_ARCHIVE" --output transfer.json
python -m experiments.cycle2.electrical "$REMOD_ARCHIVE" --output electrical.json
python -c 'from experiments.cycle2.history import extensions; print(extensions()["range_pct"])'
python -m experiments.cycle2.figure
python -m experiments.cycle2.aura electrical.json /tmp/remod-area-project
aura --store /tmp/remod-area-store run /tmp/remod-area-project --replication
```

The software reference still reproduces all 231 expected cell outcomes, including the ten failure outcomes across the two BLA recipes. It also checks the 26 edited BLA files and recovers all six historical whole-cell effects within 0.017 percentage points. [Versioned benchmark and command](../../benchmarks/README.md)
