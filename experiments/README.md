# Morphology and neuronal function

The growth and electrical experiments on this page use reconstructions bundled with REMOD. A follow-up tests forecasts on 24 additional cells, matches both dendritic length and surface area for the electrical comparison, and audits the published radial figures. [Original pilot protocol](protocol.json) · [Reconstruction provenance](../examples/SOURCES.md) · [Follow-up experiments](cycle2/README.md)

## What changes at fixed dendritic length?

Five of the 25 CA3 controls have a single soma sample and exclusively basal and apical dendrites. They comprise three Claiborne and two Jaffe reconstructions. Each cell supplied its own baseline and five interventions. Removing one fork-bearing apical subtree defined the cell's target, between 4.59% and 5.06% of total dendritic length. Uniform apical shortening and terminal pruning each removed the same amount. A separate gain comparison added that amount at eight distal or eight randomly selected apical tips. Both growth arms used straight terminal extensions and retained the tip radius. The sampled tips and partial terminal cuts are in the individual receipts. [Per-cell measurements](results/passive.json)

Each reconstruction supplied an identical basal input site across all six conditions. NEURON represented every branch by its traced diameter profile and modeled the soma as one compartment with the surface area of a sphere of the recorded radius. The passive parameters were 150 Ω·cm axial resistivity, 20,000 Ω·cm² membrane resistance, 1 µF/cm² capacitance and −65 mV resting potential. A single 1 nS conductance transient measured synaptic efficacy. Two identical transients 10 ms apart measured temporal summation. The soma recorded both responses. [NEURON impedance](https://www.neuronsimulator.org/en/latest/progref/analysis/programmatic/impedance.html) · [Double-exponential synapse](https://www.neuronsimulator.org/en/latest/progref/modelspec/programmatic/mechanisms/mech.html#exp2syn)

| Median within-cell difference, first arm minus second | Somatic input, DC (MΩ) | Transfer, 50 Hz (MΩ) | Single somatic EPSP (mV) | Paired / single peak |
| --- | ---: | ---: | ---: | ---: |
| Terminal pruning minus uniform apical shortening | +0.190 | +0.150 | +0.0061 | −0.0079 |
| Subtree removal minus uniform apical shortening | +0.296 | +0.165 | +0.0074 | −0.0056 |
| Distal growth minus random growth | +0.337 | +0.116 | +0.0066 | −0.0018 |

Terminal pruning increased the single-event EPSP in all five cells. Its effect on input resistance ranged from −0.044 to +0.469 MΩ, with four positive differences. Total dendritic cable matched to within 0.000000000002 µm in the REMOD geometries. NEURON’s stored 3D coordinates introduced up to 0.0002 µm of total length difference relative to those geometries. Halving both compartment length and timestep changed every electrical endpoint by less than 0.035%. A sealed cylinder with a spherical-equivalent soma agreed with analytic DC input and midpoint transfer resistances within 0.0003%. [Individual results, mesh sensitivity and cylinder check](results/passive.json)

These models show a small electrical effect of how apical cable is distributed at a fixed total length. Membrane area, caliber distribution, fork count and electrotonic distances can change together. For example, terminal pruning retained more membrane area than uniform shortening in all five cells. The experiment isolates the intervention pattern from the amount of cable edited. Assigning its effect to any single feature or generalizing to living cells requires additional evidence.

AuRA independently paired the simulation outputs, scored the resistance differences against each arm’s numerical refinement, then recomputed the scores with a separate decimal-arithmetic verifier. All five differences retained their sign and exceeded the two arms’ combined refinement shift. Comparing uniform shortening with itself gave zero in all five cells. The AuRA run scores the NEURON measurements produced by this pilot. The refined mesh is a numerical check on the same reconstructions. [AuRA project builder](aura/prepare.py)

## Can an empirical growth model predict hidden dendritic tips?

Training used 21 CA3 cells from five archives and 3,939 observed turning-angle and radius-ratio pairs. Evaluation held out the complete Claiborne and Lee archives. For four terminal branches per cell, the last 15 µm of traced path were hidden. Both models received the same preceding tangent and three 5 µm steps. The fixed-angle comparator uses REMOD’s 5° direction cone and fixed radius. The candidate draws turning angle and taper together, conditional on radial distance. Both use the same planar and soma-outward rules. The common step length controls for tracing density and differs from the step-length distribution used in a full study recipe. [Attempt-level measurements and training roster](results/growth.json)

Each prediction estimates the tracing plane from the visible reconstruction, ending the target branch at the cut. The hidden suffix supplies the reference for scoring. The visible geometry imposed no plane constraint on any of the 116 sampled branches. Repeating the comparison after masking the suffix preserved every completion, failure and error measurement across both models and all three seeds. [Growth experiment](growth.py)

| Held-out archive | Cells | Fixed completions | Conditional completions | Fixed tip error | Conditional tip error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Claiborne CA3 | 3 | 36 / 36 | 36 / 36 | 6.58 µm | 7.89 µm |
| Lee BLA | 26 | 312 / 312 | 307 / 312 | 5.55 µm | 8.13 µm |

Tip error is the displacement from the hidden endpoint, averaged over joint completions within each cell and then equally across cells. The three seeds repeat each case. The candidate also increased mean turning-angle error in both archives. Taper had limited discriminating power because the cut and terminal radii agreed on the jointly completed paths. The Lee comparison also changes brain region, source study and species. The evidence favors retaining the current growth default. Predicting a static tracing tests geometric plausibility. It cannot establish how that dendrite grew over time.

### Predicting the endpoint from the visible tangent

Across 1,313 training tips from 21 CA3 cells, the endpoint of a 15 µm suffix advanced an average of 12.50 µm along the final visible tangent, with each cell weighted equally. We used this distance to predict endpoint position on the same hidden tips. The full-length tangent and the existing 5° growth model supplied the two references. Every one of the 348 fixed-model seed attempts completed. This comparison includes all 116 tips. The table averages Euclidean endpoint errors within each cell and then across cells. [Frozen design](tip_location_protocol.md) · [Per-cell and per-tip errors](results/tip-location.json)

| Evaluation archive | Tips | 5° growth model | Full-length tangent | Learned advance |
| --- | ---: | ---: | ---: | ---: |
| Claiborne CA3 | 12 | 6.58 µm | 6.52 µm | 5.90 µm |
| Lee BLA | 104 | 5.55 µm | 5.35 µm | 5.24 µm |

The learned advance improved mean cell error against both references in all three Claiborne cells and in 19 of 26 Lee cells. When each of the five training archives was withheld in turn, the learned advance beat the full-length tangent on Barrionuevo, Jaffe and Turner and increased error on Amaral and Pozzo-Miller. The estimator predicts a location for a tip on these previously studied reconstructions. The original growth experiment tests a generated path and its taper. [Point estimator](tip_location.py)

The five recurring BLA failures in the full reference recipes have a separate explanation. At the rejected step in every case, even the most favorable 3D azimuth would move at least one endpoint inward by 0.041–2.291 µm. Two were bifurcations and three were single continuations. More azimuth draws on the same 5° cone cannot satisfy both constraints. Two of the 104 held-out Lee paths also contained a real inward step. We tested the predictive effect of this constraint on additional hidden branches below. [Failure geometry and scripts to reproduce it](results/failure-geometry.json)

## Forecasting a distribution of possible endpoints

A single simulated endpoint can miss the observed tip even when the distribution of simulated endpoints is appropriate. We hid the final 15 µm of four further branches per cell and drew 32 forecasts from each stochastic model. The energy score subtracts half the mean distance between distinct draws from their mean distance to the true endpoint. Lower values are better. Means weight each cell equally within its archive. A failed draw contributes the cut position. [Scoring rule](https://doi.org/10/c6758w) · [Per-branch scores, failures and input hashes](results/tip-forecasts.csv)

| Archive | Cells | Mean error per draw, fixed → conditioned | Energy score, fixed → conditioned | Cells with lower energy score |
|---|---:|---:|---:|---:|
| Claiborne CA3 | 3 | 5.49 → 7.42 µm | 4.46 → 3.60 µm | 3/3 |
| Lee BLA | 26 | 5.33 → 7.91 µm | 4.30 → 3.51 µm | 24/26 |

On 116 additional tips, pooling the 3,939 training turn angles came close to conditioning them on distance from the soma. The conditioned and pooled energy scores were 3.383 and 3.592 µm in Claiborne, and 3.740 and 3.746 µm in Lee. On **36 tips from two further Smith prelimbic-cortex reconstructions**, the pooled sampler scored best in both records. Averaged across the two, the energy scores were **3.23 µm pooled, 3.40 conditioned and 3.48 fixed**. Among the 18 Smith tips where every draw completed, the pooled advantage over the fixed cone fell to 0.05 µm. Both Smith reconstructions are documented as incomplete. This evidence supports pooled angles when forecasting the distribution of recorded endpoints. The fixed cone gave the lowest error per draw on the Smith panel. [Smith fixture sources and completeness](../swc_files/README.md)

![Within-cell differences in tip error and predictive energy score](results/tip-forecasts.png)

## Does allowing inward growth help?

We compared the pooled sampler with its usual outward constraint, a **free** sampler that allowed each step to approach the soma, and a **rescue** rule that replaced only a failed outward draw by its matched free trajectory. Freeing the direction eliminated all failures across the first 116 new tips. Its energy score was slightly worse than the outward model in both archives. In Lee, two visible tangents already pointed inward at the cut. Rescue reduced the average score on those two tips by 2.52 µm.

We therefore froze a rule that uses rescue only for visibly inward tangents and tested it on **all 449 remaining eligible tips**. The unrestricted sampler again scored worse. Only four of the 317 Lee tips and none of the 132 Claiborne tips started inward. On those four, targeted rescue changed mean energy from 6.178 to 6.122 µm. One improved, two worsened and one tied. The Lee-wide gain was 0.00236 µm. This leaves little evidence for routine relaxation of the outward constraint. More reconstructions with inward trajectories would be needed to evaluate a specialized rule.

The sensitivity check on the 36 previously tested Smith tips gave a small change in the other direction. The free sampler scored 3.183 µm and the outward sampler scored 3.205 µm. The table gives mean energy scores in µm for the two archives used to evaluate the targeted rule.

| Archive and held-out panel | Tips | Outward | Free | Rescue all failed draws | Rescue only on inward tangents |
|---|---:|---:|---:|---:|---:|
| Claiborne, opening | 12 | 3.475 | 3.483 | 3.484 | — |
| Lee, opening | 104 | 3.643 | 3.654 | 3.599 | — |
| Claiborne, remaining tips | 132 | 3.840 | 3.895 | 3.839 | 3.840 |
| Lee, remaining tips | 317 | 3.762 | 3.826 | 3.761 | 3.759 |

For the distribution, angle comparison and first direction experiment we took successive hash-ranked tips 5–8, 9–12 and 13–16 in each cell. The targeted follow-up used ranks 17 onward. Each prediction used 32 matched seeds starting at 7600, 7800, 8200 and 8300 respectively. The Smith transfer used all eligible tips and seeds starting at 8000, then reused those tips as a sensitivity check on direction with seeds starting at 8200. Different tips of one cell share a reconstruction. Each forecast used the visible tangent and masked plane. These static tests measure endpoint plausibility. A biological growth claim would require time-resolved observations. [Replay from the bundled traces](tip_forecasts.py) · [Original protocol hashes and numerical reconciliation](results/tip-forecast-provenance.json)

## Reproduce the experiments

From the REMOD root, use a Python 3.12 environment with NumPy 2.5.5 and the optional NEURON 9.0.2 package for the simulations. The endpoint forecast replay uses only the REMOD environment with NumPy. The retrospective failure check used the reference runtime recorded in its output. Each command writes the named result.

```sh
python -m experiments.passive --output passive.json
python -m experiments.growth --output growth.json
python -m experiments.tip_forecasts --output tip-forecasts.csv
python -m experiments.tip_location --output tip-location.json
python -m experiments.failure_geometry --output failure-geometry.json
```

With AuRA and its local study image installed, run the independent reanalysis using a new project directory. The project includes coarse measurements for the producer, refined measurements for the evaluator, and an independent verifier with analytic examples.

```sh
python -m experiments.aura.prepare passive.json /tmp/remod-passive-project
aura --store /tmp/remod-passive-store run /tmp/remod-passive-project --replication
```
