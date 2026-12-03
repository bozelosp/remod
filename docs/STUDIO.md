# Studio scientific contract

This document defines `remod_ui.py`, `remod_cli.py`, and their shared Studio
engine. The minimal `remod` kernel has a different contract in
[ALGORITHM.md](ALGORITHM.md). The scientific
scope follows the [REMOD article](https://doi.org/10.3389/fnana.2015.00156),
but the definitions below are the operational contract for the current code.

## Input model

REMOD accepts the seven-column SWC representation:

```text
sample_id type x y z radius parent_id
```

Parsing requires:

- exactly one graph-root sample with parent `-1` (any integer SWC type);
- positive, unique integer sample identifiers;
- finite coordinates and strictly positive radii;
- an existing parent for every non-root sample; and
- soma-contour samples, when present, connected proximally through soma samples;
- no soma sample hanging below a non-soma process; and
- a connected, acyclic parent tree.

Inputs use bounded ASCII decimal tokens, strict UTF-8, and LF/CRLF/CR lines.
Nonzero values rounded to zero, control/format characters, oversized records,
and unrepresentable geometry are rejected, never repaired. Integer fields fit
signed 64-bit; browser geometry additionally requires JavaScript-exact integers
(up to 2^53 - 1 in magnitude). Operational limits are in [DEFENSE.md](DEFENSE.md).

Sample identifiers do not need to be contiguous on input. The graph root is an
attachment anchor. If it is not type `1`, REMOD reports `NO_SOMA_ROOT` but keeps
root-independent analysis available. A missing soma therefore does not turn a
valid tree into malformed data.

Compartment types follow the NeuroMorpho SWC convention without pretending the
convention is enforced by the file format:

| Type | Interpretation | REMOD treatment |
| --- | --- | --- |
| `0` | undefined | generic arbor only; explicit warning |
| `1` | soma | root/origin when proximal |
| `2` | axon | axon and generic-arbor measurements |
| `3` | basal dendrite | dendritic and generic-arbor measurements |
| `4` | apical dendrite | dendritic and generic-arbor measurements |
| `5` | custom | generic arbor only; explicit warning |
| `6` | unspecified neurite | unspecified-neurite and generic-arbor measurements |
| `7` | glial process | glial-process and generic-arbor measurements |
| other integer | non-standard | preserved and measured generically; explicit warning |

Topological branch counts use maximal paths between a fork, anchor, or tip.
The `number_of_all_arbor_branches` field counts these paths. Regional edit
segments can split one topological branch into several labeled pieces.

If an edge crosses a type boundary, its measurement is assigned by the distal
sample type and the distal sample starts a new segment.

## Topological segments

A segment begins at the first non-soma sample after the graph-root anchor, a
soma sample, a branch point, or a change in SWC type. It continues through
samples with one non-soma child until the next branch point or terminal sample.
The graph-root sample itself is not a segment because it has no incoming edge.
The segment is identified by the sample identifier of its first sample.

The geometric length of a segment includes the edge from its proximal parent
attachment to its first sample. A branch-point sample is therefore the distal
end of its incoming segment; each child starts a new outgoing segment.

A terminal segment has no downstream segment. A dendritic branch point is a
basal or apical sample with more than one non-soma child. Centrifugal branch
order is `1` before the first arbor bifurcation and increases by one at each
true bifurcation on the path away from the graph root. A type boundary starts a new
reporting segment but does not change branch order. This is the one-based
convention used by the original REMOD implementation. Tools that label primary
segments as order `0`, including the NeuroMorpho.Org morphometry record for the
bundled fixture, report values one lower.

## Morphometric definitions

SWC carries no machine-readable coordinate unit. REMOD reports native
`units`, `units²`, and `units³` and emits `COORDINATE_UNIT_UNSPECIFIED`; it does
not silently infer micrometers. Files recorded in pixels or another unit must
be calibrated before physical quantities are interpreted. The sixth SWC column
is radius. Soma cable, surface area, and volume are excluded from arbor totals.

Area and volume use the shared [cable geometry](ALGORITHM.md#3-geometry).
The radius varies linearly between neurite samples. The first edge leaving
the soma uses its distal neurite radius throughout. Inserting an interpolated
sample into this cable preserves length, lateral area, and volume.
A coincident pair of endpoints contributes zero length and volume. Its
frustum lateral area is the annular area if its radii differ.

Other reported measurements use these definitions:

- **total length, area, and volume:** sums over the selected segments;
- **root-path length:** the sum of full segment lengths from a segment through
  its proximal ancestors to the graph-root anchor, including any soma-contour edges on that path;
- **median segment diameter:** twice the median sample radius within a segment;
- **fractional diameter taper:** `(proximal diameter - distal diameter) /
  proximal diameter`;
- **diameter taper per length:** `(proximal diameter - distal diameter) /
  segment length`; and
- **branch-order summaries:** segment count and unweighted mean segment or path
  length within each centrifugal order.

Taper uses the two endpoints of the measured segment, including its proximal
attachment under the same soma convention. Per-length taper is undefined
for a zero-length segment and is recorded as JSON null. A positive taper value denotes narrowing toward
the distal end; a negative value denotes widening.

## Radial and Sholl analysis

Classical `sholl_*` results require a validated soma root and classified type-3
or type-4 dendrites. If either is absent, those maps are empty rather than
misleading zero-valued results. REMOD also reports `radial_all_arbor_*` for all
non-soma compartments. Its origin is the soma when present and otherwise the
explicitly labeled reconstruction root. A root-centered profile is useful
geometry, but it is not presented as soma-centered Sholl analysis. The radial
step must be positive and may be non-integral.

Aggregate statistics apply the same capability boundary: morphologies for which
a dendrite-specific, Sholl, or radial measurement is unavailable are excluded
from that metric's mean and sample count, not inserted as zeros. This permits
mixed real-world cohorts without silently depressing soma-dependent results.
A mean or maximum over an empty region is undefined and is excluded from
its cohort sample count. Cable totals exclude cells without measurable arbor
geometry. Regional totals and counts retain meaningful zeros in eligible cells,
including cohorts with no cable in the chosen region. Cohort summaries omit
radial distributions if shell steps differ anywhere in the comparison and
report this in `radial_bins_comparable`. Reanalyze older SWCs
with the same measurement schema before pooling area, volume, or taper.

For each requested sphere radius, intersection counts are calculated from the
exact intersections between a straight SWC edge and the sphere. A contact at
an edge's distal endpoint is assigned to that edge; the proximal endpoint is
excluded so a shared sample is not counted twice. Tangencies count as one
intersection.

Cable length is split geometrically among radial shells. The bin labeled `r`
contains length in the shell from `r - step` through `r`. A point on a shell
boundary has zero cable length, so the open or closed boundary choice does not
change the length sum. The shell lengths sum to the dendritic centerline length
within floating-point tolerance.

Branch points are assigned to the smallest shell whose outer radius is greater
than or equal to their radial distance. Basal, apical, and combined dendritic
Sholl results are calculated separately, alongside a generic all-arbor radial
profile. Branch-point profiles are zero-filled over
the same radial extent as the corresponding cable-length profile, including
for an unbranched arbor.

The radial implementation shares the kernel's exact rational contact solver,
including endpoint, tangent, and collapsed-contact checks. Shell sums use
`math.fsum`. Replacing the former binary64 quadratic computation may change
last-bit shell lengths, not the definitions above. Requests are limited to
10,000 bins and 200,000 weighted exact-arithmetic work units per profile call.
Increase the radial step if the requested discretization exceeds capacity.

## Remodeling operations

Operations act on segment identifiers. Fixed selectors address all or regional
segments; terminal selectors address terminal segments only. Random selectors
sample terminal segments uniformly without replacement. The requested count
is the nearest integer to `number of eligible segments * ratio`, with half
values rounded upward. In recipe `remod.edit.v2`, selection consumes the first
draws from the seeded generator and growth continues from that position.
The same input, options, recipe revision, and seed reproduce the edit.
Nested extensions follow parent-before-child order, so the soma-distance
check uses each target’s final attachment.

An action amount in `percent` is relative to the original length of each target
segment. An amount in `units` is an absolute centerline distance in native SWC
coordinates applied to each target.

- **shrink:** removes the requested length from the distal end. The remaining
  segment must have positive length. A cut inside an edge interpolates the endpoint radius. Any downstream arbor is translated by the
  tip displacement so its internal geometry and attachment are preserved.
- **remove:** removes each selected segment and its complete distal subtree.
- **extend:** appends the requested centerline length. For a nonterminal target,
  the downstream arbor is translated and reattached to the new tip.
- **branch:** adds exactly two daughter segments to each selected tip. Each
  daughter has the requested centerline length; existing downstream segments,
  if present, remain attached.
- **scale:** interprets the amount as a scale percentage (`80` means a factor of
  `0.8`). Selected segment coordinates are scaled about their proximal
  attachment and their radii are multiplied by the same factor. Downstream
  arbors are translated to preserve connections. The root anchor is unchanged.
- **radius change:** applies either `radius * (1 + percentage / 100)` or
  `radius + units` to selected segment samples. A result that is not
  positive is rejected. When combined with branching, the radius edit occurs
  first so both daughters inherit the edited attachment radius.

The browser interface previews the exact serialized and reanalyzed result
without mutating the active morphology. Applying promotes that same artifact;
it does not repeat random selection or geometry generation. An applied edit
retains its exact prior state and filename for undo. Imported files receive a
distinct name when an undo entry already holds the requested filename.
An edit that exceeds capacity preserves the current file and its undo history.
Changing shell width refreshes the analyzed cells together and retries files
that exceeded the previous radial capacity. If the server evicts an analysis,
the open tab supplies its SWC text again to complete the cohort comparison.

Extension and branching divide the requested distance into steps drawn from
`length_distribution.txt`; the final step is truncated when necessary so the
requested path length is exact within floating-point tolerance. Each step is
deflected by 5 degrees from the preceding direction with a random azimuth. The
first steps of two new daughters use opposite azimuths on that cone. With a
soma root, every generated endpoint must have a soma distance greater than or
equal to its parent endpoint. Without a soma, no soma-radial claim is possible,
so growth follows local forward direction and retains the `NO_SOMA_ROOT`
warning. Intrinsic dimension is the numerical rank of the root-relative coordinate
matrix, normalized by its largest component. Singular values above
`largest singular value × max(sample count, 3) × machine epsilon` count
toward the rank. Planar growth follows the two directions in the fitted plane,
including an oblique plane. An axis-aligned plane retains its constant coordinate. Growth is rejected for a 0D/1D input
because a meaningful deflection plane is absent.

`extend` and `branch` accept only type-3/type-4 targets. Their empirical length
table and biological interpretation are dendritic, so applying them to an axon,
unspecified neurite, glial process, custom type, or unknown type would be an
unsupported scientific assumption. Those compartments remain eligible for
deterministic `shrink`, `remove`, `scale`, and radius changes.

REMOD tries at most 128 seeded directions for each step. If no candidate within
the direction cone satisfies the applicable orientation and numeric
representability conditions, the edit is rejected. Generation is limited to
50,000 samples in the entire resulting morphology. Before generation, each
selected daughter reserves `ceil(requested length / minimum table step) + 1`
samples. This conservative worst-case reservation bounds allocation without
changing the random draw sequence. Topology and edit-work limits also apply.
A request beyond capacity, below coordinate precision, or one whose descendant
translation collapses a nonzero vector is rejected without publishing output.

## Paired studies

The CLI and Studio use `remod.paired-study.v1` to edit one cell through an ordered list of `remod.edit.v2` operations. Step 2 selects from the geometry written by step 1. Each receipt records the input SHA-256, eligible and selected segment IDs, seed, outcome and measurements gained or lost. IDs always refer to that step’s input SWC. The seed is the first six SHA-256 bytes of `remod-20261203/{study}/{cell}/{seed}/{step}` interpreted as an unsigned big-endian integer. Steps start at 1. Recipe variants and subsets share this schedule. Changing the cell name changes its schedule.

The published targets, archived results and current edits are available separately. The six historical archive columns use per-cell lengths or one half of the stored regional branch-point count. Current measurements count each qualifying fork node once. For the published CA3 roster, 17% apical tip removal selects 135 tips across 761 distinct apical forks, bounding the possible decrease at 17.74%. The manifest retains both numerator and denominator.

Each scalar summary uses cells with a completed recipe and a measurement on both sides. Percent change is `100 × (after mean − before mean) / before mean` and is undefined for a zero baseline. Each distribution includes the mean, median and inclusive quartiles. The delta distribution is computed from paired cell differences. A missing input compartment contributes zero when the remaining dendritic geometry makes that regional total observable. Removing all previously observed dendrites leaves zero cable. Failures retain their receipts and are excluded from paired estimates. A seed repeat is another edit of the same cell.

Paired Sholl profiles use the soma and native coordinates, with 50 µm shells for the CA3 reference and 20 µm for BLA. Cells with measured profiles on both sides contribute to every shell reached by the cohort. Their contribution beyond their individual extent is zero. Reports show the eligible count per shell. User-supplied SWCs keep their native units. The profiles describe current edits. Reconstructing the paper’s radial figures requires their historical aggregation and original geometry. [Reference data and methods](../examples/SOURCES.md)

## Serialization

Samples are validated and renumbered contiguously in deterministic
parent-before-child order before serialization. The exact written file is
reparsed before the command reports success. Floating-point fields use 17
significant digits so finite binary64 values survive a write-read round trip.
`--output` selects an explicit destination; otherwise REMOD uses
`downloads/files/<stem>_new.swc`. Input and output must differ. An existing
destination is rejected unless `--force` is supplied. Both modes use the shared
verified atomic writer; force may replace only a regular, single-link file,
never an input alias. Browser downloads use the browser's save behavior.

Output headers record the source file name, selector, segment identifiers,
action, amounts, and seed without adding local paths or timestamps. Header
segment identifiers refer to the input file before renumbering. Existing
source comments are preserved unchanged. Long target lists span multiple
`# segment_ids:` lines without dropping IDs. Browser filenames are plain names
of at most 240 UTF-8 bytes; automatically generated duplicate, edit, and export
names shorten only the stem when a suffix would exceed that limit. The complete
source name remains in SWC metadata.

Those comments can contain paths, email addresses, or other metadata supplied
by the input file. Comment text is never interpreted as SWC geometry and cannot
affect parsing or analysis. Review or sanitize it separately before publishing
or redistributing a file; morphology rows need not be modified.

## Diagnostics and decision boundary

REMOD distinguishes three classes of input condition:

- **malformed data (hard error):** malformed rows, duplicate/non-positive IDs,
  missing parents, no or multiple graph roots, cycles, non-finite values, or
  non-positive radii. Continuing would make topology or geometry undefined.
- **unusual but structurally valid data (warning):** a non-soma root, effective
  2D/1D coordinates, coincident endpoints, very long internal edges, or
  soma/root-attachment outliers. The parent graph is retained. Measurements
  include the recorded edge and name the affected interpretation.
- **incomplete or uncertain semantics (information/warning):** types `0`, `5`,
  `6`, `7`, non-standard types, unknown units, or nearly uniform radii. Generic
  measurements remain available; biological labels and radius-derived claims
  are limited to what the file actually establishes.

Long-edge diagnostics use conservative robust file-level thresholds. Every
flagged edge must exceed four times the median positive arbor-edge length.
Soma/root attachments, axons, and generic arbors must also exceed the median
plus six scaled median absolute deviations. An internal dendritic edge must
exceed the stricter median-plus-ten-scaled-MAD threshold before it is described
as a possible geometric discontinuity. The edge classes receive distinct codes.
These warnings do not repair, interpolate, delete, or disconnect samples.
Length, path, radial, and remodeling results explicitly include the recorded
connected edge.

## Verification boundary and limitations

The implementation can be checked against analytical synthetic trees and the
structural invariants of the bundled SWC fixtures. These checks cover topology,
length conservation, compartment formulas, Sholl partitioning, exact edit
extents, connectivity, deterministic seeds, and valid SWC serialization.

The population-level CA3 and basolateral amygdala examples reported in the
REMOD article cannot be reproduced from this repository. The complete source
cohorts, exact sampled segment sets, and random seeds used for those examples
are not bundled. Their reported percentage changes are therefore contextual
results, not regression targets for this implementation.

REMOD produces edited end-state geometries. It does not model biological growth
dynamics, tissue mechanics, electrophysiology, or the probability that a
particular remodeling operation occurs. The bundled empirical length
distribution does not establish that generated branches are representative of
another cell type, brain region, species, or experimental condition. Users
should evaluate those assumptions for each analysis.

The article identifies diameter taper as a measurement but does not specify the
formula used for every reported taper value. The fractional and per-length
definitions above are therefore explicit implementation conventions, tested on
analytical fixtures rather than reconstructed from population results.
