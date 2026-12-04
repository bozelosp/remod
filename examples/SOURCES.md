# Reference reconstructions

The 51 starting morphologies come from NeuroMorpho.Org (RRID:SCR_002145). Each study manifest links a cell name to its source accession, species, condition, completeness and two SHA-256 digests. The original digest identifies the historical file. The distributed digest identifies the copy bundled here. Numeric SWC values are retained. Line endings, trailing whitespace and comments are normalized to remove personal contact details and machine paths. The BLA edited copies retain the historical edit headers. The original files credit Sridevi Polavaram, R. Scorcioni and Duncan Donohue for conversion and standardization where applicable.

The morphology data are distributed under [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/). Cite the relevant reconstruction studies below, NeuroMorpho.Org (RRID:SCR_002145), and Tecuatl et al., “Accelerating the continuous community sharing of digital neuromorphology data” (2024). [Repository terms](https://neuromorpho.org/useterm.jsp) · [Tecuatl et al.](https://doi.org/10.1096/fba.2024-00048)

## Source studies

- **Amaral.** A quantitative analysis of the dendritic organization of pyramidal cells in the rat hippocampus.
- **Barrionuevo.** Dendritic Morphology and its effects on the Amplitude and rise-time of synaptic signals in hippocampal CA3 pyramidal cells.
- **Claiborne.** Comparative Electrotonic Analysis of Three Classes of Rat Hippocampal Neurons.
- **Jaffe.** Passive electrotonic properties of rat hippocampal CA3 interneurones.
- **Jaffe.** Passive normalization of synaptic integration influenced by dendritic architecture.
- **Lee.** Endogenous truncated TrkB.T1 receptor regulates neuronal complexity and TrkB kinase receptor function in vivo.
- **Pozzo-Miller.** Dendritic spine pathologies in hippocampal pyramidal neurons from Rett syndrome brain and after expression of Rett-associated MECP2 mutations.
- **Turner.** Morphometric and electrical properties of reconstructed hippocampal CA3 neurons recorded in vivo.

CA3 cell `l71.CNG` comes from the original Turner/Buzsáki reconstruction. Its header cites Turner et al. (1995). The other 50 accession assignments match the archived NeuroMorpho catalogue by unique neuron name. The later spliced reconstruction containing l71 has different geometry. [Turner et al.](https://scholars.duke.edu/publication/677878)

## Historical measurements

The roster is defined by the control report filenames in the original REMOD archive. Each `archived_measurements` pair uses the control record from `downloads/statistics` and the same cell’s edited record from `copy/downloads/statistics`. Length values retain the recorded precision. Historical branch-point inputs are one half of the stored regional counts, reproducing the historical cohort convention. The CA3 archive supplies scalar outcomes for all 25 cells and the BLA archive also supplies 26 matching edited SWCs. The BLA cells contain basal-labeled dendrites, so the archived basal columns give their dendritic totals. The historical means use unrounded per-cell values. The archived tables for the modeled radial curves in Figure 6 use a separate summary calculation.

The examples package Bozelos et al.’s computational reconstructions and data. Vyas et al.’s control and stress groups were separate groups of experimental animals. The archive’s “control” file denotes the geometry before a computational edit. The original biological condition is stored separately for each cell. The 26 BLA cells come from the Lee mouse study. [REMOD paper](https://doi.org/10.3389/fnana.2015.00156) · [Final thesis, chapter II](https://www.didaktorika.gr/eadd/handle/10442/57328) · [Vyas et al.](https://doi.org/10.1523/JNEUROSCI.22-15-06810.2002) · [Lee archive source study](https://pubmed.ncbi.nlm.nih.gov/19158294/)

## Historical recipes

In the 2015 source archive, `ca3_automate.py` at revisions `a00522a` (6 August) and `8cbb87f` (15 September) names the same 25 CA3 cells and gives five active edit commands. The first removes 17% of apical tips. The second removes 19% of the tips now present. Apical shortening and the two basal edits follow. The edit writer overwrote the working copy between calls. A later analysis command reads those working copies. The paper and the final thesis give four steps, omitting the 19% pass. The manifest includes both recipes and the historical script checksum.

The control and edited `*_number_of_dendrites.txt` reports independently record the number of tips in each region. Apical tips fall from 797 to 548 across the 25 cells. The loss exceeds the single-pass upper bound in every cell. Basal tips fall from 773 to 658, within the one-pass bound in all 25. The 2015 random selector used the full terminal count to determine how many tips to select, then rejected draws containing a segment with fewer than three samples. This can change the locations selected. It cannot raise the single-pass bound. Replaying the five-step batch on modern seeds 0, 1 and 2 removed 254, 247 and 249 apical tips, respectively. Mean apical length fell by 24.27–25.60%, compared with 28.33% in the archived reports. Matching a total tip count therefore leaves the original CA3 edited geometries and random draws unresolved. [Per-cell terminal counts and script provenance](ca3/study.json)

The August branch-count implementation, `extract_swc_morphology.py` and `multiple_files.py` at `a00522a`, counted regional child samples attached to node 1 or sharing a parent with another child. The cohort report divided by two. This rule reproduces the saved counts for all 25 CA3 controls and all 26 BLA pairs. Revision `5278ca0` on 15 September switched to distinct parents and removed the division. Modern REMOD counts qualifying fork nodes. Different definitions explain why the same geometry can give different branch statistics.

The 15 September `bla_automate.py` contains the 10% branching, 80% daughter length, 20% extension and 77% extension amount inside a disabled multiline block. It labels the selections basal. All dendrites in this BLA roster have that label, making the selection pool equivalent to all dendritic tips. All 26 edited files record 77% in the header. Independently, 130 unbranched continuations measured from the coordinates span 76.988–77.012% of their original terminal lengths. The paper and final thesis give 70%. The reason for the textual difference remains open. The follow-up also traces the historical radial summaries to Figures 6 and 7. [Geometry and figure audit](../experiments/cycle2/README.md) · [BLA source records](bla/study.json) · [REMOD paper](https://doi.org/10.3389/fnana.2015.00156) · [Final thesis, chapter II](https://www.didaktorika.gr/eadd/handle/10442/57328)
