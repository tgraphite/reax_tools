# Where did the two nitrogen atoms in N₂O come from?

[Home](../README.md) · [中文](walkthrough_zh.md) · [Analysis script](../examples/trace_n2o.py)

A thick arrow in a reaction network can look like the principal route to a product. Test that intuition with the [40 frames in this repository](../test/energetic.xyz). At the default cutoff, N₂O appears **105 times** across successive frames. Only **37 distinct groups** of N, N and O atoms account for those appearances. **13 molecules** remain in the last frame. Each count answers a different question.

![Cumulative N₂O entries, distinct atom triples and current inventory diverge. N 669 and O 831 cross the cutoff for a single saved frame.](n2o.png)

## 1. Start with the trajectory

Run from the repository root into a fresh directory. After building the C++17 core, only the Python 3.8+ standard library is needed for this analysis.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target reax_tools_core -j 4
./bin/reax_tools_core -f test/energetic.xyz -o output/base -nt 4 --dump 1 --dumpxyz 1
python3 examples/trace_n2o.py output/base
```

`--dump 1` writes the bonds in `frame_1.data` through `frame_40.data`. Open `energetic.marked.xyz`, written by `--dumpxyz 1`, in OVITO to inspect molecule membership. For a long run, get the counts first and export structures over a time window of interest.

**Check atom identity first.** This file supplies a cell, elements and coordinates. It has no ID column. We assume rows follow the same atoms across frames, with the first atom numbered 1. Export persistent IDs if the simulation sorts atoms independently in each frame. Even an exact element balance cannot detect a swap of two atoms of the same element. The file gives no temperature, sampling interval or preparation history. We use saved frame numbers throughout. The default time parameters in the log cannot supply missing metadata.

In `reax_tools.log`, check version 2.4.1, 40 accepted frames, 2,592 atoms at both ends and zero skipped frames. The run gives 140 structure IDs, 103 formulas, 1,191 events and 692 directed transfer edges. Check the references and aggregation with these commands.

```bash
python3 test/check_reax_outputs.py output/base
python3 test/audit_event_network_consistency.py output/base
```

Expect 3,350 event-pair rows with 12,550 shared atoms summed over all pairs. An atom may contribute at several times. A missing frame can combine several changes into a single interval. Inspect any gaps before interpreting events.

## 2. Find a time window in the inventory

Each column after `frame` in `species_count.csv` is a structure ID. Join to `id` in `molecules.csv` to find the formula and SMILES. **Keep IDs as strings** to avoid losing digits in spreadsheets. Sum structures of the same formula to inspect trends, then recover the individual structures before interpreting bond changes. The script prints these counts among others.

|Frame|N₃O₄|H₄N|H₃N|H₂O|NO₂|N₂O|N₂|
|---:|---:|---:|---:|---:|---:|---:|---:|
|1|149|121|95|12|0|0|1|
|2|88|32|158|51|13|10|10|
|10|49|6|157|62|47|20|28|
|20|28|5|153|67|55|21|35|
|40|13|3|148|69|55|13|41|

Frame 1 already contains H₃N and water. Treat it as the start of observation. From frames 1 to 2, N–H in `bond_count.csv` falls from 769 to 672 while O–H rises from 95 to 192. Together with the drop in H₄N and increase in water, these matched changes of 97 suggest substantial early redistribution of hydrogen. Counts alone cannot identify 97 independent proton transfers or assign charges.

At frames 20 and 40 there are 55 NO₂ molecules. Over that interval N₂O falls from 21 to 13 even as cumulative entries rise. To explain why, follow the individual atoms that leave and re-enter the inventory.

## 3. Separate complete events from transfer edges

|Question|Evidence|Example|
|---|---|---|
|Which molecules changed together in a frame interval?|`reaction_events.csv` contains one event per row. Keep repeated entries when splitting lists on semicolons.|The complete combination H₃N + N₂O → H₃N₃O occurs 41 times. Its reverse also occurs 41 times.|
|How many atoms did a particular reactant contribute to a product?|`reaction_event_pairs.csv` gives shared counts. Use structure dumps to identify the atoms.|Event 277 has two pairs, sharing 3 and 4 atoms respectively.|
|How often did a directed structure pair occur across all events?|`transfer_flow.csv` sums the pairs.|N₂O → H₃N₃O has `count` 42 and `atom_transfer` 126.|

Where does the extra edge come from? Look up `event_id` 201 at frame 6. The complete change reads N₂ + H₄NO + N₂O → HN₂O + H₃N₃O. All three N₂O atoms enter H₃N₃O. This larger event contributes to the same arrow as the two-body association.

**Why does the graph show another number?** The default network hides self-loops, cancels opposite transfers and then filters the strongest edges. The raw H₄N → H₃N row has 125 pairs sharing 500 atoms. The reverse has 20 pairs sharing 80 atoms. The graph shows a net atom transfer of 500 − 80 = 420. This includes atoms retained together in the fragment. It cannot count transferred hydrogens.

The script groups atoms by the frame-local `molecule` column. It then compares **sets of persistent atom IDs** across frames. Let Sₜ be the set of independent N₂O triples at frame t. Entries are the members of Sₜ absent from the previous set. Exits are the reverse difference. The script checks each inventory change against N₂O products minus reactants summed over events in that frame.

- **Inventory balance** gives 0 initially + 105 entries − 92 exits = 13 at the end.
- **Distinct triples** number 37 across the union of all frames. The other 68 entries are reappearances of the same atoms as independent N₂O.
- **Immediate returns** occur in 27 three-frame windows. H₃N and N₂O join for one frame and separate with both original memberships restored. Equal forward and reverse totals alone would not establish this.

## 4. Inspect individual bonds

In frames 8, 9 and 10, select atoms 807, 831 and 875 together with 668, 669, 670 and 671 in OVITO. The first group starts as N₂O, the second as H₃N. Compare the last two columns of the `Bonds` sections in the data files. A link between N 669 and O 831 appears at frame 9 and disappears at frame 10. N 807–N 875 persists throughout.

|Frame|Minimum-image distance 669–831 in Å|Membership|
|---:|---:|---|
|8|2.053|H₃N and N₂O|
|9|1.940|H₃N₃O|
|10|2.516|H₃N and N₂O|

The N–O cutoff is 1.20 × (1.55 + 1.70) / 2 = 1.950 Å. The distance at frame 9 falls inside by only about 0.010 Å. Reducing the scale to 1.15 removes this link. Call it a **cutoff-sensitive short contact**. The three snapshots cannot establish an intermediate with a distinct lifetime.

A second process occurs in the same interval. In event 277, HN₃O₃ splits into N₂O and HNO₂. The frame 9 entry in the script's `examples` lists {645, 839, 883} and {648, 830, 834, 947}, accounting for the two overlaps of 3 and 4. From frame 8 to 9 the graph loses N 830–O 839 while retaining N 645–N 883 and N 883–O 839.

**A single formula equation can hide different bond changes.** Among 17 HN₃O₃ → N₂O + HNO₂ events, 12 lose an N–O edge and 5 lose an N–N edge. Two examples of the latter at frame 2 lose 875–956 and 1011–1160 respectively. The formulas and overlap sizes alone cannot uniquely assign the two event numbers to the two atom groups. The script compares the memberships and edges directly.

## 5. Change the cutoff and test the interpretation

```bash
for r in 1.15 1.25; do
  ./bin/reax_tools_core -f test/energetic.xyz -r "$r" -o "output/r$r" --dump 1 --dumpxyz 1
  python3 examples/trace_n2o.py "output/r$r"
done
```

|Scale|Events|N₂O entries / exits|Final N₂O|Immediate returns|Continuously linked N pairs through first appearance / distinct N pairs|
|---:|---:|---:|---:|---:|---:|
|1.15|1,116|110 / 91|19|18|47 / 47|
|1.20|1,191|105 / 92|13|27|37 / 37|
|1.25|1,364|115 / 105|10|50|36 / 36|

**These frames support inheritance of an existing N–N unit in N₂O.** For each pair first seen in an independent N₂O molecule, trace its N–N edge back to frame 1. It is present in every saved frame through that first appearance. The observation holds across the three scales even though the populations differ. Counts of HN₃O₃ splits change from 17 to 17 to 5. The evidence for the origin of the nitrogen pair is stronger than the evidence for a unique elementary pathway, branching fraction or rate constant. Breaking and re-forming a bond between snapshots would remain invisible.

Two experimental questions informed this analysis. A [condensed-phase ADN decomposition study](https://doi.org/10.1021/jp963116j) examined when products including N₂O and NO₂ appeared. [Oxley and colleagues used ¹⁵N labeling](https://digitalcommons.uri.edu/chm_facpubs/876/) to trace the nitrogen source. The example lacks the metadata to reconstruct their experimental conditions. Geometric continuity alone cannot replace isotope evidence.

For your own trajectories, establish atom identity, cell, periodicity and sampling interval first. Compare independent runs. Investigate short contacts with more frequent snapshots and available bond-order or electronic information. Report occupancy, entries, distinct memberships and cutoff settings separately. With Matplotlib installed, run `python3 examples/plot_n2o.py output/base` to regenerate the figure.
