# What keeps changing when the water count levels off?

[Home](../README.md) · [中文](walkthrough_zh.md) · [Compare multiple runs](#compare)

In the final third of the [sample trajectory](../test/energetic.xyz), the water count stays between 69 and 72, yet ReaxTools records 351 reaction events. Does water keep forming and disappearing, or do most changes involve other species? Start with molecule counts, then follow the bonds, reaction counts and network edges.

![Molecule counts, changes in bond counts, water balance by stage and selected net transfers](overview.png)

After [building the core](../README.md), run these commands from the project root. The second uses only the Python standard library.

```bash
./bin/reax_tools_core -f test/energetic.xyz -o output/base
python3 examples/compare_runs.py output/base --tail 13 > output/comparison.csv
```

The 40 saved frames span 39 intervals. We divide them into three stages of 13 intervals each. The sample lacks a physical time scale, so we compare equal numbers of sampling intervals.

## 1　When do products accumulate?

In panel A, H₄N falls sharply while H₃N and water rise. Water goes from 12 to 64 molecules in the first third, accounting for **91% of its net increase**. N₃O₄ consumption continues well beyond this stage. Over the next two stages its count drops by another 27 as N₂ continues to accumulate.

|Formula|Start|End of early stage|End of middle stage|End of late stage|
|---|---:|---:|---:|---:|
|H₄N|121|6|2|3|
|H₃N|95|149|149|148|
|H₂O|12|64|72|69|
|N₃O₄|149|40|19|13|
|NO₂|0|49|55|55|
|N₂|1|32|38|41|

Labels follow the output files, where H₃N denotes NH₃. Each entry counts molecules present at that point. Panel A uses `molecules.csv` to group columns in `species_count.csv` by formula and adds the counts within each group. For comparisons across runs, the mean over a common final window smooths out fluctuations. Here the last 13 frames average **70.31 water molecules**.

## 2　How does the bonding environment of hydrogen change?

Panel B subtracts the starting count from each series in `bond_count.csv`. N–H falls from 769 to 610 while O–H rises from 95 to 254. The curves mirror one another. **Hydrogen bound to nitrogen drops by 159 and hydrogen bound to oxygen rises by 159.** The first third accounts for 136 of that shift.

How much of the change appears in water? The net gain of 57 water molecules accounts for 114 O–H bonds, or 72% of the net increase. Other oxygen-containing species account for the remaining 45. Compare these two quantities across formulations to see how much of the increase in O–H bonds ends up in water.

## 3　How much activity lies behind the plateau?

Each row of `reaction_events.csv` describes a change between adjacent snapshots. For each event, subtract the number of water molecules among the reactants from the number among the products. Panel C sums gains and losses separately, showing both as positive amounts.

|Stage|All events|Events changing the water count|Water gained|Water lost|Net change|
|---|---:|---:|---:|---:|---:|
|Early|446|60|58|6|+52|
|Middle|394|13|11|3|+8|
|Late|351|5|1|4|−3|

**Only 5 late events change the water count.** During that same stage H₃N + N₃O₃ → H₃N₄O₃ occurs 18 times and the reverse occurs 16 times. Together they account for 34 events and contribute a net gain of two H₃N₄O₃ molecules. Use the sum of forward and reverse counts to compare channel activity and each channel’s net contribution to explain product accumulation.

## 4　Which changes connect through the network?

Panel D shows selected edges from `transfer_flow.csv`. Sum `atom_transfer` by ordered formula pair, then subtract the reverse sum. The arrow labels count net transfers of atoms between the two formulas. An atom can contribute at multiple times.

- **H₄N → H₃N** carries 500 atoms forward and 80 back, a net of 420. The formulas share both N and H. This edge mostly counts the part retained as H₄N becomes H₃N.
- **H₄N → H₂O** carries 62 forward and one back. Hydrogen is the only element common to both formulas. The net transfer between these species is therefore 61 hydrogen atoms.
- **N₃O₄ → N₃O₃** has a net transfer of 114. Look for all three changes together in the reaction table. The complete equation **2 H₄N + N₃O₄ → 2 H₃N + H₂O + N₃O₃** occurs eight times, all in the first third.

**Water accumulates early as hydrogen shifts from nitrogen to oxygen. H₄N supplies some of the hydrogen in water. Later, water gains and losses are both small while nitrogen-containing species continue to associate and separate.**

<a id="compare"></a>

## 5　How do I compare a dozen trajectories?

First, process the same trajectory at three cutoff scales to see which measurements depend on bond perception.

```bash
for r in 1.15 1.20 1.25; do
  ./bin/reax_tools_core -f test/energetic.xyz -r "$r" -o "output/scale-$r"
done
python3 examples/compare_runs.py output/scale-* --tail 13 > output/scales.csv
```

|Scale|Late mean H₂O|Late mean N₂|O–H gain|All events|H₃N + N₃O₃ ⇌ H₃N₄O₃ forward / reverse|H₄N → H₃N net atoms|
|---|---:|---:|---:|---:|---:|---:|
|1.15|70.31|46.92|159|1,116|9 / 9|424|
|1.20|70.31|40.31|159|1,191|67 / 66|420|
|1.25|70.31|36.85|159|1,364|121 / 117|408|

All three settings give the same late mean for water and the same net O–H gain. The mean N₂ count drops from 46.92 to 36.85 as the cutoff grows. Association and separation counts also vary sharply. **Water accumulation and hydrogen redistribution are the most consistent trends here.** When comparing N₂ production across conditions, check the ranking of conditions at each scale.

For example, suppose you have four formulations with three independent runs each. Save the results in directories such as `output/run-A1` and `output/run-A2`. This command gives one row per run and switches the network measurement to H₄N → H₂O.

```bash
python3 examples/compare_runs.py output/run-* --tail 13 \
  --species H4N,H3N,H2O,N3O4,NO2,N2 --bonds N-H,O-H,N-N \
  --channel 'H3N+N3O3=H3N4O3' --edge H4N,H2O > output/comparison.csv
```

1. **Match observation windows.** Use the same version, bond settings, sampling interval and duration. Choose the final window in physical time. Here `--tail 13` averages the last 13 saved frames. For different system sizes, consider reporting the net product gain per 100 initial reactant molecules.
2. **Measure variation within each formulation.** Each trajectory contributes one late mean. Plot all three independent values for each formulation with their mean and standard deviation. Compare differences between formulations with the spread among replicates.
3. **Explain the difference using panels A to D.** Do runs with more water also gain more O–H bonds? Does more hydrogen move from H₄N to water? When event counts rise, examine both directions of the channels that grew and their net contributions to the product.

The [comparison script](../examples/compare_runs.py) uses the exact formulas and bond headers from the original tables. It matches the full composition on both sides of a reaction. Repeat formulas for coefficients, as in `--channel 'H4N+H4N+N3O4=H3N+H3N+H2O+N3O3'`. With Matplotlib installed, run `python3 examples/plot_overview.py output/base` to redraw the example.

<details>
<summary>Optional prompt for an AI assistant investigating an outlier</summary>

Find the channels contributing most to the difference in net product counts between groups. Use atom IDs to check connectivity around the key frames, rapid reversals and cutoff sensitivity.

</details>
