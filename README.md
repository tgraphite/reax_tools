# ReaxTools 2.4.1

**English** · [中文](README_zh.md) · [Worked example](docs/walkthrough.md) · [Release notes](CHANGELOG.md)

ReaxTools tracks molecule counts, bonds and reaction events in reactive molecular dynamics trajectories and maps the reaction network. Compare product accumulation and reaction channels across temperatures, formulations or starting structures in one table.

**[What keeps changing when the water count levels off?](docs/walkthrough.md)** In the sample trajectory, the water count grows from 12 to 69. The first third accounts for a net gain of 52. By the final third, just 5 of 351 events change the water count. Follow the four panels to see how hydrogen redistributes, then compare the same measurements across runs.

[![Molecules, changes in bond counts, water balance and selected network edges](docs/overview.png)](docs/walkthrough.md)

ReaxTools reads XYZ and LAMMPS dumps from ReaxFF, machine-learned potentials and AIMD. Bond perception uses coordinates, elements and coordination limits without requiring force-field bond orders.

## First run

On Linux or WSL, use CMake 3.14+ and a C++17 compiler. If you have a release archive, start in its extracted project directory. To clone the repository first, run these two commands.

```bash
git clone https://github.com/tgraphite/reax_tools
cd reax_tools
```

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target reax_tools_core -j 4
./bin/reax_tools_core -f test/energetic.xyz -o output/base
```

Follow the [illustrated walkthrough](docs/walkthrough.md) from water counts to the reaction network. The Python 3.8+ standard library is enough to build a table with one row per run.

```bash
python3 examples/compare_runs.py output/base --tail 13 > output/comparison.csv
```

For multiple runs, replace `output/base` with `output/run-*` to match their individual directories. The example compares initial and final counts, means over the last 13 frames, changes in bond counts, forward and reverse event counts and net transfers. [Choose measurements for your system](docs/walkthrough.md#compare).

### Install plotting tools

`bash install_reax_tools.sh` builds the core, installs [Python dependencies](bin/requirements.txt) in a project-local `venv` and adds `bin` to the shell startup file. It tries a user-level install if virtual environment creation fails. PyGraphviz requires Graphviz and development headers. On Debian or Ubuntu, install `cmake g++ python3-dev python3-venv graphviz libgraphviz-dev` first. RDKit is optional for 2D molecule drawings.

```bash
bash install_reax_tools.sh
./bin/reax_tools summary -f output/base
./bin/reax_tools plot -f output/base
```

Individual commands include `counts`, `events`, `network`, `flow`, `focus` and `molecules`. See `./bin/reax_tools network --help` for filters. Some plots use cleaned or filtered tables. Use the raw CSVs to check quantitative balances. [Gallery and application papers](docs/gallery.md)

## Analyze your own trajectory

```bash
./bin/reax_tools_core -f dump.lammpstrj -t C,H,O,N -o output/run-01
./bin/reax_tools_core --help
```

- **Atom identity** must persist between frames. XYZ without IDs uses row order. For numeric LAMMPS types, `-t` lists the elements in type order, starting at 1.
- **Coordinates and cell** use Å. Extended XYZ supports general triclinic cells, with `Lattice` ordered as `ax ay az bx by bz cx cy cz`. LAMMPS supports orthogonal boxes and restricted triclinic boxes with `xy xz yz`. General triclinic dump headers are unsupported. Only periodic axes use images. Fixed and shrink-wrapped faces, including mixed `f`, `s` and `m` pairs, are nonperiodic.
- **Time and gaps** use saved frame numbers starting at 1. Incomplete frames with fewer atoms than declared trigger a warning and are skipped. Accepted frames are numbered consecutively. The core logs `--timestep` and `--sampling-freq` as metadata. Events have no lifetime filter.
- **Resources** default to four frame workers. Try `-nt 1` for large systems and `--no-rings` when rings are unnecessary. Dense competition can increase both runtime and memory. Measure a short segment before choosing concurrency.

<details>
<summary>Analysis options and structure export</summary>

|Option|Effect|
|---|---|
|`-r 1.2`|Global scale. A candidate distance must be strictly below the scale times the mean of the two elemental radii|
|`-tr N:1.5 O:1.6`|Override elemental radii in Å|
|`-tv N:4 O:3`|Override coordination limits, independent of oxidation state|
|`--no-rings` or `--no-ring`|Disable ring detection|
|`--no-track-reactions`|Omit events, event pairs and transfer flow. Legacy `--no-reactions` and `--stable-time` warn and are ignored|
|`--dump N`|Write LAMMPS data at frames 1, 1+N, 1+2N… with atoms, bonds, angles and dihedrals|
|`--dumpxyz N`|Write the same frames to a single multi-frame `<basename>.marked.xyz`|
|`--mark-ring-atoms`|Replace the data molecule-ID with the smallest detected ring size, or 0 if absent or disabled|

</details>

## Read the results

|File|Question|
|---|---|
|`molecules.csv`, `species_count.csv`|Which species accumulate, and which rise and fall?|
|`bond_count.csv`, `atom_bonded_num_count.csv`, `ring_count.csv`|Which element pairs, coordination counts and 5–8 membered rings change?|
|`reaction_events.csv`|Which molecules change together? The frame number identifies the later snapshot.|
|`transfer_flow.csv`|How often does each directed structure pair occur, and how many atoms does it carry in total?|

Repeated analysis of the same trajectory with the same settings gives consistent counts. Use one version across all runs in a comparison. [Upgrade notes](CHANGELOG.md) · [Bond perception](docs/bonding.md)

<details>
<summary>Structure identity, per-frame data and run log</summary>

|File|Question|
|---|---|
|`reax_tools.log`|Which version, command, settings and accepted frame count were used?|
|`reaction_event_pairs.csv`|How many atoms does each reactant share with each product within one event?|
|`frame_*.data`, `*.marked.xyz`|Which atoms and bonds change? Track atom IDs across frames. Molecule ranks are frame-local.|

Explicit-hydrogen connectivity distinguishes [constitutional isomers](test/isomer_probe/README.md). Components above 200 atoms or without a canonical representation use formula-level identity. Bond order, charge, spin and stereochemistry require additional information. An event requires a change of structure identity for at least one atom. Pure exchange between identical species updates membership silently.

Marked XYZ provides `id`, `molecule`, `molsize`, `ringsize`, `formula`, `molmass` and `mol<element>` columns. The element list follows `-t` or the first frame. Some OVITO versions skip the string formula field while reading the numeric fields. Element type IDs in data dumps persist across frames.

</details>

## Citation

Hanxiang Chen. [ReaxTools](https://github.com/tgraphite/reax_tools), version 2.4.1, computer software. Report the sampling interval, radii, coordination limits and frame range used in your analysis.
