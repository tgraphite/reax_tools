# ReaxTools 2.4.1

**English** · [中文](README_zh.md) · [Worked example](docs/walkthrough.md) · [Release notes](CHANGELOG.md)

ReaxTools identifies molecules, counts bonds and rings, and follows atoms through reactive molecular dynamics trajectories. It accepts XYZ and LAMMPS dump files from ReaxFF, machine-learned potentials and AIMD. The analysis uses coordinates, elements and coordination limits. It does not require force-field bond orders.

**New here?** [N₂O appears 105 times in this trajectory. Why are only 13 molecules left?](docs/walkthrough.md) Start from 40 frames of coordinates, balance the events, identify 37 distinct groups of atoms and trace the two nitrogen atoms back to an existing N–N unit.

[![Three ways to count N₂O and a short N–O contact](docs/n2o.png)](docs/walkthrough.md)

> **Upgrading from 2.4**　Competing bonds are now optimized together. In the bundled example the event count changes from 1,417 to 1,191. Reprocess comparison runs from the raw trajectories with the same version and settings, using fresh output directories.

## First run

On Linux or WSL, use CMake 3.14+ and a C++17 compiler. If you have a release archive, start in its extracted project directory. To clone the repository first, run these two commands.

```bash
git clone https://github.com/tgraphite/reax_tools
cd reax_tools
```

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target reax_tools_core -j 4
./bin/reax_tools_core --version
./bin/reax_tools_core -f test/energetic.xyz -o output/base -nt 4 --dump 1 --dumpxyz 1
python3 examples/trace_n2o.py output/base
```

The core runs independently. The last command uses only the Python 3.8+ standard library. Check `output/base/reax_tools.log` for 40 accepted frames of 2,592 atoms, zero skipped frames, 140 structures, 103 formulas, 1,191 events and 692 transfer edges. Follow the [walkthrough](docs/walkthrough.md) to interpret them.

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
./bin/reax_tools_core -f dump.lammpstrj -t C,H,O,N -o output/run1
./bin/reax_tools_core --help
```

- **Atom identity** must persist between frames. XYZ without IDs uses row order. For numeric LAMMPS types, `-t` lists the elements in type order, starting at 1.
- **Coordinates and cell** use Å. Extended XYZ supports general triclinic cells, with `Lattice` ordered as `ax ay az bx by bz cx cy cz`. LAMMPS supports orthogonal boxes and restricted triclinic boxes with `xy xz yz`. General triclinic dump headers are unsupported. Only periodic axes use images. Fixed and shrink-wrapped faces, including mixed `f`, `s` and `m` pairs, are nonperiodic.
- **Time and gaps** use saved frame numbers starting at 1. Incomplete frames with fewer atoms than declared trigger a warning and are skipped. Accepted frames are numbered consecutively. Check `incomplete_frames_skipped`. The core logs `--timestep` and `--sampling-freq` as metadata. Events have no lifetime filter.
- **Resources** default to four frame workers. Try `-nt 1` for large systems and `--no-rings` when rings are unnecessary. Dense competition can increase both runtime and memory. Measure a short segment before choosing concurrency.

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

## Read the results

|File|Question|
|---|---|
|`reax_tools.log`|Which version, command, settings and accepted frame count were used?|
|`molecules.csv`, `species_count.csv`|How many of each structure are present? Join on structure IDs as strings to preserve every digit.|
|`bond_count.csv`, `atom_bonded_num_count.csv`, `ring_count.csv`|Which element pairs, coordination counts and 5–8 membered rings change?|
|`reaction_events.csv`|Which molecules change together? The frame number identifies the later snapshot.|
|`reaction_event_pairs.csv`|How many atoms does each reactant share with each product within one event?|
|`transfer_flow.csv`|How often does each directed structure pair occur, and how many atoms does it carry in total?|
|`frame_*.data`, `*.marked.xyz`|Which atoms and bonds change? Track atom IDs across frames. Molecule ranks are frame-local.|

**Bond perception.** The core maximizes total edge weight under coordination limits. Each candidate has weight `max(1, round(10⁶ × (1 − d²/R²)))` for pair cutoff R. It keeps only bonds shared by all optimal assignments. A symmetric site may have spare capacity. For the same candidate graph and integer weights, relabeling atoms and mapping back preserves the bonds. Reapplying selection to those bonds also leaves them unchanged. See [algorithm and tests](docs/bonding.md).

**Identity and events.** Explicit-hydrogen connectivity distinguishes [constitutional isomers](test/isomer_probe/README.md). Components above 200 atoms or without a canonical representation use formula-level identity. These graphs cannot establish physical bond order, charge, spin or stereochemistry. An event requires a change of structure identity for at least one atom. A pure exchange between identical species updates membership silently. Larger events can still contain self-loops. Multiple physical steps can occur between snapshots.

Marked XYZ provides `id`, `molecule`, `molsize`, `ringsize`, `formula`, `molmass` and `mol<element>` columns. The element list follows `-t` or the first frame. Some OVITO versions skip the string formula field while reading the numeric fields. Element type IDs in data dumps persist across frames.

## Citation

Hanxiang Chen. [ReaxTools](https://github.com/tgraphite/reax_tools), version 2.4.1, computer software. Report the sampling interval, radii, coordination limits and frame range used in your analysis.
