# ReaxTools

English | [中文](README_zh.md)

ReaxTools is a local post-processing toolkit for ReaxFF, machine-learning-potential, AIMD, and other reactive molecular dynamics trajectories. It reads XYZ or LAMMPS dump files, identifies bonds and molecules, counts species, reaction events, and atom transfers by structure, and writes auditable CSV files and figures.

## Core features

| Feature | Example |
| --- | --- |
| Species abundance | <img src="test/example_figures/species.jpg" width="620" alt="Species abundance"> |
| Bond counts | <img src="test/example_figures/bonds.png" width="620" alt="Bond counts"> |
| Coordination number | <img src="test/example_figures/atomtypes.png" width="620" alt="Coordination number"> |
| Ring counts | <img src="test/example_figures/rings.png" width="620" alt="Ring counts"> |
| Reaction frequency | <img src="test/example_figures/reactions.png" width="620" alt="Reaction frequency"> |
| Reaction pathway | <img src="test/example_figures/reaction_view.jpg" width="620" alt="Reaction pathway"> |
| Transfer network | <img src="test/example_figures/transfer.png" width="620" alt="Transfer network"> |
| Key structures | <img src="test/example_figures/molecules.png" width="620" alt="Key structures"> |

## Installation and quick start

```bash
git clone https://github.com/tgraphite/reax_tools
cd reax_tools
bash install_reax_tools.sh
```

Dependencies:

- CMake 3.14+ and a C++17 compiler.
- Python 3.8+ with `numpy`, `pandas`, `matplotlib`, and `PyYAML`.
- Graphviz and PyGraphviz for network figures.
- RDKit is optional; it is used by the `molecules` command and by the 2D key-structure figures from `plot`.

The C++ core can also be built directly:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./bin/reax_tools_core -f test/energetic.xyz -o output
```

Typical usage:

```bash
reax_tools -f test/energetic.xyz -o output
reax_tools plot -f output
```

LAMMPS dump files require a type mapping:

```bash
reax_tools -f dump.lammpstrj -t C,H,O,N -o output
```

Common options:

| Option | Description |
| --- | --- |
| `-f, --traj` | Input trajectory, `.xyz` or `.lammpstrj` |
| `-o, --output` | Output directory |
| `-t, --types` | LAMMPS dump type order, e.g. `C,H,O,N` |
| `-r, --rescale-vdw` | Global vdW radius scale, default 1.2 |
| `-tr, --type-radius` | Per-element radius override, e.g. `N:1.5 O:1.6` |
| `-tv, --type-valence` | Per-element maximum valence override, e.g. `N:4 O:3` |
| `-nt, --threads` | Number of frame-processing threads |
| `--no-rings` | Disable ring detection |
| `--no-reactions` | Disable transfer-flow analysis |
| `--no-track-reactions` | Disable reaction-event tracking |
| `--dump N` | Write `frame_<id>.data` at 0-based indices 0, N, 2N, ... (file ids stay 1-based) |
| `--dumpxyz N` | Write one `<basename>.marked.xyz` at the same 0-based indices |
| `--mark-ring-atoms` | Store atom ring size instead of molecule id in `--dump` data |

### Triclinic cells and structure dumps

ReaxTools reads general triclinic cells from extended XYZ and restricted triclinic
boxes from LAMMPS dump files. XYZ `Lattice` values follow the OVITO/ASE
column-major convention: `ax ay az bx by bz cx cy cz`. LAMMPS dump tilt factors
`xy/xz/yz` are converted back to the real box bounds before wrapping atoms.

`--dump N` writes LAMMPS data files containing atoms, bonds, angles, and
dihedrals. Element type IDs are assigned once for the whole trajectory, so every
frame uses the same `type -> element` mapping. The molecule-ID column is sorted
by molecule size (largest first) so that independent molecules are easy to
distinguish. With `--mark-ring-atoms`
the same column stores the atom's smallest ring size instead; non-ring atoms are
0, and `--no-rings` (or its alias `--no-ring`) silently writes 0 for every atom.

`--dumpxyz N` writes a single multi-frame extended XYZ file with per-atom
`id`, `molecule`, `molsize`, `ringsize`, `formula`, `molmass`, and
`mol<Element>` fields. The file can be opened directly in OVITO. OVITO 3.15
skips the optional string `formula` column with a warning but reads all numeric
fields; OVITO 3.17 supports the string column as well. The `mol<Element>`
columns are fixed from `-t/--types` or the first frame, so keep the element
composition constant across the trajectory (the usual reactive-MD case).

Plotting commands:

```bash
reax_tools plot -f output
reax_tools counts -f output
reax_tools events -f output
reax_tools network -f output
reax_tools flow -f output
reax_tools focus -f output
reax_tools molecules -f output
reax_tools summary -f output
```

`plot` generates all recommended figures in one pass.

## Performance (v2.4)

ReaxTools 2.4 introduces a rewritten C++17 core with near-linear $O(N)$ scaling from 10K to 10M atoms per frame:

- **O(1) reaction tracking**: atom-indexed lookup replaces the $O(M^2)$ active-molecule scan, with linear-time event atom-overlap aggregation.
- **Fast ring detection**: Euler / 2-core pruning, canonical DFS symmetry breaking, and 64-bit bitmask minimal-ring filtering.
- **Fast canonical SMILES**: zero-allocation fast paths for 1–2 heavy-atom species plus a thread-local exact graph cache.
- **Zero-copy I/O & parallel pipeline**: POSIX `mmap` / buffered line parsing, contiguous atom/bond/molecule storage with cross-batch `System` reuse, CSR half-shell neighbor lists (including mixed-PBC slabs such as `pp pp ff`), and a persistent worker thread pool.

Replicated 5-frame energetic-MD scaling benchmark (Release `-O3`, local ext4):

| System size | v2.3 (`-nt 4`) | v2.4 (`-nt 1`) | v2.4 (`-nt 4`) | Speedup (`-nt 4` / `-nt 1`) |
| --- | ---: | ---: | ---: | ---: |
| 10K atoms (10,368) | 0.330 s | 0.033 s | 0.027 s | 12.2× / 13.1× |
| 31K atoms (31,104) | 2.663 s | 0.092 s | 0.082 s | 32.5× / 33.9× |
| 104K atoms (103,680) | 43.201 s | 0.454 s | 0.291 s | **148.5×** / **103.5×** |
| 1.0M atoms (995,328) | ~1.22 hr* | 5.211 s | 3.768 s | ~1,168×* |
| 3.0M atoms (2,985,984) | ~11.1 hr* | 16.281 s | 11.685 s | ~3,415×* |
| 10M atoms (9,953,280) | ~5.1 day* | 65.312 s | —† | ~7,262×* (`-nt 1`) |

\* v2.3 runtimes above 104K atoms are extrapolated from its measured $O(N^2)$ fit; v2.4 runtimes are directly measured up to 10M atoms.  
† For multi-million-atom single frames on 32 GB RAM machines, use `-nt 1` to keep only one frame in memory and avoid swap overhead.

## Current limitations

1. LAMMPS dump files must use a restricted triclinic box; the optional
   `ITEM: BOX BOUNDS general triclinic` form is rejected with an error.
2. Electronic structure is not included.
3. Only constitutional isomers of small and medium molecules are resolved.

## Community publications

As of October 2026, the community has published more than 20 related works. A selection is listed below.

| System | Paper | Link |
| --- | --- | --- |
| Thermal degradation of amine solutions for CO2 capture | Thermal degradation and inhibition of long-chain triamines for CO2 capture, `Chem. Eng. J.` 2026 | [DOI](https://doi.org/10.1016/j.cej.2026.174329) |
| Plasma graphene nanoflakes | Experimental and ReaxFF MD simulation study on plasma gas-phase synthesis of graphene nanoflakes, `Diamond Relat. Mater.` 2025 | [DOI](https://doi.org/10.1016/j.diamond.2025.113141) |
| Three-phase gel foam for fire suppression | Optimization and performance assessment of an eco-friendly three-phase gel foam for liquid fires, `Colloids Surf. A` 2026 | [DOI](https://doi.org/10.1016/j.colsurfa.2026.141146) |
| Ethanol on Al(111) | Adsorption and thermal decomposition mechanisms of ethanol on Al(111), `J. Anal. Appl. Pyrolysis` 2026 | [DOI](https://doi.org/10.1016/j.jaap.2026.107932) |
| Pulsed-potential restructuring of Cu surfaces | Atomistic Origin of Non-equilibrium Surface Restructuring on Copper under Pulsed Potentials, `JACS` 2026 | [DOI](https://doi.org/10.1021/jacs.6c09411) |
| Huadian oil shale kerogen pyrolysis | A ReaxFF molecular dynamics study on the bond cleavage priority in the pyrolysis process of Huadian oil shale kerogen, `Fuel` 2026 | [DOI](https://doi.org/10.1016/j.fuel.2026.141081) |
| Cellulose steam gasification | Fe2O3-assisted steam gasification of cellulose: a ReaxFF molecular dynamics study, `Process Saf. Environ. Prot.` 2026 | [DOI](https://doi.org/10.1016/j.psep.2026.109259) |

## Citation

Hanxiang Chen, ReaxTools: A high-performance ReaxFF/AIMD trajectory analysis tool based on graph theory. https://github.com/tgraphite/reax_tools [Computer Software], retrieved on [date], or a similar citation.
