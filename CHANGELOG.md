# ReaxTools 2.4.1

[English guide](README.md) · [中文说明](README_zh.md)

## Upgrade notes

**Re-run trajectories before comparing results.** Bond perception now considers all candidates within the geometric cutoff and solves shared coordination constraints jointly. This replaces the first-ten-neighbors limit and atom-order-dependent selection in 2.4. Only bonds common to all maximum-weight solutions are retained. A tied site can remain undercoordinated. There is no new switch or extra diagnostics file.

|Default analysis of `test/energetic.xyz`|2.4 at `8283bc8`|2.4.1|
|---|---:|---:|
|Frames|40|40|
|Structure IDs|183|140|
|Formulas|126|103|
|Events|1,417|1,191|
|Directed transfer edges|1,078|692|

These are regression results for this input. A lower count alone does not establish greater chemical accuracy. Use fresh output directories, retain the raw trajectory and record settings. Rebuild the core after updating the wrapper. Check `./bin/reax_tools_core --version` and the run log. The software version is 2.4.1, the log schema remains 2.1, and the obsolete `max_neighbors` entry is gone.

- The native C++17 solver needs no Boost, external matching library or C++20. [Design and regression tests](docs/bonding.md)
- Incomplete atom blocks are skipped with a warning. Accepted frames have continuous numbering and the log reports skips. Fixed and shrink-wrapped LAMMPS boundaries are nonperiodic.
- `--no-track-reactions` suppresses events, pairs and transfer flow. The obsolete `--no-reactions` and `--stable-time` are ignored with warnings. Pure exchanges between identical species update membership without adding a reaction.
- Summary and default plots honor disabled outputs. Network titles distinguish net transfers from complete events. The default layout uses seeded `fdp` with `vpsc` overlap removal. Empty filtered networks retain their CSV and skip rendering. Explicitly requested self-loops survive reverse-edge cancellation.
- The [worked example](docs/walkthrough.md) includes raw-data checks, frame-level atom tracing, cutoff sensitivity and reproducible figures. Historical run directories remain in Git and are omitted from release archives.

## 中文升级说明

**同一项研究请统一版本重算。** 2.4.1 解除只保留前 10 个近邻的限制，联合求解配位竞争。并列时只保留所有最优解共有的边，允许少配位。上表为默认示例的实测变化，事件数下降本身不能证明化学准确性提高。更新后请重新编译核心，在新目录中分析。日志中的软件版本为 2.4.1，格式版本仍为 2.1。

缺原子的帧会警告、跳过并计入日志。有效帧重新连续编号。LAMMPS 固定和收缩边界按非周期处理。关闭追踪请用 `--no-track-reactions`。汇总和绘图会识别关闭的输出项，网络图默认显示净转移。详见[从轨迹到机理的完整示例](docs/walkthrough_zh.md)。
