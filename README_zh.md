# ReaxTools 2.4.1

[English](README.md) · **中文** · [轨迹解读教程](docs/walkthrough_zh.md) · [版本说明](CHANGELOG.md)

ReaxTools 从反应分子动力学轨迹中识别分子、统计键和环，并按原子归属追踪反应。输入可以是 ReaxFF、机器学习势或 AIMD 生成的 XYZ 或 LAMMPS dump。成键依据是坐标、元素和配位上限，分析时无需提供力场键级。

**第一次使用，建议从这个问题开始。** [一条轨迹里，N₂O 出现了 105 次，为什么最后只有 13 个？](docs/walkthrough_zh.md) 教程从 40 帧原始坐标出发，核对反应收支，找出反复出现的 37 组原子，并追查两个氮是否来自同一个已有的 N–N 骨架。

[![N₂O 的三种计数和一次短暂的 N–O 接触](docs/n2o_zh.png)](docs/walkthrough_zh.md)

> **从 2.4 升级**　多条候选键争用同一原子时，2.4.1 改为联合求解。示例轨迹的事件数由 1,417 变为 1,191。跨体系比较时，请用同一版本、同一设置重新处理原始轨迹，分别写入新目录。

## 第一次运行

Linux 或 WSL 下需要 CMake 3.14+ 和 C++17 编译器。已下载发布包的用户解压后从项目根目录执行编译命令即可。直接克隆时先运行以下两行。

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

核心程序可独立运行，最后一步只需 Python 3.8+ 标准库。打开 `output/base/reax_tools.log`，核对 40 帧、每帧 2,592 个原子、0 个跳过帧、140 个结构、103 个分子式、1,191 个事件和 692 条转移边。完整示例见[最佳实践](docs/walkthrough_zh.md)。

### 安装绘图功能

`bash install_reax_tools.sh` 会编译核心、安装 [Python 依赖](bin/requirements.txt) 并将 `bin` 加入 shell 启动文件。默认使用项目内的 `venv`，创建失败时尝试用户级安装。安装 PyGraphviz 需要 Graphviz 和开发头文件。Debian/Ubuntu 可先安装 `cmake g++ python3-dev python3-venv graphviz libgraphviz-dev`。RDKit 可选，用于二维分子结构图。

```bash
bash install_reax_tools.sh
./bin/reax_tools summary -f output/base
./bin/reax_tools plot -f output/base
```

也可以用 `counts`、`events`、`network`、`flow`、`focus`、`molecules` 单独出图。运行 `./bin/reax_tools network --help` 查看筛选参数。绘图会生成筛选或合并后的表，定量核算请使用原始 CSV。[图表示例与应用文献](docs/gallery.md)

## 分析自己的轨迹

```bash
./bin/reax_tools_core -f dump.lammpstrj -t C,H,O,N -o output/run1
./bin/reax_tools_core --help
```

- **原子身份**　追踪要求同一物理原子跨帧使用相同 ID。无 ID 的 XYZ 用行号，需保持行序。LAMMPS 数值类型按 `-t` 映射，上例 1 为 C，2 为 H，以此类推。
- **坐标与晶胞**　距离单位为 Å。扩展 XYZ 支持一般三斜晶胞，`Lattice` 顺序为 `ax ay az bx by bz cx cy cz`。LAMMPS 支持正交盒和带 `xy xz yz` 的 restricted triclinic 盒，暂不支持 general triclinic dump。只有周期轴使用周期镜像，`f`、`s`、`m` 及其混合面按非周期处理。
- **时间与缺帧**　帧号从 1 开始。原子数不足的帧会警告并跳过，后续有效帧连续编号。查看日志中的 `incomplete_frames_skipped`。`--timestep` 和 `--sampling-freq` 仅记入日志。没有寿命过滤。
- **资源**　默认 4 线程。大体系先试 `-nt 1`，需要时用 `--no-rings`。高配位竞争可能增加求解时间和内存。以短片段实测后再决定并发度。

|参数|含义|
|---|---|
|`-r 1.2`|全局截断缩放。候选条件为距离严格小于缩放系数乘两元素半径的平均值|
|`-tr N:1.5 O:1.6`|覆盖指定元素的半径，单位 Å|
|`-tv N:4 O:3`|覆盖允许的最大近邻数，不代表氧化态|
|`--no-rings` 或 `--no-ring`|关闭环检测|
|`--no-track-reactions`|省略事件、配对和转移表。旧选项 `--no-reactions`、`--stable-time` 会警告并忽略|
|`--dump N`|导出第 1、1+N、1+2N… 帧的 LAMMPS data，含原子、键、角、二面角|
|`--dumpxyz N`|按相同间隔写入一个多帧 `<文件名>.marked.xyz`|
|`--mark-ring-atoms`|将 data 的 molecule-ID 改写为最小检测环尺寸，未入环或关闭检测时为 0|

## 读懂结果

|文件|适合回答的问题|
|---|---|
|`reax_tools.log`|版本、命令、设置和接收帧数是否符合预期？|
|`molecules.csv`、`species_count.csv`|各结构每帧有多少？用字符串形式的结构 ID 对表，避免长整数丢失精度|
|`bond_count.csv`、`atom_bonded_num_count.csv`、`ring_count.csv`|哪些元素对、近邻数和 5–8 元环在变化？|
|`reaction_events.csv`|哪些分子在同一帧间隔内共同发生变化？事件的 `frame` 指变化后的帧|
|`reaction_event_pairs.csv`|同一事件的反应物与产物各共享多少个原子？|
|`transfer_flow.csv`|有向结构对出现多少次，累计传递多少个原子？|
|`frame_*.data`、`*.marked.xyz`|具体是哪几个原子、哪条边发生变化？跨帧追踪用原子 ID，分子排序号只在当帧有效|

**成键规则。** 对候选边同时最大化总权重，权重为 `max(1, round(10⁶ × (1 − d²/R²)))`，其中 R 为该元素对的截断。满足每个原子配位上限，并列时仅保留全部最优解共有的边。对称位点可能少配位。在候选图和量化权重相同的前提下，重编号后映回的边集不变，重复对已选边求解也不变。见[算法与测试](docs/bonding.md)。

**身份和反应。** 结构标识使用显式氢的连通图，支持[构造异构体](test/isomer_probe/README.md)。超过 200 个原子或无法规范化时按分子式识别。不能由此判定真实键级、电荷、自旋或立体化学。事件要求至少一个原子的所属结构种类改变。同种分子间纯交换只更新归属，涉及其他种类变化的事件仍可能含自环。快照间可以发生多步反应。

标记 XYZ 含 `id`、`molecule`、`molsize`、`ringsize`、`formula`、`molmass` 和 `mol<元素>`。元素列由 `-t` 或第一帧决定。部分 OVITO 版本会跳过字符串 `formula`，仍可读取数值列。data 的元素类型编号跨帧固定。

## 引用

Hanxiang Chen. [ReaxTools](https://github.com/tgraphite/reax_tools), 2.4.1，计算机软件。请同时报告轨迹保存间隔、半径、配位上限和实际分析帧范围。
