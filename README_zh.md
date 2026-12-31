# ReaxTools 2.4.1

[English](README.md) · **中文** · [轨迹解读教程](docs/walkthrough_zh.md) · [版本说明](CHANGELOG.md)

ReaxTools 从反应分子动力学轨迹中统计物种含量、化学键和反应次数，绘制反应网络。把不同温度、配方或初始构型的结果放到一张表里，就能比较产物积累、成键变化和主要反应通道。

**[水的含量已经趋稳，体系还在发生什么变化？](docs/walkthrough_zh.md)** 示例轨迹里，水分子数从 12 增至 69，前段就净增了 52 个。到了后段，351 个反应事件里只有 5 个改变了水分子数。跟着四张图看氢如何重新分配，再把同一套指标用于多组轨迹。

[![物种含量、键数变化、水分子收支与反应网络](docs/overview_zh.png)](docs/walkthrough_zh.md)

支持 ReaxFF、机器学习势和 AIMD 生成的 XYZ 或 LAMMPS dump。成键分析使用坐标、元素和配位上限，无需力场键级。

## 第一次运行

Linux 或 WSL 下需要 CMake 3.14+ 和 C++17 编译器。已下载发布包的用户解压后从项目根目录执行编译命令即可。直接克隆时先运行以下两行。

```bash
git clone https://github.com/tgraphite/reax_tools
cd reax_tools
```

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target reax_tools_core -j 4
./bin/reax_tools_core -f test/energetic.xyz -o output/base
```

跟着[图解教程](docs/walkthrough_zh.md)解读结果。用 Python 3.8+ 标准库生成对比表，每条轨迹占一行。

```bash
python3 examples/compare_runs.py output/base --tail 13 > output/comparison.csv
```

比较多组轨迹时，把 `output/base` 换成 `output/run-*`，匹配各组的独立目录。示例指标包括水等物种的首末数量和末 13 帧均值、键数变化、反应正反向次数和指定物种间的净转移量。[按自己的体系选择指标](docs/walkthrough_zh.md#compare)。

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
./bin/reax_tools_core -f dump.lammpstrj -t C,H,O,N -o output/run-01
./bin/reax_tools_core --help
```

- **原子身份**　追踪要求同一物理原子跨帧使用相同 ID。无 ID 的 XYZ 用行号，需保持行序。LAMMPS 数值类型按 `-t` 映射，上例 1 为 C，2 为 H，以此类推。
- **坐标与晶胞**　距离单位为 Å。扩展 XYZ 支持一般三斜晶胞，`Lattice` 顺序为 `ax ay az bx by bz cx cy cz`。LAMMPS 支持正交盒和带 `xy xz yz` 的 restricted triclinic 盒，暂不支持 general triclinic dump。只有周期轴使用周期镜像，`f`、`s`、`m` 及其混合面按非周期处理。
- **时间与缺帧**　帧号从 1 开始。原子数不足的帧会警告并跳过，后续有效帧连续编号。`--timestep` 和 `--sampling-freq` 仅记入日志。
- **资源**　默认 4 线程。大体系先试 `-nt 1`，需要时用 `--no-rings`。高配位竞争可能增加求解时间和内存。以短片段实测后再决定并发度。

<details>
<summary>分析参数与结构导出</summary>

|参数|含义|
|---|---|
|`-r 1.2`|全局截断缩放。候选条件为距离严格小于缩放系数乘两元素半径的平均值|
|`-tr N:1.5 O:1.6`|覆盖指定元素的半径，单位 Å|
|`-tv N:4 O:3`|覆盖允许的最大近邻数|
|`--no-rings` 或 `--no-ring`|关闭环检测|
|`--no-track-reactions`|省略事件、配对和转移表。旧选项 `--no-reactions`、`--stable-time` 会警告并忽略|
|`--dump N`|导出第 1、1+N、1+2N… 帧的 LAMMPS data，含原子、键、角、二面角|
|`--dumpxyz N`|按相同间隔写入一个多帧 `<文件名>.marked.xyz`|
|`--mark-ring-atoms`|将 data 的 molecule-ID 改写为最小检测环尺寸，未入环或关闭检测时为 0|

</details>

## 读懂结果

|文件|适合回答的问题|
|---|---|
|`molecules.csv`、`species_count.csv`|哪些物种持续积累，哪些先增加后减少？|
|`bond_count.csv`、`atom_bonded_num_count.csv`、`ring_count.csv`|哪些元素对、近邻数和 5–8 元环在变化？|
|`reaction_events.csv`|哪些分子在同一帧间隔内共同发生变化？事件的 `frame` 指变化后的帧|
|`transfer_flow.csv`|有向结构对出现多少次，累计传递多少个原子？|

同一套设置下，重复分析同一条轨迹会得到一致的统计结果。跨版本比较时请用同一版本重新分析各组轨迹。[升级说明](CHANGELOG.md) · [成键方法](docs/bonding.md)

<details>
<summary>结构识别、逐帧数据与日志</summary>

|文件|适合回答的问题|
|---|---|
|`reax_tools.log`|版本、命令、设置和接收帧数是否符合预期？|
|`reaction_event_pairs.csv`|同一事件的反应物与产物各共享多少个原子？|
|`frame_*.data`、`*.marked.xyz`|具体是哪几个原子、哪条边发生变化？跨帧追踪用原子 ID，分子排序号只在当帧有效|

程序按显式氢的连通关系区分[构造异构体](test/isomer_probe/README.md)。超过 200 个原子或无法规范化时按分子式识别。键级、电荷、自旋和立体化学需要额外信息。事件要求至少一个原子的所属结构种类改变。同种分子间纯交换只更新归属。

标记 XYZ 含 `id`、`molecule`、`molsize`、`ringsize`、`formula`、`molmass` 和 `mol<元素>`。元素列由 `-t` 或第一帧决定。部分 OVITO 版本会跳过字符串 `formula`，仍可读取数值列。data 的元素类型编号跨帧固定。

</details>

## 引用

Hanxiang Chen. [ReaxTools](https://github.com/tgraphite/reax_tools), 2.4.1，计算机软件。请同时报告轨迹保存间隔、半径、配位上限和实际分析帧范围。
