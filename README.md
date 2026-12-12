# 参考脑 Reference Brain — v0.1 结构版 + v0.2 稳态血流

成年小鼠参考脑：Allen CCF 2017 图谱做空间索引，示范区 **SSp（初级躯体感觉皮层）** 接入真实的神经投射数据与一段真实的小鼠皮层微血管网络（节点、连通、直径、可计算长度、单位）。v0.2 在**同一份脑图、同一张血管网、同一批标识**上做稳态血流，不另造演示网络。

不新增动物实验、不还原某一只动物、不需要 API key 或 GPU；首次取数据后完全离线可复现。

## 在线浏览

| 页面 | 地址 |
|---|---|
| 总览（SSp 结构 + v0.2 稳态血流） | https://bigbro-0723.github.io/DigitalMouseBrain/ |
| **全脑 3D：结构骨架 + 推断血管** | https://bigbro-0723.github.io/DigitalMouseBrain/brain3d.html |
| 全脑三视图 PNG | https://bigbro-0723.github.io/DigitalMouseBrain/whole_brain_montage.png |

浏览器需支持 WebGL2（Chrome/Edge 80+、Firefox 113+、Safari 16.4+）。页面是单文件自包含的，首次打开会下载 4 MB 并本地解码约 1.3 s，之后不联网也能用。

## 同步到 GitHub

```powershell
.\scripts\sync_github.ps1                  # 发布 docs/ → 提交 → 推送（30 秒）
.\scripts\sync_github.ps1 -Rebuild         # 先重建 3D 页面再推送（约 70 秒）
.\scripts\sync_github.ps1 -Message "..."   # 自定义提交信息
.\scripts\sync_github.ps1 -WhatIf          # 只打印将要做什么
```

脚本只提交该公开的东西：`data/raw/` 与大部分 `data/derived/` 仍在 `.gitignore` 里。
首次推送若报 `could not read Username`，在你自己的终端跑一次 `git push origin main`
并在弹出的浏览器里登录，凭据会缓存进 Git Credential Manager，之后脚本无需交互。

> GitHub Pages 只需在仓库里开一次：Settings → Pages → Source `Deploy from a branch`
> → Branch `main` / folder **`/docs`**。（GitHub 只提供 `/ (root)` 和 `/docs` 两个选择。）

## 快速开始

```powershell
# 只想看页面：双击 data/derived/demo.html 即可（自包含单文件，断网可用）
# 或本地起服务（推荐分享）：python -m http.server 8000 --directory docs  ->  http://localhost:8000/

python scripts/fetch_data.py            # ~34 MB，3 个输入，写 manifest + sha256
python scripts/build_reference.py       # ~6 s，峰值内存 ~9.3 GB，产出 SQLite
python -m refbrain.cli ask --region SSp --no-vessels   # 验收① 关闭血管层回答非血管问题
python -m refbrain.cli vessel RB:VES:BOAS2014-AMIRA:1  # 验收② 单段几何/单位/邻居/来源（v0.2 起同时给流量）
python scripts/run_acceptance.py        # v0.1 三项验收（第三条：断网重建到临时目录并与主库逐表比对）
python scripts/verify_solver.py         # v0.2 解析解验证（6 项）
python scripts/run_flow.py              # v0.2 两组边界条件，写入 flow_* 表
python scripts/run_acceptance_v02.py    # v0.2 四项验收
python -m unittest discover -s tests    # 85 个测试
python -m refbrain.cli atlas --slices 6 # 全脑图谱元数据（加 --png 重渲染三视图）
python -m refbrain.cli demo --out data/derived/demo.html   # 6.1 MB 离线演示（全脑图谱 + 结构/血流）
python -m refbrain.cli atlas --png --slices 12            # 重新渲染全脑三视图 PNG
python scripts/build_3d.py                                 # docs/brain3d.html 全脑 3D 结构骨架（3.65 MB）
python scripts/build_vessels_3d.py --min-mm3 1 --limit 120 --budget-vessels 60000
                                                           # docs/vessels3d.html 推断脑血管骨架（0.55 MB）
```

> 顺序注意：`build_reference.py` 会重建数据库，之后需要再跑 `run_flow.py` 才能恢复血流结果。

## 交付物

| 路径 | 内容 |
|---|---|
| [data/derived/refbrain.sqlite](data/derived/refbrain.sqlite) | 1327 结构、4870 血管段、4088 节点、9746 证据、2325 投射、6635 覆盖状态、2 次血流运行（4858 段 × 2） |
| [data/derived/whole_brain_montage.png](data/derived/whole_brain_montage.png) | **全脑结构图**：冠状 / 矢状 / 水平三视图，每格 1 mm 比例尺，SSp 用青色标出 |
| [data/derived/whole_brain_coronal.png](data/derived/whole_brain_coronal.png) · [sagittal](data/derived/whole_brain_sagittal.png) · [horizontal](data/derived/whole_brain_horizontal.png) | 单平面全脑切片（可单独引用） |
| [data/derived/demo.html](data/derived/demo.html) | 离线单文件：全脑图谱（可切平面/切片、悬停查询、点击锁定）+ 非血管问答 + 血管层（结构 / 血流 A / 血流 B）+ 缺口 + 许可 |
| [data/derived/acceptance_report.json](data/derived/acceptance_report.json) · [acceptance_v02.json](data/derived/acceptance_v02.json) | 验收实测 |
| [data/derived/solver_verification.json](data/derived/solver_verification.json) · [flow_report.json](data/derived/flow_report.json) | 解析解验证 · 血流运行与敏感性 |
| [docs/DATA_SOURCES.md](docs/DATA_SOURCES.md) · [METHOD.md](docs/METHOD.md) · [FLOW_MODEL.md](docs/FLOW_MODEL.md) · [MESH3D.md](docs/MESH3D.md) · [REPRODUCE.md](docs/REPRODUCE.md) | 来源许可 · 结构方法 · 血流模型 · **3D 骨架与推断血管** · 复现 |
| [PUBLISH.md](PUBLISH.md) · [THIRD_PARTY_DATA.md](THIRD_PARTY_DATA.md) | 打开与发布到 GitHub 的完整步骤 · 第三方数据许可（**必读**） |

## 能做什么（一句话版）

1. **查结构**：任给 CCF 坐标或脑区缩写，返回结构层级、体积、质心；全脑三视图里悬停/点击即可查任意像素属于哪个结构。
2. **查连接**：给定脑区（当前 SSp），按 Allen 连接组排序它投射最强的脑外靶区，每行带可追溯的证据 ID。
3. **查血管**：任给血管段 ID，返回长度/直径/半径/表面积、单位、两端节点坐标与度数、相邻段、来源状态（observed/derived）。
4. **查缺口**：每个结构 × 5 种模态的覆盖状态，`not_covered` 明确写出"缺什么、阻碍什么"。
5. **算血流**（v0.2）：在同一张网络上跑稳态 Poiseuille + Pries–Secomb 黏度，得到每段流量/方向/流速，并给出节点守恒残差与两组边界条件的敏感性。
6. **离线复现**：断网重建、无 API key、无 GPU。
7. **看 3D 骨架**（v0.1+）：[docs/brain3d.html](docs/brain3d.html) 从 Allen CCF 2017 标注体直接抽面，50 µm 分辨率、765,799 个面、223 个可点选结构，点一下即进入该脑区的结构/连接/血管/缺口面板。可沿任意角度剖切（冠状/水平/矢状 + 偏转 + 位置 + 薄层），剖面面板列出命中的结构。这是未来胶质细胞与跨脑区连接可视化的接缝。
8. **看推断血管网**（v0.2+）：[docs/vessels3d.html](docs/vessels3d.html) 116 个脑区各自**在自身标注掩膜内**长一棵穆雷定律树 + 镜像静脉树（98.3% 端点落在本脑区内，等价球生长只有 13.8%），共 55,656 段，因此皮层里也有血管。同样支持任意角度剖切/薄层，并报出当前剖面切到多少段血管。每条数据都带 observed / derived / inferred / assumed 标签，覆盖率与压力边界全部写出来。详见 [docs/MESH3D.md](docs/MESH3D.md)。


## 全脑结构图 vs 局部血管图（重要）

参考脑的两层**空间尺度不同**，这不是渲染遗漏：

| 层 | 覆盖范围 | 证据 |
|---|---|---|
| 结构（图谱） | **全脑** 13.2 × 8.0 × 11.4 mm，1327 个结构、672 个在标注体中有体素 | Allen CCF 2017 10 µm 标注体，全量摄入 |
| 结构（3D） | **全脑**，50 µm 边界网格，129 个 ≥1 mm³ 结构可点选 | 同一标注体，`refbrain/mesh3d.py` 抽面 |
| 投射 | 全脑靶区，但**注射起点仅 SSp**（3 个实验） | Allen Mouse Brain Connectivity Atlas |
| 血管（实测） | **局部** 610 × 610 × 660 µm（占全脑体积约 0.05%） | Boas2014 双光子块，Amira 追踪 |
| 血管（推断） | **全脑** 116 区、316.3 / 506.1 mm³（62%）、55,656 段，生长在各自标注掩膜内 | 由实测块统计量 + 穆雷定律 + 泊肃叶阻力生长，全部标记 inferred/assumed |
| 细胞、液体区室 | 无 | `coverage = not_covered` |

没有全脑血管网的**实测**原因（不是没做）：
- 开源可下载的全脑小鼠血管图（GB 级体素）在预算与许可上都不满足；可用的 Gagnon/VAN 数据集托管在 Google Drive，本机网络不可达（已实测超时）。
- 即使拿到体素图，还需要配准进 CCF 才能与图谱叠加；本项目拒绝在没有变换依据时做叠加（见 `registration` 表）。
- 因此**实测**血管层只保留一个真实块，并明确标注 `region_level_only`；**推断**网络单独成一页，从不冒充实测。
- 推断网络内部**没有被连接起来**：没有任何公开数据给出全脑血管连通拓扑，所以也没有编造这类边。

演示页第 0 栏就是全脑结构图，第 2 栏才是局部血管，两者不叠加，只在 SSp 名称层面关联。


## v0.1 实测（已通过）

| 项目 | 结果 |
|---|---|
| ① 关闭血管层回答非血管问题 | 9 ms，SQL 中血管表读取 **0** 次；SSp→VPM 0.1747、PO 0.1725、SSs6a 0.1692（带 Allen 实验级证据 ID） |
| ② 单段血管查询 | L=44.756 µm、D=6.746 µm、r=3.373 µm、S=948.57 µm²、两端节点、相邻段、observed+derived 证据链 |
| ③ 离线复现 | 禁用 `socket.connect` 后重建到临时目录：**7.4 s，rc=0**，6 张表行数完全一致、4870 个 segment ID 集合完全一致 |
| 构建 | 5.5–7.4 s / 峰值内存 9286 MB（10 µm 标注数组 4.8 GB 为主） |
| 网络统计 | 4870 段 / 4088 节点 / 150.69 mm / 直径 4.0–31.9 µm（中位 6.12）/ 5 个连通分量 |
| 全脑图谱 | 1327 结构 / 672 个在标注体中有体素 / 13.2 × 8.0 × 11.4 mm / 42% 体素已标注；三视图 + 4 张 PNG，渲染耗时 6.6 s |
| 测试 | **85/85 通过**（10 个专门验证全脑方向与切片打包，11 个验证 3D 网格编码，32 个验证推断血管与流量） |

## v0.2 实测（已通过）

模型：稳态层流 Poiseuille + Pries–Secomb 1994 表观黏度（逐字对照作者 `viscor.cpp`），固定 H_D=0.45，线性压力方程组直接求解。方程、单位、适用范围见 [docs/FLOW_MODEL.md](docs/FLOW_MODEL.md)。

| 项目 | 结果 |
|---|---|
| 解析解验证 | 6/6：单位常数（SI 独立换算，相对误差 <5e-4）、5 µm 毛细血管锚点（Q=0.465 nl/min、v=0.394 mm/s）、黏度行为、纯并联、双分支串并联、三代对称树 |
| 求解精度 | 三个网络求解案例的最大相对误差：纯并联 **0**、双分支 **1.7e-16**、三代树 **3.7e-15**（双精度舍入量级） |
| 真实网络运行 | 4072 节点 / 4858 段 / 4 入口 / 158 出口，**0.55–0.75 s**，峰值内存 285 MB |
| 节点流量守恒 | 最大残差 **6.3e-10 nl/min**（2.9e-10 × 平均段流量）；全局入–出不平衡 4.3e-10 nl/min |
| 速度 / Re | 中位 0.26 mm/s、p95 1.79 mm/s、最大 19.8 mm/s；Re 最大 **0.063**（Stokes 假设成立） |
| 量级自检 | 折算 CBF 1.26 ml/g/min（参考 ~1 ml/g/min），同数量级——只说明没算错量级，**不是生理验证** |
| 同一份数据 | 求解的 4858 个 segment ID 全部来自 v0.1；`flow_rows_outside_that_network = 0`，网络表仍只有 1 行 |
| 两组边界条件 | A（60→25/15 mmHg）vs B（60→10/10 mmHg）：方向一致 95.2%（**233 段反向**）、Pearson 0.999、秩相关 0.952、前 20 大流量段重合 19/20、总 \|Q\| 比 1.120 |
| 结论敏感性 | "哪几条主干承载主要流量"稳健（19/20）；"某条毛细血管的流向/排序"不稳健（4.8% 反向） |

一个诚实的发现：集合 A 中 **16/158 个"静脉出口"实际向内注入** 4.15 nl/min（1.3%），因为 25/15 mmHg 的深度梯度与局部拓扑冲突；集合 B 中为 0。边界条件内部一致性因此可检验，A 更差。

## 验收对应

| 验收项 | 证据 |
|---|---|
| v0.1 ① 关闭血管层回答非血管问题并溯源 | `check_non_vascular`：`vessel_tables_read = 0` |
| v0.1 ② 选段查几何/单位/邻居/来源 | `check_vessel` + demo 点击面板 |
| v0.1 ③ 他人离线复现 | `check_offline`：断网重建 rc=0，行数与 ID 集合逐一相同 |
| v0.2 先用解析解验证求解器 | `verify_solver.py` 6/6，网络案例相对误差 ≤3.7e-15 |
| v0.2 真实网络 + 守恒误差 | `run_acceptance_v02.py::real_network_conservation`：6.3e-10 nl/min |
| v0.2 不另造网络 | `single_network_reuse`：1 张网络、0 条越界流量记录 |
| v0.2 两组边界条件 + 敏感性 | `two_boundary_condition_sensitivity` + `flow_report.json` |

## 已知限制

1. **血管网仍是局部**（610×610×660 µm，约占全脑 0.05%）：全脑结构图已具备，全脑血管网没有可取的开源数据，且未做 CCF 配准。
2. **血管网许可不明确**：仓库无 LICENSE，作者只要求致谢/非商业；公开再分发前须联系 T.W. Secomb 或换数据。
2. 物种/脑区由文件头 `Boas2014 image stack` 推断为小鼠皮层，未与原论文核实。
3. 网络有 4 个 3–6 节点碎片，已显式剔除（无法承载入→出流）。
4. **v0.2 没有任何实测边界条件**：全部 `assumed`、文献量级锚定；结论必须与边界集合一起报告。
5. 4 µm 段（网络最小直径）处在 Pries–Secomb 经验式下界，η=18.5 cP 外推无依据，且这些段阻力最大。
6. 忽略血浆撤流、搏动、自动调节、血管顺应性；Re 很小惯性可忽略，但相分离会改变 Hct 分布。
7. 长度是端点直线距离（文件无中心线弧长），短段相对误差更大。
8. 只有一个 610×610×660 µm 皮层块；细胞组成与 CSF 区室仍为 `not_covered`。

## 下一步可选（未开始）

- 用有实测边界压力的数据集替换假设值，重跑同一套 ID。
- 引入相分离与流量相关 Hct，检查其对流量分布的影响。
- 扩展到多个皮层块，检验"主干流量排序"是否跨块稳定。
