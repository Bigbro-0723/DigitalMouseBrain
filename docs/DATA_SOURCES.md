# 数据来源、版本与许可

所有输入都在 `data/raw/`，`data/derived/manifest.json` 记录 URL、版本、许可、字节数与 sha256。

## 1. Allen CCF 2017 结构本体

- 文件：`data/raw/allen_ccf2017_structure_graph.json`（637,735 B）
- URL：`http://api.brain-map.org/api/v2/structure_graph_download/1.json`
- 版本：ontology id 1，CCF 2017（`structure_graph_download/1`，含 1327 个结构，root id 997）
- 物种：Mus musculus
- 许可：Allen Institute Terms of Use（<https://alleninstitute.org/terms-of-use>），需署名
- 核验：JSON `msg[0]` 为单根树；`SSp` = id 322，`SSp-bfd` = 329，`Isocortex` = 315（与 CCF 2017 一致）

## 2. Allen CCF 2017 标注体（10 µm）

- 文件：`data/raw/annotation_10.nrrd`（32,802,468 B）
- URL：`https://download.alleninstitute.org/informatics-archive/current-release/mouse_ccf/annotation/ccf_2017/annotation_10.nrrd`
- 版本：`ccf_2017/annotation_10`，sizes `1320 × 800 × 1140`，uint32，gzip，间距 10 µm
- 许可：同上
- 轴序核验（本项目实测）：axis0 = AP（MOB 位于 0.3–2.7 mm，小脑 10.1–12.4 mm）、axis1 = DV（0 = 背侧；皮层 0.5–2.5 mm，CP 2.6–5.8 mm）、axis2 = ML（中线 ≈ 5.70 mm，双侧结构跨 1.4–10 mm）；与社区惯用的 `ann[ap, dv, ml]` 一致
- 位置抽样核验：`MOp 2.8–6.1 mm`、`SSp 5.7–7.8 mm`、`VISp 7.7–10.2 mm`，前后顺序正确；`(6700, 1500, 3000) µm → SSp-bfd5`
- 已知性质：标注为**叶级**结构，`Isocortex`/`SSp` 等父结构自身 0 体素，需按后代聚合；0 表示脑外（58%）

## 3. 神经投射（非血管示范数据）

- 来源：Allen Mouse Brain Connectivity Atlas
- 接口：`ProjectionStructureUnionize`，`is_injection=true` 的行给出注射结构
- 已入库实验：`170720189`、`305836136`、`305926738`（注射落在 SSp 各层，如 SSp-bfd1 = 981、SSp-bfd2/3 = 201）
- 缓存：`data/derived/cache/allen_conn_injections.json`、`allen_conn_<id>.json`（共约 4.1 MB）
- 许可：Allen Institute Terms of Use
- 语义：`projection_density` 为结构级群体投射密度（AAV + 连续双光子 + CCF 配准），**不是**单细胞连接组；左/右半球行按均值聚合，`projection_volume` 求和

## 4. 血管网络

- 文件：`data/raw/Boas2014_brain_network.dat`（364,324 B）
- URL：`https://raw.githubusercontent.com/secomb/AddNetworkBdySegs/master/Network.dat`
- 版本：`AddNetworkBdySegs@master`（Secomb lab，T.W. Secomb, 2019）
- 文件首行自述：`Brain network from Boas2014 image stack via Amira HxSpatialGraph`
- 规模：610 × 610 × 660 µm，4870 段，4088 节点；字段为 `name, type, start_node, end_node, diameter_um, flow_nl_min, hematocrit` 与节点 `x,y,z` µm
- 来源链：Boas lab（MGH）双光子血管造影 → Amira HxSpatialGraph 追踪 → AnalyzeAmiraFile → AddNetworkBdySegs 补边界段
- **许可：仓库没有 LICENSE 文件**。作者在 `NetFlowV2` README 中写明"免费使用、风险自负、欢迎致谢"，本仓库同样未声明商业许可。→ **如需公开再分发，先联系 T.W. Secomb 确认，或替换为有明确 CC BY 许可的血管数据。**
- 物种/脑区：文件未写物种。按 Boas lab 小鼠皮层 2P 造影的来源推断为 **Mus musculus（inferred）**，挂在 SSp 仅因解剖来源，状态 `inferred`。**未与原论文核实**——这是本版最需要人工确认的一项。

## 5. 未接入（覆盖缺口）

| 模态 | 缺口 | 阻碍 |
|---|---|---|
| cells | 无细胞组成/密度数据 | v0.1 只能给出 `not_covered`，无法回答细胞计数问题 |
| fluid | 无 CSF/脑室/间质区室数据 | 只有 schema 与 CCF 脑室结构的存在性 |
| vasculature | 无边界压力/流量、无逐段直径复核、无全脑血管 | v0.2 边界条件只能假设；不能做全脑血流 |
| projections | 只有 SSp；无细胞级连接组 | 其他脑区的投射问题无法回答 |

## 6. 参考实现（仅用于核对公式，不参与计算）

为避免凭记忆写经验公式，下载了作者本人的三个小文件到 `data/raw/reference/`（合计约 4.5 KB）：

| 文件 | 用途 | 许可 |
|---|---|---|
| `viscor.cpp` | Pries–Secomb 1994 表观黏度的权威实现，`refbrain/hemodynamics.py::pries_secomb_viscosity` 逐行对照 | 同一仓库（NetFlowV2），作者声明"free to use at your own risk"、欢迎致谢，非商业 |
| `RheolParams.dat` | 公式参数（`cpar`、`viscpar`、`vplas`、`optw`） | 同上 |
| `flow.cpp` | 黏度/流量求解流程的参考结构 | 同上 |

这些文件只作为公式依据记录，v0.2 的求解器是本项目独立实现的（`refbrain/hemodynamics.py`），并用解析解与 SI 单位换算独立验证，不复用其代码。

