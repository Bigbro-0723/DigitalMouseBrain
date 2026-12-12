# 方法与数据模型（v0.1）

## 1. 结构框架

```
structures ──< coverage            (结构 × 5 模态的状态)
     │
     ├──< projections             (Allen 连接组，结构级)
     └──< networks ──< vessels ──< vessel_nodes
                                └──< evidence（每条记录）
```

- `structures`：1327 个 CCF 结构，含层级 `parent_id`、体积、质心（10 µm 体素计数后按后代聚合）、Allen 官方配色。
- `coverage.structure_id × modality`：`anatomy / cells / projections / vasculature / fluid`，状态只有 `data_backed / atlas_only / not_covered / assumed`。**缺失不是 0**：不写数值，只写状态与原因。
- `registration`：网络与脑区的关联方式。v0.1 只有 `region_level_only`，`transform = none`。

## 1b. 全脑视图（`refbrain/wholebrain.py`）

结构层是**全脑**的，因此演示必须画出全脑，而不是只画 SSp 周围。实现：
- 轴序：`index[AP, DV, ML]`，10 µm 降采样 10× → 100 µm（`label_index_100um.npy`，132×80×114）。
- 三个平面的取法与朝向：冠状 `index[ap,:,:]`（行=DV 背侧在上）；矢状 `index[:,:,ml].T`（行=DV、列=AP 前在左）；水平 `index[:,dv,:]`（行=AP 前在上）。
- **方向不是猜的**，由 10 个测试锁定：CA1 < CP < TH < LA < HY 的 DV 质心单调递增；所有双侧结构 ML 质心 = 5.70 mm；首/末数据行的众数标签的质心必须落在正确的一侧。抽样核验：矢状面顶部 CA1、底部 HY；水平面前端 DP、后端 NI。
- 切片选择避开 0 标签的空白边缘（只取面积 ≥ 峰值 15% 的层面）。
- 打包：全脑标签 id 最大 ~1.1e6，超出 uint16，因此先用 `np.searchsorted` 把出现的 672 个 id 重映射到 0..671，前端再映射回原 id（有往返测试）。
- PNG 用自写的最小 PNG 编码器输出（`zlib` + `struct`），不引入新依赖；每格带 1 mm 比例尺。

## 2. 标识符

| 实体 | 形式 | 生成规则 |
|---|---|---|
| 结构 | `RB:STR:CCF2017:<allen_id>` | 图谱版本 + Allen id |
| 血管网 | `RB:VNW:BOAS2014-AMIRA` | 版本化来源命名 |
| 节点 | `RB:VND:BOAS2014-AMIRA:<node>` | 源文件节点号 |
| 血管段 | `RB:VES:BOAS2014-AMIRA:<seg>` | 源文件段号（不随入库顺序变化） |
| 证据 | `RB:EVD:<kind>:<sha1(canonical)[:12]>` | 实体 + 来源 + 版本 + 状态的哈希 |
| 投射 | `RB:PRJ:CONN2011:<dataset>:<target_allen_id>` | 实验 + 靶结构 |

稳定性由 `tests/test_ids.py` 与 `test_store.py::test_ids_are_unique_across_tables` 保证；重建不会改变任何 ID。

## 3. 证据记录字段

`entity_id, entity_kind, source_name, source_version, source_url, license, species, status, units, spatial_scale, method, specimen, upstream, note, retrieved_at`

状态语义：

| 状态 | 含义 | 本版实例 |
|---|---|---|
| observed | 来源中测得的量，或对来源的直接转录 | 血管坐标/直径；Allen 投射密度；结构存在性 |
| derived | 本项目由 observed 计算 | 段长度（欧氏距离）、表面积、体积、结构体积/质心 |
| inferred | 无直接测量，依文献/解剖论证得出 | 血管网物种=小鼠；血管网挂在 SSp |
| assumed | 建模假设 | v0.2 的边界条件（本版未写） |
| simulated | 模型输出 | v0.2（本版未写） |

`upstream` 字段保留上游证据 ID 列表，用于把 derived 记录追到 observed 记录。

## 4. 配准策略

- 图谱与标注体本身在 CCF 2017 空间内，`region_at` 用 100 µm 最近邻索引（10 µm 体素降采样 10×，测试要求 ≥95% 抽样一致）。
- 全脑三视图使用同一索引，因此切片与 `region_at` 的坐标是一致的（同为 `[AP, DV, ML]`）。
- 血管块**没有任何 CCF 坐标变换**：不叠加、不渲染到图谱切片上。只在**脑区层级**关联（`registration.note` 明确写出"overlaying them on the atlas would be fabricated"）。
- 局部视图用块自身坐标（µm），XY 与 XZ 两个投影，深度 0–660 µm。
- 不同来源、不同个体、不同成像方式的数据**不**被声明为同一只动物的同步观测；每条记录带 `specimen` 与 `spatial_scale`。

## 5. 几何与单位

- 坐标、直径、长度、半径：µm；面积：µm²；体积：µm³。
- 长度 = 端点欧氏距离（文件不提供中心线弧长）。弯曲段被直线近似，误差未量化 → 证据状态 `derived`，note 写明。
- 表面积 = π·D·L；体积 = π·(D/2)²·L（圆柱近似）。
- 边界/终末节点：度数为 1 的节点（171 个，4.2%）。**这些是 v0.2 的候选入口/出口，不是测量得到的边界条件。**

## 6. 已知误差与偏倚

| 项 | 说明 |
|---|---|
| 标注体 | 叶级标注，父结构 0 体素；体积由后代求和，边界体素可能有 1 体素量化误差 |
| 100 µm 查询索引 | 最近邻降采样；用于快速 `region_at`，不是精确体素查询 |
| 长度 | 直线近似，短段（中位数 33 µm）相对误差更大 |
| 血管网 | 5 个连通分量（4072 + 6 + 4 + 3 + 3 节点）；4 个碎片需在 v0.2 前裁剪或标记 |
| 投射 | 3 个实验的注射层不同，按结构均值聚合会混层；已记录 `n_datasets` |
| 物种/脑区 | 由文件头 "Boas2014 image stack" 推断，未核实原文 |

## 7. 为什么 v0.1 不写求解器

v0.1 的验收只要求"可查询的结构参考脑"。把网络、ID、单位、证据链先固定下来，v0.2 才能直接引用同一批 `RB:VES:…` 标识，而不是另造一份演示网络。
