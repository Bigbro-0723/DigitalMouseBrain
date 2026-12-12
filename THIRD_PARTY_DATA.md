# 第三方数据与许可 / Third-party data and licences

本仓库**不包含**任何第三方数据文件。代码用 `python scripts/fetch_data.py` 下载它们。仓库里的 `LICENSE`（MIT）只覆盖本项目源码，不覆盖下面这些数据。

This repository **contains no third-party data**. `python scripts/fetch_data.py` downloads it. The MIT `LICENSE` covers this project's source code only.

## 1. Allen CCF 2017 结构本体 + 10 µm 标注体

| 项 | 值 |
|---|---|
| 文件 | `allen_ccf2017_structure_graph.json` (0.64 MB)、`annotation_10.nrrd` (32.8 MB) |
| URL | `http://api.brain-map.org/api/v2/structure_graph_download/1.json`<br>`https://download.alleninstitute.org/informatics-archive/current-release/mouse_ccf/annotation/ccf_2017/annotation_10.nrrd` |
| 版本 | CCF 2017 / ontology id 1 |
| 物种 | *Mus musculus* |
| 许可 | [Allen Institute Terms of Use](https://alleninstitute.org/terms-of-use) |
| 要求 | 使用时署名 Allen Institute for Brain Science；不得暗示背书 |

## 2. Allen Mouse Brain Connectivity Atlas（神经投射）

| 项 | 值 |
|---|---|
| 接口 | `https://api.brain-map.org/api/v2/data/query.json`，模型 `ProjectionStructureUnionize` |
| 实验 | `170720189`、`305836136`、`305926738`（SSp 注射） |
| 许可 | 同上（Allen Institute Terms of Use） |
| 语义 | 群体级轴突投射密度，**不是**单细胞连接组 |

## 3. 微血管网络（**许可不明确，请务必阅读**）

| 项 | 值 |
|---|---|
| 文件 | `Boas2014_brain_network.dat` (0.36 MB) |
| URL | `https://raw.githubusercontent.com/secomb/AddNetworkBdySegs/master/Network.dat` |
| 出处 | Boas lab（MGH）双光子血管造影 → Amira HxSpatialGraph 追踪 → AnalyzeAmiraFile → AddNetworkBdySegs 补边界段 |
| 许可 | **仓库中没有 LICENSE 文件。** 作者在 `NetFlowV2` README 中写明"free to use at your own risk"、欢迎致谢，未给出标准开源许可证 |

⚠️ **公开发布前必须处理**：

- 该数据**不在本仓库中**（被 `.gitignore` 排除），所以仓库本身不构成再分发；
- 但 `fetch_data.py` 会从第三方地址下载它，README 也描述了它。若你打算用于论文、商业或公开演示，**先发邮件给 T. W. Secomb（secomb@arizona.edu）确认条款**，或替换为明确 CC BY 许可的血管数据；
- 本项目的 `LICENSE` 明确不覆盖它。

## 4. 参考实现（仅用于核对公式）

`data/raw/reference/` 下的 `viscor.cpp`、`RheolParams.dat`、`flow.cpp` 来自 Secomb `NetFlowV2`，只用于对照 Pries–Secomb 黏度公式的参数与形式；v0.2 求解器为独立实现，未复用其代码。同样不在仓库中分发。

## 如何替换成你自己的数据

1. 把新网络转成 `Network.dat` 格式（见 `docs/METHOD.md` 与 `refbrain/vascular.py` 的解析器）；
2. 在 `scripts/fetch_data.py` 的 `SOURCES` 中登记 URL、版本、许可；
3. 更新 `refbrain/ids.py` 里的 `NETWORK_ID`，保证新旧数据标识不冲突；
4. 重跑 `build_reference.py` → `run_flow.py`。
