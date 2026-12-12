# 复现说明（离线，无 API key，无 GPU）

环境：Windows / Linux / macOS，Python ≥ 3.10，仅需 `numpy`（仓库内没有其它第三方依赖；`pandas/scipy` 不需要）。

## 1. 获取数据

```powershell
python scripts/fetch_data.py
```

- 下载 3 个文件，共 33.8 MB（单文件最大 32.8 MB，远低于 100 MB 阈值）
- 若 `data/raw/` 已存在则跳过；`--force` 强制重下
- 生成 `data/derived/manifest.json`（URL、版本、许可、字节数、sha256）

校验：

```powershell
python -c "import json;[print(m['sha256'][:16], m['file']) for m in json.load(open('data/derived/manifest.json'))]"
```

## 2. 构建

```powershell
python scripts/build_reference.py
```

- 首次运行会计算 10 µm 标注体的逐标签体素统计（约 7 s，峰值内存约 9.3 GB），结果缓存到 `data/derived/label_stats.json`
- 之后重建约 6 s
- 产物：`data/derived/refbrain.sqlite`、`label_index_100um.npy`、`build_report.json`
- 投射数据从 `data/derived/cache/` 读取；删除该目录会触发重新联网拉取（约 4 MB）

## 3. 验证

```powershell
python -m unittest discover -s tests      # 19 个测试，约 11 s
python scripts/run_acceptance.py          # 三项验收，含断网重建
```

`run_acceptance.py` 会把 `socket.connect` 替换为抛错函数，再完整重建一次，用来证明"离线可复现"。

## 4. 查询

```powershell
python -m refbrain.cli stats
python -m refbrain.cli region SSp
python -m refbrain.cli ask --region SSp --no-vessels --top 5
python -m refbrain.cli vessel RB:VES:BOAS2014-AMIRA:1
python -m refbrain.cli coverage --region SSp
python -m refbrain.cli region-at --ap 6700 --dv 1500 --ml 3000   # -> SSp-bfd5, ancestors SSp-bfd -> SSp
python -m refbrain.cli atlas --png --slices 12   # 全脑三视图 PNG + 覆盖统计
python -m refbrain.cli demo --out data/derived/demo.html
```

`demo.html` 是单文件、无外部依赖，双击即可离线打开。第 0 栏是**全脑图谱**（可切冠状/矢状/水平、拖动切片、悬停查结构、点击锁定并显示该结构的覆盖状态）；第 2 栏是 SSp 的**局部血管层**，点击血管段可查看几何、单位、相邻节点与证据链。两栏不叠加。

## 5. 预期指标（本机实测，v0.1）

| 指标 | 值 |
|---|---|
| 输入总量 | 33.80 MB |
| 构建（缓存命中，断网） | 5.96 s |
| 构建峰值内存 | 9.29 GB |
| 非血管问答 | 9 ms |
| 单段血管查询 | 1 ms |
| 全脑三视图渲染 | 6.6 s（4 张 PNG，最大 2554×660 px） |
| 测试 | 42 passed（含 10 个全脑方向/切片测试） |
| 演示文件 | 6.1 MB |

内存主要来自 `annotation_10.nrrd` 解压后的 4.8 GB 数组；若机器内存不足 12 GB，可改用 25 µm 标注体（约 300 MB），需要改 `scripts/build_reference.py` 中的路径与 `label_stats` 缓存。

## 6. v0.2 血流

```powershell
python scripts/verify_solver.py         # 解析解：单位常数、5um 锚点、黏度、并联、双分支、三代树
python scripts/run_flow.py              # 两组边界条件 -> flow_runs / flow_results / flow_boundaries
python scripts/run_acceptance_v02.py    # 四项验收
python -m refbrain.cli flow             # 列出运行
python -m refbrain.cli flow --run-id FLOW:BOAS2014-AMIRA:A_depth_graded --top 5
python -m refbrain.cli vessel RB:VES:BOAS2014-AMIRA:1   # 结构 + 两组流量/方向/速度
```

预期（本机实测）：

| 指标 | 值 |
|---|---|
| 解析解最大相对误差（网络案例） | 3.7e-15（最近一次 1.7e-16） |
| 单次求解（4072 未知量） | 0.55–0.75 s |
| 峰值内存 | 285–408 MB |
| 节点守恒最大残差 | 6.3e-10 nl/min（2.9e-10 × 平均段流量） |
| 全局入–出不平衡 | 4.3e-10 nl/min |
| 总入流 | 322.90 nl/min（A）/ 368.58 nl/min（B） |
| Re 最大 | 0.063 / 0.073 |

更换边界条件只需改 `refbrain/bc.py` 的 `BC_SETS`；`crop_depth_um` 可做深度裁剪并自动把切面标成 `[CUT FACE]`。

## 7. 换成别的示范脑区

1. 在 `scripts/build_reference.py` 里把 `DEMO_REGION = "SSp"` 改成目标缩写（如 `"MOp"`）。
2. 该区域若有真实血管数据，按 `Network.dat` 格式放入 `data/raw/` 并在 `VascularNetwork` 中登记。
3. 重跑构建与 `run_acceptance.py`；有多于一个网络时 `run_flow.py` 里的 `NETWORK_ID` 要同步。

## 8. 不做什么

- 不做跨模态坐标变换：没有依据就不叠加（见 `registration` 表）。
- 不把缺失写成 0：缺数据只出现在 `coverage.status = not_covered`。
- 不引用未登记的数据。
