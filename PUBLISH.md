# 打开与发布 / How to open and publish

## 一、打开使用网页（三种方式）

### 方式 A：直接双击（最简单，无需网络）

```
E:\RESEARCH\projects\Brain Dynamic Simulation\data\derived\demo.html
```

在资源管理器里双击即可。页面是**完全自包含**的单文件：没有外部 `<script src>`、没有 `fetch()`、没有远程字体或图片（已用脚本核验）。断网也能用。

> 如果双击后浏览器是空白的，右栏请换成 Chrome / Edge / Firefox（需要支持 `Uint16Array` 与 canvas，2015 年后的浏览器都行）。

### 方式 B：本地 HTTP 服务（推荐用于分享给同机器/局域网的人）

```powershell
cd "E:\RESEARCH\projects\Brain Dynamic Simulation"
python -m http.server 8000 --directory web
```

然后浏览器打开 <http://localhost:8000/>。局域网内其他人可用 `http://<你的IP>:8000/`。

停止：在终端按 `Ctrl+C`。

### 方式 C：GitHub Pages（发布后可给任何人一个网址）

见下面第三节。

## 二、页面里能做什么

| 区块 | 操作 | 得到什么 |
|---|---|---|
| **0. 全脑结构图谱** | 选平面（冠状/矢状/水平）→ 拖切片滑块 → 鼠标悬停 → 点击 | 全脑 1327 个结构的彩色切片；悬停显示结构名；点击锁定后显示 Allen id、体积、五种模态的覆盖状态（哪些有数据、哪些 `not_covered`） |
| **1. 非血管问题** | 无需操作，直接读表 | SSp 注射在 SSp 之外投射最强的靶区（VPM、PO、SSs…），每行带证据 ID |
| **覆盖状态** | 无需操作 | anatomy / cells / projections / vasculature / fluid 五行的真实状态，缺口显式标红 |
| **2. 血管层** | `view` 下拉切换 `structure` / `flow·A` / `flow·B`；点击任意血管段 | 结构视图按直径着色；血流视图暖色=顺 `a→b`、冷色=反向；点击后显示长度、直径、半径、表面积、两端节点坐标与度数、相邻段、**模拟流量/方向/流速**、运行参数、证据链 |
| **显示血管网络** 复选框 | 取消勾选 | 关闭血管层，验证第 1 栏的非血管结论仍然成立 |

## 三、发到 GitHub

前提：你已有 GitHub 账号。

### 当前进度

| 步骤 | 状态 |
|---|---|
| 安装 git | ✅ **2.56.1**（`C:\Program Files\Git\cmd\git.exe`） |
| 配置提交身份 | ✅ `Wayne Young` / `1596813447@qq.com` |
| 初始化仓库并提交 | ✅ 分支 `main`、2 个 commit、40 个文件、11.83 MB |
| 验证提交内容 | ✅ 已 clone 复核：无 `data/raw/`、无 `__pycache__`、`demo.html` 与 `docs/index.html` 字节一致 |
| 在 GitHub 建仓库 | ⬜ **你来操作（第 1 步）** |
| 推送 | ⬜ **你来执行（第 2 步）** —— 需要浏览器登录授权，工具面板里做不了 |
| 开启 GitHub Pages | ⬜ 第 3 步 |

> 每次新开终端如果提示找不到 `git`，先执行：
> `$env:Path = "C:\Program Files\Git\cmd;" + $env:Path`
> 或者关掉终端重开（安装程序已写入系统 PATH）。

### 第 1 步：在 GitHub 网页上建空仓库（登录状态下的 30 秒操作）

1. 打开 <https://github.com/new>
2. **Repository name**：`reference-brain`（或你喜欢的名字）
3. **Public** ← 必须，Pages 免费
4. 下面三个复选框**全部不要勾**：Add a README / Add .gitignore / Choose a license
5. 点 **Create repository**

创建成功后，页面会显示仓库地址，形如
`https://github.com/<你的用户名>/reference-brain.git`

### 第 2 步：推送（一条命令）

**在本机的普通 PowerShell 窗口里**操作（不要在 IDE 的工具面板里执行——那里禁用了交互式凭据提示）：

```powershell
cd "E:\RESEARCH\projects\Brain Dynamic Simulation"
powershell -NoProfile -ExecutionPolicy Bypass -File scripts\publish_to_github.ps1 -RepoUrl "你的用户名/reference-brain"
```

脚本会自动：检查 git → 确保分支为 `main` → 设置 `origin` → 推送 → 打印 Pages 设置步骤。首次推送会弹出浏览器，点授权即可（Git Credential Manager 已随 git 装好）。

如果不想用脚本，等价的手动命令：

```powershell
cd "E:\RESEARCH\projects\Brain Dynamic Simulation"
$env:Path = "C:\Program Files\Git\cmd;" + $env:Path
git remote add origin https://github.com/<你的用户名>/reference-brain.git
git push -u origin main
```

### 第 3 步：开启 GitHub Pages

仓库页面 → **Settings** → 左侧 **Pages** → Source 选 **Deploy from a branch** → Branch 选 **main**、文件夹选 **`/docs`** → Save。

> ⚠️ GitHub 的 "Deploy from a branch" **只提供两个文件夹：`/ (root)` 和 `/docs`**，没有 `/web`。
> 网页文件因此放在 `docs/index.html`（由 `python scripts/publish_web.py` 生成，与 `data/derived/demo.html` 字节一致）。
> 若想放根目录：把 `docs/index.html` 移到仓库根目录，然后选 `/ (root)`。

约 1 分钟后网址为：

```
https://<你的用户名>.github.io/<仓库名>/
```

（本轮已用本地 HTTP 服务模拟过同样的托管方式：`200`、6.07 MB、0.27 s，页面与交互均正常。）

### 推送失败的常见原因

| 报错 | 原因与处理 |
|---|---|
| `Repository not found` | 第 1 步没做完，或用户名的拼写不对 |
| `rejected … fetch first` | 建仓库时勾了 "Add a README"，远端已有提交。改用 `git pull --rebase origin main` 后再 `git push -u origin main`，或删掉仓库重建为空仓库 |
| `could not read Username` / `terminal prompts disabled` | 在 IDE 工具面板里跑的。改用普通 PowerShell 窗口 |
| `Failed to connect` / 超时 | 网络问题，重试；本机对 github.com 的访问偶发不稳 |

### 提交前请确认这几点

| 检查 | 期望 | 当前 |
|---|---|---|
| `data/raw/` 是否被忽略 | `.gitignore` 已排除；`git status` 里不应出现 `annotation_10.nrrd` 等 | ✅ 不在跟踪列表 |
| `__pycache__/` | 已排除 | ✅ 不在跟踪列表 |
| `data/derived/` | 默认全部忽略，**只保留** `demo.html` 与 `whole_brain_montage.png` | ✅ 只跟踪这 2 个 |
| 仓库体积 | 约 12 MB | ✅ 11.83 MB |
| 许可证占位符 | `LICENSE` 里的 `<YOUR NAME>` 需要改成你的名字 | ⚠️ **待改** |
| 血管数据许可 | 已在 `THIRD_PARTY_DATA.md` 标注为不明确；数据本身不进仓库 | ✅ 数据未入库 |

改 LICENSE 后补一个提交：

```powershell
notepad LICENSE                                   # 把 <YOUR NAME> 改成 Wayne Young
git add LICENSE
git commit -m "Set copyright holder in LICENSE"
```

### 如果想让仓库更小

`docs/index.html` 与 `data/derived/demo.html` 内容相同（各约 6 MB，共 12 MB）。可以只保留一个：

- 删掉 `docs/index.html`，把 Pages 文件夹改成 `/ (root)` 并在根目录放 `index.html`；或
- 在 `.gitignore` 里去掉 `!data/derived/demo.html`，让 Pages 直接指向别处（需要 GitHub Actions 工作流）。

## 四、常见问题

**Q：双击打开是白屏？**
先看右下角有没有报错。用 F12 打开控制台，若提示 `Uint16Array`/`atob` 相关错误，说明浏览器太旧；若提示跨域，说明你用的是 `file://` 且浏览器策略极严，改用方式 B（本地 HTTP）。

**Q：换一台电脑能用吗？**
把 `demo.html` 单独拷过去即可，它是自包含的。要跑构建/求解则需要 Python ≥3.10 + numpy，并按 `docs/REPRODUCE.md` 下载数据。

**Q：Pages 打开后是 404？**
按顺序查：

1. Settings → Pages 的 Branch 是否为 `main`、文件夹是否为 **`/docs`**（不是 `/web`，GitHub 没有这个选项）；
2. `git ls-files docs` 应能看到 `docs/index.html` 与 `docs/.nojekyll`；
3. 刚 Save 后需要等 1–3 分钟，且首次构建会显示 "Your site is live at …"；
4. 若刚推上去就立刻访问，可能是 Pages 还没构建完，刷新即可。

**Q：有没有更省事的办法，不用选文件夹？**
有：把 `docs/index.html` 复制到仓库根目录并命名为 `index.html`，然后 Pages 选 `/ (root)`。代价是根目录多一个 6 MB 文件。

**Q：能不能不放血管数据？**
可以。删掉 `scripts/fetch_data.py` 里第 3 个 `SOURCES` 条目，血管层与 v0.2 将无法构建，但全脑图谱与投射问答仍然可用——`coverage` 会把 vasculature 标成 `not_covered`。
