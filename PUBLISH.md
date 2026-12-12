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

前提：你已有 GitHub 账号。**本机当前没有安装 git**（已核实 `git` 不在 PATH，`gh` 也未安装），所以先装一个。

### 第 1 步：安装 git

任选一种：

```powershell
# 推荐：winget（Windows 11 自带）
winget install --id Git.Git -e --source winget
```

或从 <https://git-scm.com/download/win> 下载安装包，全程默认下一步即可。

装完**关掉并重开终端**，确认：

```powershell
git --version
```

### 第 2 步：填写提交身份（只需一次）

```powershell
git config --global user.name "你的名字"
git config --global user.email "你的GitHub邮箱"
git config --global init.defaultBranch main
```

### 第 3 步：在 GitHub 网页上建空仓库

1. 打开 <https://github.com/new>
2. Repository name：例如 `reference-brain`
3. 选 **Public**（Pages 免费；若选 Private，Pages 需要付费计划）
4. **不要**勾选 “Add a README file / .gitignore / license”（仓库里已有）
5. 点 Create repository，记下页面给的地址，形如 `https://github.com/<你>/reference-brain.git`

### 第 4 步：本地初始化并推送

在项目根目录执行（把 `<你>` 和 `<仓库名>` 换掉）：

```powershell
cd "E:\RESEARCH\projects\Brain Dynamic Simulation"

git init
git add .
git status                 # 先看一眼要提交什么，确认没有 data/raw 与 __pycache__
git commit -m "Reference brain v0.1 (structure) + v0.2 (steady flow)"
git branch -M main
git remote add origin https://github.com/<你>/<仓库名>.git
git push -u origin main
```

推送时会弹出浏览器让你登录 GitHub（或要求 Personal Access Token）。**不要把 token 写进任何文件。**

### 第 5 步：开启网页托管（GitHub Pages）

仓库页面 → **Settings** → 左侧 **Pages** → Source 选 **Deploy from a branch** → Branch 选 **main**、文件夹选 **`/web`** → Save。

约 1 分钟后，网址是：

```
https://<你>.github.io/<仓库名>/
```

### 提交前请确认这几点

| 检查 | 期望 |
|---|---|
| `data/raw/` 是否被忽略 | `.gitignore` 已排除；`git status` 里不应出现 `annotation_10.nrrd` 等 |
| `__pycache__/` | 已排除 |
| `data/derived/` | 默认全部忽略，**只保留** `demo.html` 与 `whole_brain_montage.png`（`.gitignore` 里用 `!` 放行） |
| 仓库体积 | 约 6 MB（主要是 `web/index.html` 与 `demo.html` 各 6 MB，同内容） |
| 许可证占位符 | `LICENSE` 里的 `<YOUR NAME>` 需要改成你的名字 |
| 血管数据许可 | 已在 `THIRD_PARTY_DATA.md` 标注为不明确；数据本身不进仓库，但公开发布前建议先联系作者 |

### 如果想让仓库更小

`web/index.html` 与 `data/derived/demo.html` 内容相同（各约 6 MB）。可以只保留一个：删掉 `web/`、把 Pages 的文件夹改成 `/`（根目录）并在根目录放 `index.html`；或保留 `web/` 而在 `.gitignore` 里去掉 `!data/derived/demo.html`。

## 四、常见问题

**Q：双击打开是白屏？**
先看右下角有没有报错。用 F12 打开控制台，若提示 `Uint16Array`/`atob` 相关错误，说明浏览器太旧；若提示跨域，说明你用的是 `file://` 且浏览器策略极严，改用方式 B（本地 HTTP）。

**Q：换一台电脑能用吗？**
把 `demo.html` 单独拷过去即可，它是自包含的。要跑构建/求解则需要 Python ≥3.10 + numpy，并按 `docs/REPRODUCE.md` 下载数据。

**Q：Pages 打开后是 404？**
检查 Settings → Pages 的分支与文件夹是否选成了 `main` + `/web`，且 `web/index.html` 确实提交成功（`git ls-files web` 应能看到它）。

**Q：能不能不放血管数据？**
可以。删掉 `scripts/fetch_data.py` 里第 3 个 `SOURCES` 条目，血管层与 v0.2 将无法构建，但全脑图谱与投射问答仍然可用——`coverage` 会把 vasculature 标成 `not_covered`。
