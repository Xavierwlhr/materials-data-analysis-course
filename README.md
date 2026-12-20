# 材料研发中的数据处理与分析｜开源互动课程

面向材料与陶瓷研发工程师、工艺人员与材料专业研究生的开源互动课程。全套内容围绕**氧化铝陶瓷研发全流程**（原料来料评估 → 喷雾造粒正交优化 → 烧结配方配对与裂区设计 → 响应面工艺窗口与跨批确认 → 120 炉试产预警模型验收与排障 → 小样本约束贝叶斯优化与降温验证）展开，训练两项核心能力：

1. **看懂实验数据与统计边界**：识别伪重复、炉间漂移、中介变量混淆、数据泄漏、过拟合与外推风险；
2. **向 AI 下达清晰的分析指令并审核结果**：不手写复杂公式，而是学会给 AI 设定正确边界，并用 8 项自检清单核验 AI 算出的结论。

所有网页均支持本地浏览器**离线直开**，不绑定任何特定平台或 AI 软件；配合任意常见 AI 工具即可按同一套方法开展 1 对 1 互动学习。

---

## 30 秒上手：3 种使用方式（任选其一）

### 方式 1：只看网页自学（零门槛，不装任何软件）

1. 直接访问在线课程主页：https://xavierwlhr.github.io/materials-data-analysis-course/ （或点击本页右上角 **Code → Download ZIP** 下载解压离线浏览）。
2. 离线使用时，用任意浏览器双击打开根目录下的 [`index.html`](./index.html)（各网页顶部已全部互链，随时一键跳转），或直接双击 [`all_in_one_reader.html`](./all_in_one_reader.html) 在单窗口左侧目录栏中一键切换全部 9 份网页。
3. 自由选择切入顺序：
   - **先学知识点**：打开 `docs/textbook.html`（全书 4 阶段 9 章 37 节完整精讲与图解）与 `docs/handbook.html`（方法选型总表 ＋ AI 8 项自检清单 ＋ 31 张核心概念卡）。
   - **先做实战案例**：直接打开 `docs/cases/` 下的 6 套实战精解网页，遇到不懂的概念再回查对应章节。

### 方式 2：配任意网页版 AI 互动学习（ChatGPT / Claude / Gemini / DeepSeek / Kimi / 豆包等）

1. 打开根目录下的 [`AI_TUTOR_PROMPT.md`](./AI_TUTOR_PROMPT.md)，全选复制全文，直接发给你的 AI，开启 1 对 1 互动教练模式。
2. 按你的节奏提问或开练：
   - **学知识点**：直接发一句「带我学第 2.2 节（试验单位与独立重复）」，或把网页里没看懂的一段话直接贴给 AI 追问。
   - **练实战案例**：从 `data/student_data/` 上传对应原始 CSV 给 AI（见下表），发一句「开始实战一（或实战二～六），先给我背景和问题，等我给思路再跑数据」。
3. 每完成一步讨论后，打开 `docs/cases/` 里对应的精解网页，对照完整公式、图表与核验数值；实战三、五、六需要解锁后续补烧对照数据时，再上传 `data/reference_answers/` 中对应表格继续推进。

### 方式 3：配代码型 AI 工具全自动带练（Cursor / Claude Code / Codex / Antigravity / Windsurf 等）

1. 将本仓库下载或 `git clone` 到本地，用 AI 工具直接打开整个文件夹。
2. 仓库根目录已配置 [`AGENTS.md`](./AGENTS.md)，工具会自动加载教学与数据隔离规则，无需手动上传 CSV。
3. 直接在对话里输入「开始实战一」或「带我学第 6.4 节裂区设计」，AI 会自动只读取当前步骤允许公开的数据、在本地运行 Python 复算并分步解锁，实现完整的 1 对 1 交互体验。

---

## 课程内容与原始数据对照表

学习者可以**按顺序学完 9 章再去打通 6 场实战**，也可以**直接从最贴近自己工作的实战切入、遇到卡点再查对应章节**。下表中，**开局**数据均位于 `data/student_data/`，**解锁**验证表均位于 `data/reference_answers/`，点击「在线阅读」可直接打开对应精解网页（本地路径为 `docs/cases/`）。

<table>
  <thead>
    <tr>
      <th width="14%" align="left">实战与章节</th>
      <th width="31%" align="left">核心研发问题</th>
      <th width="43%" align="left">配套数据（开局上传 / 后续解锁）</th>
      <th width="12%" align="center">精解网页</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td><strong>实战一</strong><br>第 2–4 章</td>
      <td>新配方强度是否高于旧配方，能否进入下一轮</td>
      <td><strong>开局</strong>：<a href="./data/student_data/03a_case01_formulation_pairing.csv"><code>03a_case01_formulation_pairing.csv</code></a><br>（4 炉 24 根，1568 ℃；无后续解锁表）</td>
      <td align="center"><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case01_formulation_pairing.html">在线阅读</a></td>
    </tr>
    <tr>
      <td><strong>实战二</strong><br>第 2–4 章</td>
      <td>三家氧化铝粉体供应商如何定主供与备选</td>
      <td><strong>开局</strong>：<a href="./data/student_data/01_granulation_batches.csv"><code>01_granulation_batches.csv</code></a><br>（筛选 <code>1B_Supplier_Lot_QC</code>；无后续解锁表）</td>
      <td align="center"><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case02_supplier_qc.html">在线阅读</a></td>
    </tr>
    <tr>
      <td><strong>实战三（上）</strong><br>第 5–6 章</td>
      <td>4 因素 3 水平喷雾造粒如何用 9 锅排主次并拆交互</td>
      <td><strong>开局</strong>：<a href="./data/student_data/01_granulation_batches.csv"><code>01_granulation_batches.csv</code></a>（前 9 行 <code>1A_L9_Screen</code>）<br><strong>解锁</strong>：<a href="./data/reference_answers/01b_granulation_2x2_followup.csv"><code>01b_granulation_2x2_followup.csv</code></a></td>
      <td align="center"><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case03a_orthogonal_doe.html">在线阅读</a></td>
    </tr>
    <tr>
      <td><strong>实战三（下）</strong><br>第 5–6 章</td>
      <td>整炉改温度、炉内并排 4 配方如何做方差分析</td>
      <td><strong>开局</strong>：<a href="./data/student_data/03_rd_sintering_specimens.csv"><code>03_rd_sintering_specimens.csv</code></a>（<code>2B_SplitPlot</code>）<br>　　　<a href="./data/student_data/02_formulations_master.csv"><code>02_formulations_master.csv</code></a><br><strong>解锁</strong>：<a href="./data/reference_answers/03b_additive_temp_control.csv"><code>03b_additive_temp_control.csv</code></a>（选读）</td>
      <td align="center"><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case03b_splitplot_anova.html">在线阅读</a></td>
    </tr>
    <tr>
      <td><strong>实战四</strong><br>第 5、7 章</td>
      <td>锁定主力配方后如何定多指标稳健烧结窗口并确认</td>
      <td><strong>开局</strong>：<a href="./data/student_data/03_rd_sintering_specimens.csv"><code>03_rd_sintering_specimens.csv</code></a><br>（<code>2C_RSM_CCF</code> + <code>RD-F22</code> + <code>RD-F23~26</code>；无解锁表）</td>
      <td align="center"><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case04_process_window.html">在线阅读</a></td>
    </tr>
    <tr>
      <td><strong>实战五</strong><br>第 8 章</td>
      <td>如何验收 120 炉预警模型并查实连续 4 炉降强真因</td>
      <td><strong>开局</strong>：<a href="./data/student_data/05_trial_production_120runs.csv"><code>05_trial_production_120runs.csv</code></a><br>　　　<a href="./data/student_data/05_trial_production_fields.md"><code>05_trial_production_fields.md</code></a><br><strong>解锁</strong>：<a href="./data/reference_answers/05b_rootcause_2x2_control.csv"><code>05b_rootcause_2x2_control.csv</code></a></td>
      <td align="center"><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case05_trial_ml_audit.html">在线阅读</a></td>
    </tr>
    <tr>
      <td><strong>实战六</strong><br>第 8–9 章</td>
      <td>仅 4 点起步，如何在排炉受限下优化并探降温下界</td>
      <td><strong>开局</strong>：<a href="./data/student_data/04_bo_round1_visible.csv"><code>04_bo_round1_visible.csv</code></a><br>　　　<a href="./data/student_data/04_bo_round1_config.json"><code>04_bo_round1_config.json</code></a><br><strong>解锁</strong>：<a href="./data/reference_answers/04b_bo_round2_kb_trace.csv"><code>04b_bo_round2_kb_trace.csv</code></a><br>　　　<a href="./data/reference_answers/04_bo_all_rounds_full.csv"><code>04_bo_all_rounds_full.csv</code></a><br>　　　<a href="./data/reference_answers/04c_bo_independent_confirmation.csv"><code>04c_bo_independent_confirmation.csv</code></a></td>
      <td align="center"><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case06_bayesian_opt.html">在线阅读</a></td>
    </tr>
  </tbody>
</table>

---

## 仓库目录结构

```text
materials-data-analysis-course/
├── README.md                                 # 本说明文件（30 秒上手指南）
├── AI_TUTOR_PROMPT.md                        # 通用 AI 互动教练提示词（复制到任意 AI 聊天窗口即用）
├── AGENTS.md                                 # 代码型 AI 工具自动读取的仓库带练规则
├── LICENSE                                   # MIT 开源协议
├── index.html                                # 课程总导航首页（双击用浏览器打开，全站顶栏互链）
├── all_in_one_reader.html                    # 合集单页浏览版（左侧常驻目录栏，打开 1 个文件看全套）
├── docs/
│   ├── textbook.html                         # 全书 4 阶段 9 章 37 节完整精讲（含全部离线 SVG 图表）
│   ├── handbook.html                         # 速查手册：方法选型总表 + AI 8 项自检清单 + 核心概念 #01–#31
│   └── cases/                                # 6 大实战（7 份网页）完整推导、公式、图表与结论精解
│       ├── case01_formulation_pairing.html
│       ├── case02_supplier_qc.html
│       ├── case03a_orthogonal_doe.html
│       ├── case03b_splitplot_anova.html
│       ├── case04_process_window.html
│       ├── case05_trial_ml_audit.html
│       └── case06_bayesian_opt.html
├── data/
│   ├── student_data/                         # 各实战开局可见的原始 CSV、配置与字段说明
│   └── reference_answers/                    # 后续验证补烧数据与全套复算基准 JSON
└── scripts/
    └── generate_and_verify_data.py           # 全套仿真 CSV 一键生成与数值核验脚本
```

---

## 可选：本地复现全部仿真数据与开启在线网页

- **直接学习无需安装 Python**：全部原始数据与参考基准均已打包在 `data/` 目录中，网页直接打开即可阅读。
- **如需本地重新生成并核验数据**（仅需 Python 3.10+ 标准库，无需安装任何第三方依赖包）：
  ```bash
  python scripts/generate_and_verify_data.py
  ```
- **如需免费部署为在线网页（GitHub Pages）**：上传到你的 GitHub 仓库后，进入 **Settings → Pages → Build and deployment**，选择 **Deploy from a branch**，分支选 `main`、目录选 `/ (root)` 并保存，约 1 分钟后即可直接在线访问全部课程网页。

---

## 开源协议与数据说明

本项目采用 [MIT License](./LICENSE) 开源。全部实战数据均由可控随机种子的仿真脚本生成，模拟真实氧化铝陶瓷研发的物理规律与统计结构，不包含任何企业保密配方或个人隐私信息。
