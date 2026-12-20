# 材料研发中的数据处理与分析

面向材料与工艺研发工程师、材料专业研究生的开源课程。课程由 **4 阶段 9 章 37 节教材**、**6 项氧化铝陶瓷研发仿真实例**、**方法选型与 AI 自检手册**组成，重点训练两项能力：正确分析实验数据，以及向 AI 下达清晰的分析指令并审核结果。

> **数据声明**：本课程配套的全部案例数据（含配方比例、供应商检测数据、烧结曲线与 120 炉试产记录）均为虚构编造的仿真教学数据，并非真实实验室或工厂实测结果，不可用于指导实际配方或生产工艺。教材正文中除文末明确标注文献出处 `[1]–[3]` 的少数举例数值外，其余示例数据同样均为教学虚构设定。

---

## 怎么开始学

先学知识点，或先从具体实例入手都可以。

1. **直接阅读 HTML 版本**：点击在线打开 [课程主页](https://xavierwlhr.github.io/materials-data-analysis-course/) 或 [单页合集版](https://xavierwlhr.github.io/materials-data-analysis-course/all_in_one_reader.html)（左侧目录一键切换全部 9 章教材、速查手册与 6 项实例）；也可以点此 [一键下载整套课程 ZIP](https://github.com/Xavierwlhr/materials-data-analysis-course/archive/refs/heads/main.zip)（或点击仓库文件列表右上角绿色按钮 **`<> Code` → `Download ZIP`**），解压后用浏览器离线双击打开本地 [`all_in_one_reader.html`](./all_in_one_reader.html) 或 [`index.html`](./index.html)。
2. **配合 AI 边学边问（还原实际互动方式）**：
   - **支持打开本地文件夹的 AI（如 Cursor、Claude Code、Codex、Antigravity 等）**：用工具打开本课程文件夹，工具会自动读取 `AGENTS.md` 中的教学规则与数据目录，直接输入「讲第 2.2 节」或「开始实战一」即可。
   - **网页聊天 AI（如 ChatGPT、Claude、Gemini、DeepSeek、Kimi 等）**：将 [`AI_TUTOR_PROMPT.md`](./AI_TUTOR_PROMPT.md) 全文复制发给 AI 后直接提问；练习具体案例时，按 AI 提示上传 `data/student_data/` 中的对应数据表即可。

---

## 课程架构：4 阶段 9 章 37 节知识框架 × 6 项氧化铝陶瓷研发实例

<table>
  <thead>
    <tr>
      <th width="12%" align="center"><sub>推进阶段</sub></th>
      <th width="47%" align="left"><sub>自上而下：9 章 37 节知识框架</sub></th>
      <th width="41%" align="left"><sub>自下而上：6 项氧化铝陶瓷研发实例</sub></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td align="center"><sub><strong>01</strong><br>理解数据</sub></td>
      <td><sub><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-1">第 1 章 数据分析全景（4 节）</a></strong>：比较基准、解释与预测、结论四层审核<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-2">第 2 章 数据的产生（4 节）</a></strong>：变量层次、独立试验单位、测量误差与可比性<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-3">第 3 章 探索性分析（5 节）</a></strong>：分布离散度、数据整理、缺失与异常值处理</sub></td>
      <td><sub><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case01_formulation_pairing.html">实例一 配方初筛</a></strong>：同炉对比抵消炉间漂移，分清炉次与试条<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case02_supplier_qc.html">实例二 粉体评估</a></strong>：按测次、袋、批三级汇总，避免伪重复</sub></td>
    </tr>
    <tr>
      <td align="center"><sub><strong>02</strong><br>分析差异</sub></td>
      <td><sub><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-4">第 4 章 统计推断（4 节）</a></strong>：标准差与标准误、95% 置信区间、检验与配对<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-5">第 5 章 因素效应与回归（4 节）</a></strong>：主效应与交互作用、方差分析、回归与中介</sub></td>
      <td><sub><strong>实例一、二深化</strong>：估计 95% 置信区间，核查单根试条规格<br><strong>衔接实例三</strong>：通过双因素分析拆分主效应与交互作用</sub></td>
    </tr>
    <tr>
      <td align="center"><sub><strong>03</strong><br>试验与窗口</sub></td>
      <td><sub><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-6">第 6 章 试验设计（4 节）</a></strong>：区组对照、正交设计、混料设计与裂区设计<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-7">第 7 章 工艺窗口（4 节）</a></strong>：二次响应面、多指标可行域与独立确认试验</sub></td>
      <td><sub><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case03a_orthogonal_doe.html">实例三（上） 造粒正交</a></strong>：9 锅正交选主要因素并检验交互作用<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case03b_splitplot_anova.html">实例三（下） 烧结裂区</a></strong>：按炉间与炉内两级误差检验温度和配方<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case04_process_window.html">实例四 工艺窗口</a></strong>：用二次响应面划定窗口并更换原料批确认</sub></td>
    </tr>
    <tr>
      <td align="center"><sub><strong>04</strong><br>预测与优化</sub></td>
      <td><sub><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-8">第 8 章 预测模型与验证（4 节）</a></strong>：线性回归、树模型、高斯过程与分组切分验证<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-9">第 9 章 序贯与贝叶斯优化（4 节）</a></strong>：序贯试验、贝叶斯更新、约束优化与主动学习</sub></td>
      <td><sub><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case05_trial_ml_audit.html">实例五 试产模型与排查</a></strong>：按炉次时间验收模型，对照排查强度下降<br><strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case06_bayesian_opt.html">实例六 贝叶斯优化</a></strong>：4 点起步优化配方，主动学习测降温下界</sub></td>
    </tr>
  </tbody>
</table>

> **学习路径**：自上而下（先建知识框架打基础）｜自下而上（从实际研发问题反查章节）｜按自身进度自由安排  
> **使用方式**：浏览器在线或离线打开 HTML 版本（含单页合集版、[方法选型与 AI 8 项自检清单、31 张核心概念卡](https://xavierwlhr.github.io/materials-data-analysis-course/docs/handbook.html)）｜配网页聊天 AI 互动｜配代码型 AI 本地复算

---

## 开源与数据复现

本项目采用 [MIT License](./LICENSE) 开源。全部仿真教学数据均已存放在 `data/` 目录中，无需安装 Python 即可直接学习；如需本地重新生成并核验数据，运行 `python scripts/generate_and_verify_data.py`（仅使用 Python 3.10+ 标准库，无第三方依赖）。
