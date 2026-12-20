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
      <th width="13%" align="center">推进阶段</th>
      <th width="46%" align="left">自上而下：9 章 37 节知识框架</th>
      <th width="41%" align="left">自下而上：6 项氧化铝陶瓷研发实例</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td align="center"><strong>01</strong><br>理解数据</td>
      <td>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-1">第 1 章 数据分析全景（4 节）</a></strong>：比较对象与基准、条件效应与边际效应、解释与预测的区别、结论四层审核法，先定清问题方向再分析。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-2">第 2 章 数据的产生（4 节）</a></strong>：变量层次、试验单位与独立重复、测量误差、批次可比性与公共参照，分清独立炉次与同炉多根试条。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-3">第 3 章 探索性分析（5 节）</a></strong>：分布形态与离散程度、明细表与矩阵整理、分组比较，规范处理空白缺失、低于检出限数据与异常低值。
      </td>
      <td>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case01_formulation_pairing.html">实例一｜新旧配方同炉对比</a></strong>：两配方在 4 炉中同炉烧结且炉间波动达 50 MPa；先同炉作差抵消炉间漂移，再区分炉次与单根试条两个层次。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case02_supplier_qc.html">实例二｜粉体供应商来料评估</a></strong>：三家供应商各抽 3 批、每批 2 袋、每袋测 2 次，含缺失与低于检出限数据；按「测次 → 袋均值 → 批均值」三级汇总，避免把 12 行重复测量当成独立批次。
      </td>
    </tr>
    <tr>
      <td align="center"><strong>02</strong><br>分析差异</td>
      <td>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-4">第 4 章 统计推断（4 节）</a></strong>：抽样分布、标准差（SD）与标准误（SE）的区别、95% 置信区间、假设检验与效应量、同炉配对比较，判断差异是真实效果还是随机波动。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-5">第 5 章 因素效应与回归（4 节）</a></strong>：主效应与交互作用、方差分析、线性回归与残差诊断、混杂因素与中介变量，避免把烧结后的中间结果放入原因方程。
      </td>
      <td>
        <strong>实例一、二深化</strong>：以独立炉差和独立批次计算 95% 置信区间并辨析 SD 与 SE；同步剥离炉膛前后排温差，核查单根试条四项规格，防止整炉平均值达标掩盖单根线收缩率超标。<br><br>
        <strong>衔接实例三</strong>：通过双因素分析拆解主效应与交互作用，建立方差分析的误差层级概念。
      </td>
    </tr>
    <tr>
      <td align="center"><strong>03</strong><br>试验与窗口</td>
      <td>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-6">第 6 章 试验设计（4 节）</a></strong>：对照、区组与随机化、全析因与正交设计、混料设计、裂区设计，用较少炉次安排试验并按正确误差层级检验整炉与炉内因素。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-7">第 7 章 工艺窗口（4 节）</a></strong>：二次响应面法、多指标可行域叠加、稳健设计、保守工艺边界与独立确认试验，寻找多项性能同时达标且对炉内温差不敏感的工艺窗口。
      </td>
      <td>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case03a_orthogonal_doe.html">实例三（上）｜喷雾造粒正交试验</a></strong>：4 参数各 3 档共 81 种组合，先用 9 锅正交试验筛选主要因素（饱和设计误差自由度为 0 时不计算 p 值），再补做 2×2 试验定量拆分负交互作用。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case03b_splitplot_anova.html">实例三（下）｜烧结裂区方差分析</a></strong>：每炉设定 1 个温度、炉内同摆 4 个配方；整炉温度用同温度炉间误差检验，炉内配方用炉内残差检验，锁定主力配方。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case04_process_window.html">实例四｜划定烧结工艺窗口</a></strong>：做 11 炉二次响应面试验，严格分开烧结前可控参数与烧结后性能，用带 95% 预测区间的多指标叠加图划定窗口，并设计覆盖中心重复、更换新原料批次与上下边界的 4 炉确认试验。
      </td>
    </tr>
    <tr>
      <td align="center"><strong>04</strong><br>预测与优化</td>
      <td>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-8">第 8 章 预测模型与验证（4 节）</a></strong>：线性回归、决策树与集成模型、高斯过程回归、按炉次与时间顺序切分验证、模型解释与外推风险，识破数据泄漏与未见工况下的外推失效。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/textbook.html#ch-9">第 9 章 序贯与贝叶斯优化（4 节）</a></strong>：序贯试验设计、贝叶斯定理与后验更新、带约束批量优化、主动学习探测可行域边界，用极少初始试验点边做边选下一炉。
      </td>
      <td>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case05_trial_ml_audit.html">实例五｜120 炉试产预警模型与异常排查</a></strong>：对比随机切分造成的同炉数据泄漏、整炉留出与按生产顺序前向时间切分，结合基线对比与参数越界人工核查验收模型；明确树模型解释仅缩小排查范围，通过 2×2 裂区对照试验查实连续 4 炉抗弯强度大幅下降的根本原因。<br><br>
        <strong><a href="https://xavierwlhr.github.io/materials-data-analysis-course/docs/cases/case06_bayesian_opt.html">实例六｜小样本约束贝叶斯优化</a></strong>：175 个候选组合仅从 4 个初始点起步、每轮受限于 2 炉 4 组，结合高斯过程回归、带约束期望改进（cEI）与防过烧约束迭代寻优；达标后切换为主动学习分步探测降温下界，最后进行独立重复烧结确认。
      </td>
    </tr>
  </tbody>
</table>

> **学习路径**：自上而下（先建知识框架打基础）｜自下而上（从实际研发问题反查章节）｜按自身进度自由安排  
> **使用方式**：浏览器在线或离线打开 HTML 版本（含单页合集版、[方法选型与 AI 8 项自检清单、31 张核心概念卡](https://xavierwlhr.github.io/materials-data-analysis-course/docs/handbook.html)）｜配网页聊天 AI 互动｜配代码型 AI 本地复算

---

## 开源与数据复现

本项目采用 [MIT License](./LICENSE) 开源。全部仿真教学数据均已存放在 `data/` 目录中，无需安装 Python 即可直接学习；如需本地重新生成并核验数据，运行 `python scripts/generate_and_verify_data.py`（仅使用 Python 3.10+ 标准库，无第三方依赖）。
