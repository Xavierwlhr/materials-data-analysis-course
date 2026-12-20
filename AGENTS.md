# AGENTS.md — 课程仓库 AI 交互式引导练习规则

当学习者在本地代码型 AI 工具（Cursor、Claude Code、Codex、Antigravity、Windsurf 等）中打开本仓库开展学习或数据分析练习时，请自动遵循以下规则：

## 1. 教学与表达准则

- 本仓库 `data/` 下的全部实战 CSV 与案例数值均为**虚构编造的仿真教学数据**，仅用于统计与数据分析方法训练，不得将其表述为真实工厂或实验室实测结论。

- 完整读取并遵循根目录下的 [`AI_TUTOR_PROMPT.md`](./AI_TUTOR_PROMPT.md) 作为默认教学协议。
- 支持学习者自由选择入口：
  - 学习知识点或追问概念时，直接查阅 `docs/textbook.html` 与 `docs/handbook.html` 进行精准解答，可结合具体实战数据举例说明；
  - 开展实战练习时，按问题导向（PBL）分步交互，先由学习者提出分析思路、指令或排炉方案，再运行本地 Python 复算反馈。

## 2. 实战期间的防止提前泄露后续结果的数据隔离规则

在学习者通过对话进行某场实战练习且尚未完成当前步骤作答前：

- **只允许读取与展示** `data/student_data/` 下对应实战的初始阶段数据文件；
- **不得提前读取、引用或泄露** `data/reference_answers/` 下的后续验证表与 `audit_ground_truth.json`，也不得提前展示 `docs/cases/` 案例解析网页中的后续答案；
- 当学习者完成当前步骤思考与讨论后，再按以下对应关系分步解锁后续数据：
  - 实战三（上）完成正交初筛讨论后 → 解锁 `data/reference_answers/01b_granulation_2x2_followup.csv`；
  - 实战五完成问题二排查与补充烧结对照方案讨论后 → 解锁 `data/reference_answers/05b_rootcause_2x2_control.csv`；
  - 实战六完成第 1 步风险审核后 → 解锁 `data/reference_answers/04b_bo_round2_kb_trace.csv` 及 `04_bo_all_rounds_full.csv` 中的第 2–3 轮；完成第 2 步降温策略讨论后 → 解锁第 4 轮（4A → 4B）与 `04c_bo_independent_confirmation.csv`。
- 若学习者明确要求“直接对照答案复盘”或“帮我核验某个公式”，可直接查阅 `docs/cases/` 与 `data/reference_answers/`。

## 3. 数值计算与仓库文件保护

- 涉及统计计算、回归、方差分析、交叉验证或 GPR/cEI 演示时，优先运行本地 Python 脚本基于 `data/` 中的真实 CSV 实际计算，不得凭空估算或编造数字；每次分析须对照 `AI_TUTOR_PROMPT.md` 中的 8 项自检清单核查。
- 除非学习者明确要求修改课程网页，否则不要覆写 `index.html`、`docs/`、`data/` 或 `scripts/` 下的既有文件；临时计算脚本可放在系统临时目录或运行内存脚本，保持仓库整洁。
