# 05_trial_production_120runs.csv 字段说明与测量时点

> **数据声明**：本表全部 120 炉（360 行）数据均为脚本虚构编造的仿真教学数据，非真实产线实测记录，仅用于数据分析与模型验收练习。

- **试验背景**：3 个配方（`C-P1` 试探降温范围、`C-P2` 较高温度试产、`C-P3` 另一配方）共用 `Line-1`、`Line-2` 两条产线，按生产顺序抽取的 120 炉试产记录（每炉 3 根试条，共 360 行；跨 12 个原料粉批 `MP-LOT-01 ~ MP-LOT-12`），统一对照项目四项硬规格（抗弯强度 ≥ 400 MPa、相对密度 ≥ 98.0%、线收缩率 16.0%–18.0%、烧结温度 ≤ 1600 ℃）。
- **任务与时点口径**：本表记录全程实测工艺值，用于**烧成出炉后、抗弯强度破坏测试出结果前的风险筛查**（若改做入炉前预警，温度/保温/升温速率须换为预设程序值、露点换为开炉前读数，其余用当时已回传的检测值）。
- **投料取样与气氛测点**：
  - `Raw_Powder_D50_um`、`Powder_BET_m2g`：每炉对应投料口取样后按同一湿法超声分散与氮吸附流程回传的炉次粉体检测值（并非只测一次的供应商整批出厂单）。
  - `Atmosphere_DewPoint_C`：受控保护气供气管路炉前露点仪在保温段实测读数（越负越干燥）。
- **字段分组**：
  1. **预测模型 10 列输入**：`Temp_C`、`Hold_h`、`Ramp_Cmin`、`Actual_MgO_wt`、`Actual_SiO2_wt`、`Raw_Powder_D50_um`、`Powder_BET_m2g`、`Slurry_Solid_wt`、`Press_MPa`、`Atmosphere_DewPoint_C`。
  2. **逐条变化量（未入炉级模型）**：`OrganicFree_Green_Density_pctTD`。
  3. **分层与追溯列（不入预测特征）**：`Furnace_ID`、`Run_Order`、`Run_Date_Day`、`Line_ID`、`Raw_Powder_Lot_ID`、`Target_Composition_ID`、`Operator_ID`、`Shift`、`Specimen_No`。
  4. **烧后测试结果（输出 Y）**：`Flexural_Strength_MPa`、`Rel_Density_pct`、`Linear_Shrinkage_pct`。
