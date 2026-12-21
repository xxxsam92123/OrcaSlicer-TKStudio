# TIER-FAN-RESULTS — N80 tiered overhang fan speed

分支：`feat/tiered-overhang-fan`（= origin/main `92d7989b0e`，含 PR #114 已合并）。
状态：**实现完成、构建绿、测试全绿（既有 RED 基线不回退）、默认零行为已证明**。已 commit，未 push。

## 1. 设计与实现（11 文件，+4483 风格的增量）

- 新配置：`overhang_fan_speed_1_4/2_4/3_4/4_4`（per-filament ConfigOptionInts，默认 **-1** = 跟随 `overhang_fan_speed`）。全部 -1 时行为逐字节不变。
- 档位判定：overlap bracket 与 `overhang_fan_overlap_threshold`（GCode.cpp）同界——(0.75,0.9]=1_4、(0.5,0.75]=2_4、(0.25,0.5]=3_4、≤0.25=4_4。激活门不变（`overhang_fan_threshold` + `enable_overhang_bridge_fan`），档位键只在已激活点覆盖速度。
- 标记：`;_OVERHANG_<n>_4_FAN_START/END`（GCode.cpp 两处发射点，经 `append_overhang_fan_marker` 包装）；GCode.hpp 增加 `m_overhang_tier_fan_open` 配对状态（toolchange/layer 重置）。
- CoolingBuffer：`CoolingLine.overhang_tier` 字段；解析 4 对 START/END 标记；`tier_fan_speed[4]` 在 `change_extruder_set_fan` 解析（layer0 override、无冷却层、normal=EXTRUDER_CONFIG 含两段 ramp、0 保持 0）；应用分支 tier≥0 用档速度、-1 回落 `overhang_fan_speed`；external_bridge 优先级不动。
- GUI/Preset/Print/PrintConfig.hpp/本地化（.pot/.po 各 +8 条）按 #114 模式接线。
- 测试：11 个新 TEST_CASE `[Cooling][TierFan]`（档位生效、-1 回落、层下限与 0 值、档位切换、门控关闭、无冷却层、layer0 override、toolchange 交接桥优先级、sphere 端到端、默认键全 G-code 逐字节、桥优先级端到端）。

## 2. 调试史（如实）

- 前任报告的"全局 SIGSEGV（含旧基线用例）"根因 = **不一致增量构建的 ABI 错配**：stash 回退改了 PrintConfig.hpp/GCode.hpp 结构体布局，但 263 个 libslic3r obj 仅 ~11 个重编。全量一致重编（/t:Rebuild）后旧基线用例通过、TierFan 无任何崩溃。前任"嫌疑在测试文件侧"的结论作废。
- 修复的真实 bug：
  1. GCode.cpp 标记文本 `';_OVERHANG_<n>_FAN_START'` vs 解析端/单测期望 `';_OVERHANG_<n>_4_FAN_START'` → 端到端标记从不被 CoolingBuffer 消费且泄漏进最终 G-code（两处发射点已改为 `<n>_4_FAN_` 格式）。
  2. CoolingBuffer 相邻档位括号切换时错误回落层风扇（{60,50,60,40,60} 应 {60,50,40,60}）→ END 行携带 tier 编号，END 紧跟 tier START 时按与 START 相同判门跳过回落（lookahead，仅相邻两行，不影响 plain 通道）。
  3. sphere TierFan 用例采样角色修正：erOverhangPerimeter 在该 fixture 上按构造只覆盖最深档（恒 {40}），改为 erPerimeter/erExternalPerimeter/erOverhangPerimeter 三角色并集采样；标记残留检查窄化为 4 个 tier 标记名（避免撞 PR #114 的 `;_OVERHANG_WALL`）。

## 3. 验证（本机全绿轮）

| 套件 | 结果 |
|---|---|
| 构建 | orca-slicer + OrcaSlicer.dll exit 0；fff_print_tests exit 0（-m:2，高并发会 MSVC 堆尽） |
| `[TierFan]` | **11/11 用例、72 断言全过**（最终清理后复跑 exit 0） |
| `[Cooling]` | 60 用例 58 过 2 失败 = 基线 47/49 + 11 新增全绿；2 失败 = 已知 RED（`:777-779` sphere、`:1708/:1718` ordinary walls），未变多/变少 |
| `[ExternalBridgeSeamFan]` | 19 用例 18 过 1 失败 = 基线 18/19（RED = 已知 seam 用例） |
| 零行为 | 特性构建（键缺省）sphere G-code（28,507,397 B）与干净 origin/main 全量重编基线**打印本体逐字节一致**；唯一差异 = 尾部配置汇总新增 4 行 `'; overhang_fan_speed_<1-4>_4 = -1'`（+120 B，注册新键的固有转储，与 PR #114 的 external_bridge_fan_speed 同例）；程序化删除 4 行后两文件完全相等 |

## 4. 提交

单提交（工作树快照 → cherry-pick 风格整理）；不 push（父审后推）。
