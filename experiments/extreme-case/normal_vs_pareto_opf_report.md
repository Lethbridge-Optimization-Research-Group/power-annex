# case118 单一不确定负荷：Normal 与 Type-I Pareto 的 AC-CC-OPF 对比

## 研究问题

按照导师的六页实验指导，在同一个 IEEE case118 网络中只选一个有功负荷作为随机量，分别用 Normal 和 Type-I Pareto 计算其分位数，再将这些分位数输入同一个 `solve_model_ccac!()`。比较求解状态、目标函数值和发电机出力。本实验回答的是**分位数输入改变后，这个模型给出的解如何改变**；它没有做运行可靠性的 Monte Carlo 验证。

## 方法与可复现设置

- 网络：`.github/workflows/cases/case118.m`，基准容量 100 MVA。通过 `src/util-org/read_case.jl` 中的 `read_case` 读入。
- 唯一随机量：`load_id=51`，位于 `bus_id=59`，平均有功需求 `μ=2.77 p.u.`（277 MW）。其余负荷和**全部发电机**为确定量；无随机无功需求。
- 求解器：`src/basemodels-org/solve_ac_cc.jl` 中 `B-updating` 版本的 `solve_model_ccac!()`，JuMP + Ipopt。实验中没有改动该版本的数学表达式。
- 两侧尾概率固定为 `0.025`，即使用需求的 2.5% 与 97.5% 分位数。两侧功率容差 `p_minus=p_plus=1.5 p.u.` 对所有实验固定。这些容差不是概率。为得到至少一组可比较的 Normal 解，实验统一采用 1.5 p.u.；此选择是实验设置，不是导师给定数值。
- Normal 的两组方差：`V_N=0.1μ=0.277 p.u.²` 和 `V_N=0.3μ=0.831 p.u.²`。这是将手写示例中的 `V_N(l)` 按**方差**而非标准差解释；系数在量纲上相应带有 p.u. 单位。
- Pareto 的形状参数：`α∈{2.5,3,5,10,20}`。各组只匹配 Normal 的**均值**，不匹配方差。

对于 `D∼Normal(μ,σ²)`，需求分位数为 `q_N(p)=μ+σΦ⁻¹(p)`，其中 `σ=√V_N`。对于 Type-I Pareto，`x_m=μ(α−1)/α`，`q_P(p)=x_m/(1−p)^(1/α)`，`α>2`。这保证各组 Pareto 的 `E[D]=μ`；其方差为 `αx_m²/[(α−1)²(α−2)]`，随 α 改变。

此求解器的随机净注入是 `−D`（随机发电机集合为空），所以传入 `bus_bounds[59]` 的是 `a1=−q_D(0.975)` 和 `a2=−q_D(0.025)`。`uncertainty[:load]` 只含 ID 51，`uncertainty[:gen]` 为空。`sigma_pd` 按字典格式填写，但求解器直接使用外部给出的 `a1/a2`，并未根据 `sigma_pd` 重新计算分位数。

## 实际求解结果

下表数字来自 [结果 CSV](results/teacher_one_load_results.csv)。目标值沿用原模型的成本尺度；未另行推断货币或时间单位。Ipopt 的成功状态为 `LOCALLY_SOLVED`，不表示全局最优。

| 分布 | 参数 | 方差 (p.u.²) | `x_m` (p.u.) | 需求 2.5% | 需求 97.5% | 区间宽度 | 状态 | 目标值 |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| Normal | `V_N=0.1μ` | 0.2770 | — | 1.7385 | 3.8015 | 2.0631 | LOCALLY_SOLVED | 127825.77 |
| Normal | `V_N=0.3μ` | 0.8310 | — | 0.9833 | 4.5567 | 3.5734 | LOCALLY_INFEASIBLE | — |
| Pareto | `α=2.5` | 6.1383 | 1.6620 | 1.6789 | 7.2687 | 5.5898 | LOCALLY_INFEASIBLE | — |
| Pareto | `α=3` | 2.5576 | 1.8467 | 1.8623 | 6.3155 | 4.4532 | LOCALLY_INFEASIBLE | — |
| Pareto | `α=5` | 0.5115 | 2.2160 | 2.2272 | 4.6343 | 2.4070 | LOCALLY_SOLVED | 131097.10 |
| Pareto | `α=10` | 0.0959 | 2.4930 | 2.4993 | 3.6052 | 1.1059 | LOCALLY_SOLVED | 127060.74 |
| Pareto | `α=20` | 0.0213 | 2.6315 | 2.6348 | 3.1645 | 0.5297 | LOCALLY_SOLVED | 125352.43 |

原模型在不确定 bus 上对确定性网络注入 `F` 施加 `F−p_minus≤a1` 和 `F+p_plus≥a2`。因此，单看这两条约束就有必要条件

`q_D(0.975)−q_D(0.025)=a2−a1≤p_minus+p_plus=3.0 p.u.`

Normal 的 0.3 组以及 Pareto 的 2.5、3 组都超过 3.0，因而这两条约束**自身互相冲突**。这解释了它们的不可行状态，无须把失败归因于潮流网络。宽度小于 3.0 只是必要条件，不保证其他网络约束可行。

以成功求解的 Normal `V_N=0.1μ` 组作为参照，Pareto `α=5` 的目标值高 3271.33（+2.56%）；`α=10` 低 765.03（−0.60%）；`α=20` 低 2473.35（−1.93%）。[发电机出力 CSV](results/teacher_one_load_dispatch.csv) 记录每个成功案例的全部 54 台发电机出力。总有功出力分别是 Normal 0.1 组 42.73 p.u.、Pareto 5 组 43.56 p.u.、Pareto 10 组 42.54 p.u.、Pareto 20 组 42.10 p.u.。原模型在这个不确定母线没有施加通常的确定性有功平衡，故不能把总出力差简单解释为网络损耗，也不能仅凭该数值认定已满足全部实际需求。

[母线状态 CSV](results/teacher_one_load_bus_states.csv) 记录每个成功案例的全部 118 个母线电压幅值与相角。相对 Normal 0.1 组，Pareto α=5、10、20 的最大母线电压幅值差分别为 0.00354、0.00094、0.00318 p.u.，最大相角差分别为 0.03121、0.00731、0.02364 rad。因此，至少在保存的求解结果中，三组 Pareto 的调度和网络状态并非完全相同。求解结果字典的 `status`、`objective`、`pg`、`vm` 和 `va` 均已导出；失败组的目标值与出力、母线状态留空，没有以失败迭代值冒充解。

## 解释与局限

在本次固定容差下，Pareto **没有普遍解决** Normal 的不可行性：较重尾的 `α=2.5,3` 反而因 95% 分位区间太宽而不可行，`α=5,10,20` 才可求得局部解。改变 α 会同时改变方差，因此这不是“只改变分布形状、其他统计量都不变”的因果检验。特别是 `α=10,20` 的方差远低于 Normal 0.1 组，不能把它们较低的成本解释为 Pareto 分布本身的优势。

此实验比较的是导师指定的**模型输入与求解字典**，并未评估真实需求样本下的线路过载、电压越限或供电可靠性，故不能据此宣称 Pareto 提高了运营可靠性。原求解器在不确定母线用分位数不等式替代了有功平衡，这也限制了对“可供电量”的解释；本实验未改写该公式。模型仅给出局部求解状态。Normal 定义允许负需求；两组负需求概率约为 `7.08×10⁻⁸` 和 `0.001188`，但本实验没有采样或截断，使用的 2.5% 分位数均为正。

## 文件与复现

- [实验脚本](normal_vs_pareto_case118.jl)：构造分布参数、分位数和三个输入字典，逐组调用原求解器。
- [结果 CSV](results/teacher_one_load_results.csv)：每组的分位数、输入边界、容差、状态与目标值。
- [出力 CSV](results/teacher_one_load_dispatch.csv)：成功组的发电机有功出力。
- [母线状态 CSV](results/teacher_one_load_bus_states.csv)：成功组的母线电压幅值和相角。
- [求解日志](results/teacher_one_load_solver.log)：Ipopt 原始输出。
- [基础测试](test/runtests.jl)：检查 Normal 分位数和 Pareto 均值、分位数公式。

在仓库根目录运行（需已安装 Julia 和本实验的 Project 环境）：

```powershell
& 'C:\Users\c1366\.julia\juliaup\julia-1.12.6+0.x64.w64.mingw32\bin\julia.exe' --project=experiments/extreme-case experiments/extreme-case/normal_vs_pareto_case118.jl *> experiments/extreme-case/results/teacher_one_load_solver.log
& 'C:\Users\c1366\.julia\juliaup\julia-1.12.6+0.x64.w64.mingw32\bin\julia.exe' --project=experiments/extreme-case experiments/extreme-case/test/runtests.jl
```

如需改选单一负荷或参数，可在运行前设置 `STUDY_LOAD_ID`、`NORMAL_VARIANCE_FACTORS`、`PARETO_SHAPES`、`TAIL_MINUS`、`TAIL_PLUS`、`EPS_MINUS`、`EPS_PLUS` 环境变量。修改这些值后须重新运行，不能沿用本报告数值。
