# Changelog

## 2026-11-28

- `fix`: 展开仿射幂恢复极点时保存恢复出的偏移和斜率，而不是展开多项式的低阶系数；新增展开 DAG 回归并验证特化后的导数重构。
- `feat`: 对仿射分母的展开式精确常数倍幂进行恢复，非零参数首项作为条件传播；正性假设可消去该条件，回归覆盖 `lambda*(x+b)^2` 的符号缩放与导数重构。
- `feat`: 将线性极点规范为首一形式并合并精确相同的极点；仿射斜率幂精确并入分子，参数斜率附带非零条件且可由正性假设消除；回归验证符号斜率下 `(slope*x+slope*a)` 与 `(x+a)` 的同根合并。
- `fix`: 分母乘积中独立的符号常数因子现在也传播非零条件；恒非零的 `i`、`pi`、指数和其乘积/幂不再产生多余条件。回归覆盖 `exp(x^3)/(i*slope*(x+a)^2*(x+b))`。
- `feat`: 对仿射分母的展开式首一幂进行精确恢复，并支持独立符号偏移的多极点部分 Hermite 归约。
- `fix`: 下层 Risch 余项仍为 `unsupported` 时保留已验证的初等部分/余项；对数 Jacobian 换元依链式法则传递该部分结果，不伪称非初等。
- `test`: 覆盖独立参数极点、参数特化下导数重构，以及 `ln(x)` 换元和条件传播。

## 2026-11-27

- `feat`: 严格对数 Jacobian 换元可回代下层已证明非初等的部分分解，将初等部分复合并以 Jacobian 缩放余项，保留证明状态及条件。
- `test`: 覆盖 `ln(x)` 下两个偏移差为 1 的符号二重极点部分 Hermite 分解。
- `fix`: 对数 Jacobian 换元回代采用已验证的完整下层 Risch 结果作链式法则证书，避免复杂符号有理分母因化简失败而被丢弃；仅接受零余项的完整解。
- `test`: 覆盖 `ln(x)` 换元下两个符号参数重极点的超指数 RDE 完整解。
- `perf`: 对数超指数有理 RDE 在调用符号系数求解器前增加预算内有理式预筛，跳过不属于其输入域的候选。
- `test`: 重新构建并通过单对数生成元有理 cofactor RDE 回归。
- `feat`: 对数生成元有理 cofactor 的重复极点启用部分 Hermite 归约；递归分类余项，并在未分类时保留已验证的初等部分/余项分解。
- `test`: 覆盖符号系数重复极点，并验证 `D(elementary_part)+remainder=input`。
- `feat`: 对数超指数 RDE 的部分 Hermite 归约增加显式仿射极点后备路径，支持带符号常数偏移的重复极点。
- `test`: 增加 `(ln(x)+a)^-2` 参数化重复极点回归，验证抽出的部分原函数与余项精确重构输入。
- `feat`: `diff(expr, x, n)` 与 `differentiate(expr, x, n)` 支持 n 阶导数，并限制 `0 <= n <= 10000`。
- `test`: 覆盖 `D^100(x^2*exp(x))`、零阶恒等及阶数上限异常。

## 2026-11-26

- `feat`: R1 有理幂 Laurent-log RDE 支持精确符号常数系数；分别求解非共振与 `x^-1` 共振组，并逐组重构验证。
- `test`: 新增混合符号参数回归 `a*x^(1/3)*ln(x)^2+b*ln(x)/x`，检查零余项、无额外条件及原函数导数恒等式。
- `feat`: 单对数生成元超指数多项式 RDE 接受精确符号常数 cofactor 系数；仅接受逐系数与原变量导数均验证的原函数候选。
- `test`: 覆盖 `exp(ln(x)^3)*(3*a*ln(x)^3+3*b*ln(x)^2+a)/x` 的参数化 RDE 与精确导数。
- `feat`: 单对数生成元超指数 RDE 的指数多项式允许精确符号参数系数；首项参数未证明非零时返回明确条件。
- `feat`: 参数化超指数 RDE 可在返回首项/forcing/首个残差非零条件时给出条件化非初等证明。
- `test`: 覆盖符号二次率原函数、一般有理对数生成元、assume 消条件、参数退化点和条件化无解证书，并逐式验证导数。
- `feat`: 单对数生成元的超指数 RDE 扩展到有理 cofactor；通过形式变量调用有理 Hermite 求解，并要求零余项及原变量导数恒等式验证。
- `test`: 以 `t=ln(x/(x+1))` 构造 `R= u/(t+1)` 的有理 RDE，验证参数系数、零余项和回代求导。

## 2026-11-25

- `feat`: 有理幂 Laurent 对数 RDE 允许精确符号常数系数，按有理幂分组并验证共振/非共振递推。
- `test`: 覆盖 `a*x^(1/3)*ln(x)^2+b*ln(x)/x` 的符号参数、有理幂与 `x^-1` 共振项组合。
- `feat`: 严格 Risch 换元接受分母受次数预算限制的非整数有理幂代数生成元，并用原变量精确求导验证回代结果。
- `feat`: 标准换元失败后，对函数参数中的复合初等表达式尝试直接精确链式换元；包括公共因子提取在内，所有直接 Jacobian 候选都重放源恒等式后才接受。
- `test`: 增加正负有理幂、三角底数根式混合塔、多根式和/积/幂、符号幂及嵌套函数参数的严格积分回归。
- `test`: 覆盖参数退化的直接 Jacobian 换元：缺少完整链式因子时传播 `a != 0`，链式因子齐全时不添加多余条件。
- `docs`: 记录有理幂换元的支持范围及其不等同于一般根式塔完备性的限制。

## 2026-11-22

- `feat`: 对 `1/sqrt(a*x^2+b*x+c)` 增加 `a>0, 4ac-b^2>0` 的精确 `asinh` 判据；由正性和二次多项式恒等式验证导数，覆盖无有理点的 conic。
- `test`: 用 `1/sqrt(3*x^2+3)` 覆盖无有理点二次曲线的精确 `asinh` 原函数。
- `test`: 修正超小矩阵预算回归：有理指数的有限极点证书不依赖矩阵，因此仍应返回精确的 `proven_nonelementary`，而非 `resource_limit`。
- `feat`: 对单个多项式相位 `sin(g)`/`cos(g)`，用精确多项式 RDE 的完整递推残差证书及平方自由有理 cofactor 的简单极点证书证明非初等。
- `test`: 覆盖 `sin(x^2)`、`cos(x^3)`、`x^2*sin(x^2)`、简单实/复极点、符号振幅条件、零振幅和符号相位退化，并验证 `x*sin(x^2)` 仍按 RDE 得到初等原函数。

## 2026-11-21

- `feat`: 为有理点搜索预算内可找到点的光滑二次根式曲线加入有理斜率参数化；在参数域调用有理函数积分器，并用参数域导数及曲线商域逆代换证书验证后才接受。
- `feat`: 将二次曲线参数化扩展到 `sqrt(N(x)/D(x))`，其中分子、分母次数不超过二且乘积为非退化二次式；以 `Y=D(x)*sqrt(N/D)` 清分母，避免把一般四次根式误作 genus 0。
- `test`: 增加首项系数非平方的 `2*x^2+2*x+1` 上的 reciprocal-square-root、线性 cofactor 与线性极点积分回归；二次曲线专项测试通过。
- `test`: 增加 `1/sqrt((x+1)/(x+3))`、`x/sqrt((x+1)/(x+3))` 和 `1/(x*sqrt((x+1)/(x+3)))` 的有理根式回归；二次曲线专项测试通过。
- `docs`: 记录有理点搜索边界、单个二次常数扩张及保守回退条件；不把有理点搜索失败或积分器能力不足误判为非初等。
- `fix`: 对数生成元换元的递归原函数回代后增加候选、导数展开及条件节点预算，并对原变量做精确求导验证；超限返回 `resource_limit`，不验证的候选继续回退。
- `test`: 覆盖一层、两层对数生成元及非线性对数内层下的有理超指数换元，校验回代原函数及完整导数。
- `feat`: `c*exp(g)` 中 `c` 为已知非零精确有理常数、`g` 为有有限极点的有理函数时，使用局部极点阶证明超指数 RDE 无有理解，绕过通用矩阵求解；变量 cofactor 不走此快捷判定。
- `test`: 覆盖不可约二次极点、带多项式部分的有理指数、非零常数倍，以及由 `exp(-1/x)` 导数构造的可积邻例。
- `docs`: 说明有限极点证书的阶数论证、常数域适用范围与纯指数限制。
- `feat`: R1 指数-三角模态 RDE 接受多项式指数率，按次数界精确求解并复核多项式恒等式；同一引擎覆盖多项式乘指数。
- `feat`: 多项式率模态求解前合并整数幂和乘积中的指数生成元，支持负整数幂。
- `test`: 增加 `g=x^2..x^5` 的构造式多项式率 RDE 扫描，以及正/负指数幂、多个指数因子的双曲模态、多项式 cofactor 和无多项式模态解负例；三角有理 Risch 回归通过。
- `docs`: 记录新支持域、参数条件、指数幂界限和“单模态无解不等于积分非初等”的边界。
- `feat`: R1 指数-三角模态接受精确多项式角速度，并允许不带显式指数因子的纯三角/双曲模态。
- `test`: 新增非恒定模态率构造式积分、`x*cos(x^2)` 与 `sin(x^2)` 未完成状态回归；三角有理旧回归通过。
- `docs`: 记录多项式角速度支持域及模态搜索失败不构成非初等证明的限制。
- `feat`: 多项式角速度的双曲指数模态可复用超指数有理 RDE/Hermite 求解器处理有理 cofactor；要求模态余项精确为零才合并完整原函数。
- `test`: 构造式重复极点有理 cofactor 双曲积分通过，并验证复指数基下的导数恒等式；不支持的模态搜索不会升级为非初等证明。
- `fix`: 表达式系数有理 RDE 完整解成功时同时填充“初等部分/余项”输出，供模态合并调用方正确识别零余项；将已知非零的 `i` 乘积系数视为非零枢轴。
- `test`: 增加复系数圆三角有理 RDE 构造式回归，并确认结果不附加虚假的 `i!=0` 条件。
- `docs`: 记录双曲与复系数圆三角有理模态示例，以及一般复参数系数和参数退化分层仍未完备。
- `test`: 在指数有理 RDE 回归中显式验证 `x/e^x`、`x/2^x`，并覆盖解析器的 `e^(-x)` 幂节点：严格返回零余项、无额外条件的初等结果，且规范化后精确求导还原输入；交互式计算器也实测通过这两个命令。
- `feat`: 严格 Risch 入口迭代计算积分变量对应且可由精确微分器完全展开的嵌套正式 `D(expr,x)` 节点；未求值导数保守保留，预处理纳入 DAG 节点预算。
- `test`: 增加一阶/嵌套 `D` 对数链积分及超小节点预算用例；精确导数验证通过，预算耗尽返回 `resource_limit`。
- `docs`: 记录正式导数的终止、预算与保守失败语义，未实现的导数节点不会被误判成已知函数。
- `test`: 增加带符号仿射和有理内层的正式导数对数换元回归，要求严格零余项并精确求导验证。
- `fix`: 正式导数归一化现在在 DAG 遍历中提前执行节点预算，并限制展开、替换和最终化简结果，超限及时返回 `resource_limit`。
- `feat`: Risch 塔归约前识别显式指数乘积的精确链式原函数；要求总指数导数等于剩余系数，并验证完整求导恒等式。
- `test`: 覆盖 `(1+2*x)*exp(x)*exp(x^2)`，避免独立指数生成元路径漏掉直接乘积法则。

## 2026-11-20

- `feat`: 指数-三角乘积按频率模态求解多项式 RDE，支持多项式 cofactor 与零频共振积分。
- `test`: `x^2*exp(x)*sinh(x)` 的非共振和共振模态求导精确还原；三角有理回归通过。
- `docs`: 记录精确常数率、次数预算及复指数输出暂不自动美化的边界。
- `feat`: 严格 Risch 半角有理代换扩展到同一仿射基角的多个整数频率，覆盖任意频率顺序及圆三角/双曲分支。
- `test`: 增加 `sin(2*x)+cos(x)`、多频率混合及符号频率条件回归；三角有理与 RDE 核心测试通过。
- `fix`: 频率和偏移必须精确满足整数倍关系；非整数比及超出次数预算时保守回退，不把搜索失败判为非初等。
- `docs`: 记录半角递推的支持域、精确参数域验证和剩余限制。
- `feat`: 将半角有理代换扩展为有界的有理公度频率格，例如同时处理 `x/2`、`x/3`、`x/4`；非公度角继续保守拒绝。
- `fix`: 基角候选搜索不再原地修改观测角，避免后续候选频率和最小公倍数计算被污染。
- `feat`: 频率格中的角可带不同精确常相位；对相位应用三角加法公式，特殊角系数精确化简后进入有理 R0。
- `test`: 覆盖三种有理频率共享 `x/12` 基角、`6*pi` 相位、逆序输入，并确认 `x` 与 `sqrt(2)*x` 不会误判为公度。
- `docs`: 明确任意弧度相位形成当前系数域不支持的超越常数时仍返回未支持。

## 2026-11-19

- `feat`: 超指数有理 cofactor 支持显式仿射重复极点 `P(x)/L(x)^m` 的逐阶精确 Hermite 归约，包含符号多项式分子；不可证明非零的斜率/分母会作为条件传播。
- `test`: 覆盖符号二次指数下的三阶极点和一次多项式分子，并对非单位斜率仿射极点做 2–8 阶扫测；`test_risch_hyperexponential_reduction` 与 `test_risch_rde_core` 通过。
- `docs`: 说明仿射极点递推公式、条件和未覆盖边界。
- `fix`: proper-pole 非初等性证明现在要求指数率多项式确实非零；无法直接证明时保留一个充分的系数非零条件，没有条件输出通道则保守拒绝该证明，防止零率特化被误判。
- `test`: 参数化有理指数、超指数仿射极点和 RDE 核心回归均通过；覆盖符号率退化为零时不能沿用非初等结论。
- `test`: 增加 `exp(x^2)/(x^2*(x+1)^2)` 的双重复极点回归，确认通用 Hermite 矩阵路径给出经过验证的初等部分和非初等余项。
- `docs`: 区分单仿射极点免矩阵递推与数值多极点矩阵路径；未知平移参数下的多极点分层仍明确标为未支持。
- `feat`: 对明确乘积形式的不同仿射重复极点，按局部 Taylor 展开生成部分分式并逐项运行单极点 Hermite 归约；精确重构失败时不接受候选。
- `fix`: 仿射多极点候选会把变量无关的参数倒数留在系数域，并将 proper-pole 证书需要的非零条件传回严格积分结果。
- `test`: 覆盖 `exp(x^2)/(x^2*(x+a)^2)` 及 `a>0` 假设分支；精确验证重构状态、非零条件与初等/余项均非空。
- `feat`: 对 `exp(g(x))/L(x)^2` 增加精确部分 Hermite 步，其中 `L` 为仿射多项式且 `L'` 为非零常数；余项继续交由严格积分器分类。
- `fix`: 符号指数率与符号平移极点同时出现时，传播使 proper-pole 证书有效的非零条件，避免泛型符号矩阵消元产生不可验证的分式候选。
- `test`: 覆盖 `exp(k*x^2)/(x+a)^2` 的初等部分、余项和 `k=0`、`a=0` 退化排除；hyperexponential 与 RDE core 回归通过。
- `docs`: 记录显式步骤的推导、条件及仿射平方极点适用边界。

## 2026-11-17

- `feat`: 超指数有理 cofactor 的部分 Hermite 归约支持一般精确符号系数分母；解出 `A/B` 初等部分及平方自由分式/低次多项式余项，并用系数 RDE 恒等式复核。
- `feat`: 对多项式指数率的 proper-pole 余项加入局部阶数非初等证明；参数特化可能消去极点时传播 GCD 所需的非零条件。
- `test`: 新增 `exp(x)/(x+a)^2` 与 `exp(x^2)/(x+a)^2` 回归，检查部分原函数、余项、退化条件；超指数、有理指数与 RDE 核心测试通过。
- `fix`: 完整 RDE 可解或余项为零时保留旧的严格验证路径，避免部分约化改变已有原函数和参数条件。
- `docs`: 记录表达式系数部分 Hermite 归约及其保守边界。
- `feat`: 有理次数分析遇到超越叶子时，支持单一高次多项式指数生成元乘符号有理 cofactor 的完整 RDE；按系数恒等式精确重构后接受。
- `test`: 覆盖移位符号极点 `exp(x^2)*(2*x^3+2*a*x^2-x+a)/(x+a)^3`；无解或无法精确重构仍保守回退。
- `docs`: 说明完整符号分母 RDE 与部分 Hermite 归约的不同支持边界。
- `feat`: 超指数重复极点 Hermite 归约支持“精确公共常因子 × 有理系数多项式”分母；未知公共因子作为非零条件传播。
- `test`: 增加符号缩放分母的初等原函数、精确导数及非零条件回归；超指数与有理 RDE 回归通过。
- `docs`: 细化重复极点参数分母的支持范围及保守回退边界。
- `feat`: 重复极点超指数 Hermite 归约可按单项式线性处理精确符号分子系数，分母仍要求有理系数；候选由严格入口复核。
- `test`: 增加双参数有理 cofactor 的完整初等原函数回归，并检查不引入多余非零条件。
- `docs`: 记录符号分子系数归约方法与符号分母限制。
- `feat`: 重复极点超指数归约支持乘精确变量无关公共因子的有理 cofactor；非零条件按证明结果传播，正假设可消去条件。
- `test`: 覆盖未知公共因子与正假设因子下的初等部分、非初等余项及参数条件。
- `docs`: 更新符号公共因子的支持范围和限制。

## 2026-11-15

- `feat`: 单一超指数 Laurent 分支对有理 cofactor 的重复极点增加部分 Hermite 归约；剩余空间包含平方自由真分式与低于 `deg(g')` 次的多项式，并由严格入口继续分类、验证导数恒等式。
- `test`: 超指数回归覆盖 `exp(x^2)/x^2` 与 `exp(x^2)/(x-1)^2` 的部分原函数/余项恒等式，并确认简单极点 `exp(x^2)/x` 不会被错误地约掉。
- `docs`: 更新 `cas/RISCH.md`，说明新归约的边界、矩阵预算与未覆盖范围。

## 2026-11-01

- `feat`: 支持符号斜率指数生成元的高次有理积分。以 `t = exp(a*x+b)` 换元后，复用精确 `Q(t)` Hermite/`LogRootSum` 积分器，并通过原变量求导恒等式验证候选；测试覆盖 `1/(1+exp(a*x)+exp(2*a*x)+exp(3*a*x))`。
- `test`: `cas/test/test_risch_rde_core.cpp` 通过，输出 `risch core RDE cases ok`。
- 已推送提交：`9a46338` (`feat: integrate higher-degree symbolic-slope exponentials`)。

### Follow-up: 2026-11-02

- `test`: 增加符号斜率高次有理分母的重复极点回归，覆盖 `exp(a*x)/(1+exp(a*x))^3`；更新 `cas/RISCH.md` 中支持范围。
- `test`: 重新构建并运行 RDE 核心回归，通过，输出 `risch core RDE cases ok`。
- 已推送提交：`47b591d` (`test: cover symbolic-slope rational poles`)。

### Follow-up: 2026-11-03

- `feat`: 混合对数塔支持识别多个 `c*D(p)/p` 项之和，并接受乘在整个和外面的精确变量无关因子；逐项及总式均经精确导数恒等式验证，保留去重后的 `p!=0` 条件。
- `test`: RDE 核心测试通过；新增负增长率 `x/e^x` 与 `x/2^x` 回归并检查预期闭式。
- 已推送提交：`1c6c8ba` (`feat: integrate sums of mixed-tower log derivatives`)。

### Follow-up: 2026-11-03

- `feat`: 精确积分扩展到显式整数幂微分项 `c*D(p)*p^m`；`m=-1` 生成 `c*ln(p)`，其他整数幂按幂积分规则处理。支持混合对数/嵌套指数塔中的多项求和，并对候选原函数执行精确求导验证。
- `test`: RDE 核心回归通过，输出 `risch core RDE cases ok`；覆盖负整数幂、正整数幂及嵌套指数链。
- 已推送提交：`53b1d5f` (`feat: integrate integer-power differentials in exact towers`)。

### Follow-up: 2026-11-03

- `feat`: 将精确链式幂识别扩展到普通复合参数；普通 `integrate()` 在严格验证时使用调用者的紧凑输入，避免旧化简器先展开而漏掉链式结构。单层指数仍走专用分派，负幂条件不会被普通入口丢弃。
- `test`: RDE 核心回归通过；新增正/负整数幂复合参数验证，并确认普通 `context.integrate()` 返回已验证的无条件原函数。
- 已推送提交：`6bb6fa3` (`feat: generalize exact chain-power integration`)。

### Follow-up: 2026-11-03

- `feat`: 增加受限的有理换元积分：匹配精确 `D(p)` 因子，对 `p -> t` 后仅依赖 `t` 的有理式调用严格积分器，回代后验证完整导数恒等式；传播子问题条件，并为对数参数与负幂补充非零条件。
- `test`: RDE 核心回归通过，覆盖 `cos(x)/(1+sin(x)^2)`、`1/(x*(1+ln(x)^2))`，以及混合塔对数和负幂的条件保留。
- 已推送提交：`ce5638b` (`feat: integrate rational functions through exact substitutions`)。

### Follow-up: 2026-11-03

- `feat`: 有理换元现在可提出精确且与积分变量无关的乘法系数；换元后的有理式允许多项式项与真分式项相加，并支持当前 R0 表达式系数域内的符号参数分子。
- `test`: RDE 核心回归通过，增加符号系数正弦换元和 `ln(x)` 参数的混合有理换元验证。
- 已推送提交：`eddabc7` (`feat: support symbolic rational chain substitutions`)。

### Follow-up: 2026-11-03

- `fix`: primitive-pole 判定现在识别精确符号常数平移，如 `ln(x)+a`，并能对 `(ln(x)+a)^(-m)` 给出经重构验证的非初等证书；外乘未知常数时保留非零条件，零倍数仍返回零原函数。
- `test`: 新增平移对数 pole 回归，覆盖数值/符号偏移、多个 pole 阶、未知符号缩放与零缩放；focused suite 和 RDE 核心回归均通过。
- 已推送提交：`ea5ae69` (`fix: certify shifted logarithmic poles with parameters`)。

### Follow-up: 2026-11-03

- `feat`: 将 primitive-pole 归约扩展到 `A*ln(x)+B` 的有限阶负幂，精确归一化斜率并保留 `A != 0` 条件。
- `test`: 覆盖符号斜率/截距及 `m=1,2,3`；shifted-log pole suite 与 RDE core suite 均通过。
- 已推送提交：`9ab5a01` (`feat: normalize affine logarithmic primitive poles`)。

### Follow-up: 2026-11-05

- `feat`: 对只依赖 `log(a*x+b)` 的精确输入执行仿射内层换元，递归积分后回代，并保留未证明非零的换元斜率条件。
- `test`: 覆盖 `x+1`、`2*x+3`、符号 `a*x+b` 的对数 pole（阶数 1 到 3）；focused pole suite 与 RDE core suite 均通过。
- 已推送提交：`02ed54f` (`feat: substitute affine logarithm arguments in Risch`)。

### Follow-up: 2026-11-05

- `feat`: 将仿射对数换元扩展到其余部分也依赖积分变量的精确被积式，并在内层变量中递归求解后严格回代。
- `test`: 覆盖 `x^k*log(x+1)`、`x*log(x+1)^n`、非单位仿射斜率和 `log(x)^n`（`n=1..64`）；仿射对数回归与 RDE 核心回归通过。
- 已推送提交：`a48d87d` (`feat: extend affine log substitution in Risch`)。

### Follow-up: 2026-11-05

- `feat`: 对 `exp(P(log(g(x))))*D(log(g(x)))` 的有理系数多项式指数（`deg(P)>=2`）增加严格非初等性证书。
- `test`: 覆盖 `exp(ln(x)^2)/x`、有理对数内层，以及线性/二次可积退化对照；RDE 核心与仿射对数回归通过。
- 已推送提交：`77fc961` (`feat: certify logarithmic polynomial exponentials`)。

### Follow-up: 2026-11-06

- `feat`: 将 `exp(P(log(g(x))))*Q(log(g(x)))*D(log(g(x)))` 扩展为精确多项式 RDE；有解返回原函数，次数界内无解时返回非初等证书。
- `test`: 覆盖兼容三次 cofactor、低次方程不相容、已有非初等与可积退化样例；RDE 核心与仿射对数回归通过。
- 已推送提交：`fd40737` (`feat: solve logarithmic hyperexponential polynomial RDEs`)。

### Follow-up: 2026-11-07

- `feat`: 将单对数超指数积分从多项式 cofactor 扩展到精确有理 cofactor，复用有理 RDE 分母界与矩阵求解。
- `test`: 新增已知有理解的重复极点案例和无有理解的简单极点案例；`test_risch_rde_core` 通过。
- 已推送提交：`7e143e1` (`feat: solve rational logarithmic hyperexponential RDEs`)。

### Follow-up: 2026-11-07

- `feat`: 对 `exp(c*exp(a*x+b))` 的精确仿射 Ei 核加入有理 RDE 无解证明；非仿射输入不套用该证书。
- `test`: 专项回归通过，覆盖两个非初等核、一个非仿射未认证核及一个可积邻例。完整测试首轮发现参数线性积分把 `a*x+b != 0` 错列为参数条件；该条件修复随后包含于 `b73453f`。
- 已推送提交：`45471d4` (`feat: certify affine nested exponential Ei kernels`)。

### Follow-up: 2026-11-07

- `feat`: 通用 `integrate()` 现可将仿射嵌套指数 Ei 核转换为 `Ei` 原函数，并支持显式链式 cofactor 下的非线性内层；候选均以精确求导验证。变量相关奇点不再混入 Risch 参数条件。
- `test`: 重新编译并通过 `test_risch_exponential_rational`，覆盖直接、缩放仿射与非线性链式 Ei 原函数，以及参数条件过滤。
- 已推送提交：`b73453f` (`feat: integrate nested exponential kernels with Ei`)。

### Follow-up: 2026-11-07

- `fix`: 保留混合超越塔原函数中显式出现的非零对数参数与极点基底条件；继续过滤普通有理变量极点，避免把 `a*x+b != 0` 误报为参数约束。
- `docs`: 说明 `risch_result::conditions` 同时可携带这类超越塔表达式的定义域限制。
- `test`: `test_risch_rde_core` 与 `test_risch_exponential_rational` 均重新编译并通过。
- 已推送提交：`f09a344` (`fix: preserve mixed tower integration conditions`)。

### Follow-up: 2026-11-07

- `feat`: 严格积分器递推求解符号常斜率指数乘精确多项式，`exp(g(x))*P(x)` 通过 `Q' + g'*Q = P` 构造原函数，并附带斜率非零条件。
- `test`: 增加 `x^2*exp(a*x+b)` 与符号系数三次 cofactor 回归；`test_risch_exponential_rational` 和 `test_risch_rde_core` 均通过。
- 已推送提交：`f0a0806` (`feat: integrate symbolic-slope exponential polynomials`)。

### Follow-up: 2026-11-07

- `feat`: 显式 `exp(g(x))` 的严格积分新增精确非恒定多项式指数率下的多项式 cofactor RDE 路径；候选必须通过原被积式的精确导数验证。
- `test`: 覆盖 `d[x*exp(k*x^2+b)]/dx`，并补充非仿射符号率的有理 cofactor 构造原函数；`test_risch_exponential_rational` 通过。
- `docs`: 记录可验证支持子集及尚未完成的一般参数特化、极点界和无解证明。
- 已推送提交：`6997dfb` (`feat: solve polynomial-rate exponential RDEs`)。

### Follow-up: 2026-11-07

- `feat`: 为符号多项式指数率下的有理 cofactor 增加平方自由简单极点局部证书；标量率参数未知时返回非零条件，不满足证书前提时不作非初等断言。
- `test`: `exp(k*x^2+b)/x`、`exp(k*x^2+b)/(x^2+1)` 与 `k*(2*x+1)` 率用例验证证明状态、参数退化和条件传播；指数有理回归与核心 RDE 测试均通过。
- `docs`: 记录此证书的充分条件及重复分母等未覆盖范围。
- 已推送提交：`0e4d4cc` (`feat: certify symbolic-rate simple-pole obstruction`)。

### Follow-up: 2026-11-09

- `feat`: 显式 `exp(g(x))` 的符号非恒定多项式率分支，在多项式 cofactor 不适用时改用有界的表达式系数有理 RDE 求解器；仍仅接受精确导数回代成功的候选，不把求解失败当作非初等证明。
- `test`: 新增 `exp(a*x^2)` 乘简单与重复有理极点 cofactor 的构造原函数回归；`test_risch_exponential_rational` 通过。
- 已推送提交：`b083a20` (`feat: solve rational RDEs for symbolic polynomial rates`)。

### Follow-up: 2026-11-09

- `feat`: 非恒定符号多项式指数率的有理 cofactor 判据使用平方自由重数分解；混合重数分母中若有简单极点层，即可在率系数非零条件下证明有理 RDE 无解。纯重复因子仍不沿用该结论。
- `test`: `exp(a*x^2)/(x*(x+1)^m)` 对 `m=2,3,5` 均得到带正确退化条件的非初等证明，完整指数有理回归通过。
- `docs`: 记录重数层的判据和参数化 RDE 的剩余限制。
- 已推送提交：`97b0d92` (`feat: certify mixed-multiplicity hyperexponential poles`)。

### Follow-up: 2026-11-13

- `fix`: 表达式系数有理 RDE 现在用逐系数精确重构作为 `R' + g'*R = f` 的证书；证书通过后不再因完整导数表达式的化简形式不同而拒绝候选。
- `fix`: 对通过证书的有理候选执行精确多项式 GCD 约分，避免返回未约分的重复因子。
- `test`: 新增带自由分子系数的参数化构造例，并通过完整 `test_risch_exponential_rational` 回归。
- `docs`: 更新参数化有理 RDE 已覆盖范围与剩余限制。
- 已推送提交：`e0e5826` (`fix: accept certified parameterized rational RDEs`)。

### Follow-up: 2026-11-13

- `fix`: 参数系数有理 RDE 候选新增多变量多项式 GCD 约分；仅当商可解析为积分变量多项式、且 numerator/denominator 均通过精确回乘系数验证时才采用。
- `test`: 覆盖三次自由参数分子、重复平方分母和二次符号指数率；检查公共 GCD、精确商、零余项及无额外参数条件。
- `docs`: 记录该约分的证书要求及参数化 GCD 的适用边界。
- 已推送提交：`a2ee65c` (`fix: reduce parameterized rational RDE candidates`)。

### Follow-up: 2026-11-13

- `feat`: 超指数有理 RDE 的重复极点界在有理系数 GCD 不适用时，回退到精确变量无关表达式系数 Euclid；每次除法要求主元有非零证明，候选约分逐系数回乘验证。非代数表达式 DAG 不再交给通用多项式因式分解器，避免崩溃。
- `test`: 增加平移重复二次分母及 `(x^2+e)^2` 精确常数系数案例；参数退化无法证明时仍拒绝泛型化。`test_risch_exponential_rational` 与 `test_risch_rde_core` 均通过。
- 已推送提交：`40884d3` (`feat: support exact constant-field hyperexponential RDE gcd`)。

### Follow-up: 2026-11-13

- `feat`: 表达式系数超指数有理 RDE 在无条件求解失败后可安全重试；只有精确重构成功时才返回候选，并将 GCD/回代主元所需的非零条件附到结果。示例 `(x^2+p)^2` 会显式排除重根退化分支。
- `test`: 参数化重复极点与符号参数极点回归通过；`test_risch_exponential_rational`、`test_risch_rde_core` 均通过。
- `docs`: 更新 `cas/RISCH.md` 的条件传播支持范围及限制。
- 已推送提交：`b243a6b` (`feat: propagate symbolic RDE nonzero conditions`)。

### Follow-up: 2026-11-14

- `feat`: 单一指数生成元有理换元在低次数 RDE 路径未覆盖时，回退到严格 R0 有理积分；只接受换元后与原变量无关的精确有理函数，并验证代回后的完整导数。
- `test`: 新增 `exp(x)/(1+exp(x)^7)` 高次分母用例；`test_risch_exponential_rational`、`test_risch_rde_core` 及 CLI 积分验证通过。
- `docs`: 记录此支持域以及含 `x` 依赖系数、多生成元与近似系数的边界。

### Follow-up: 2026-11-14

- `feat`: 单一指数有理换元新增表达式系数回退，分子可含精确符号常数；分母可在严格提取公共标量后复用数值 R0，未知标量以非零条件传播。
- `fix`: 递归有理积分预算耗尽时保留原变量中的原被积式与零初等部分，避免泄漏临时换元变量；合并条件时保留上游条件。
- `test`: 覆盖 `a*exp(x)/(1+exp(x)^7)`、`2*a*x*exp(x^2)/(1+exp(x^2)^7)` 和 `exp(x)/(a*(1+exp(x)^7))`，验证条件及完整导数恒等式；完整 `test_risch_exponential_rational` 通过。
- `docs`: 更新 `cas/RISCH.md` 的符号系数范围与限制。

### Follow-up: 2026-11-15

- `fix`: 单指数非线性有理换元对纯数值低次数核改用临时生成元中的精确有理导数证书，并核对 `D(exp(g))=g'*exp(g)`；避免原变量化简器未约掉等价有理常数时误报验证失败。
- `fix`: 严格证书不覆盖的符号系数低次数分支继续使用原参数化路径，避免误拒符号二次极点及带指数常数偏移的已有结果。
- `test`: 新增 `exp(x^2)` 与 `exp(2*x^2)` 相关生成元有理核回归；`test_risch_exponential_rational` 和 `test_risch_rde_core` 均通过。
- `docs`: 说明临时生成元证书、指数整数相关归一化及当前参数系数边界。
- `feat`: 对 `exp(k*g(x))*P(x)` 的多项式指数 RDE 增加精确降次归约，提取可积的初等部分，并将低次剩余项交给原有判定器。
- `test`: 新增 `x^3*exp(x^2)`、`x^2*exp(x^2)`、`x^4*exp(x^2)` 和负指数率回归；新测试、`test_risch_rde_core` 与 `test_risch_exponential_rational` 均通过。
- `docs`: 记录该归约的前提及有理 cofactor、符号系数和一般有理指数率的未覆盖边界。

### Follow-up: 2026-11-19

- `feat`: 对显式乘积形式的多个仿射极点增加表达式系数部分分式展开，并将重复极点递归交给超指数 Hermite 归约；重构恒等式以精确多项式交叉相乘验证。
- `fix`: 修复重复仿射极点归约将变量无关负幂误识别为第二个变量极点的问题；proper-pole 证书现在接收并传播符号条件。
- `test`: 覆盖 `exp(x^2)/(x^2*(x+a)^2)`、混合重数极点 `exp(a*x^2)/(x*(x+1)^m)`（`m=2,3,5`）及 `a=1/2` 特化；`test_risch_hyperexponential_reduction` 和完整 `test_risch_exponential_rational` 通过。
- `docs`: 记录显式仿射因子乘积范围、精确验证要求及参数主元条件可能保守的限制。

### Follow-up: 2026-11-20

- `fix`: 在公开 `risch_options` 中声明 `maximum_rothstein_degree`，使严格积分器的 RT 次数预算与实现及调用方测试一致；默认仍为 6。
- `test`: 新增 7、8 次平方自由分母 RT 回归，验证零余项、节点预算和展开后导数恒等式。

### Follow-up: 2026-11-22

- `feat`: 多项式相位三角模态的超指数有理 RDE 现在可报告精确消元矛盾；在分母界、次数界完整且 pivot 均可证非零时，扩展有理振幅的受限非初等证书到部分重复极点。
- `test`: 增加 `sin(x^2)/x^2`、`sin(x^2)/(x^2+1)^2` 和三重极点回归；另测构造式可积重复极点及外乘符号振幅的条件传播。
- `docs`: 记录新证书的严格前提和参数、预算、非有理解等未覆盖边界。

- `test`: 为超指数 Hermite 归约补充不可约二次重复极点 `exp(x^2)/(x^2+1)^2` 的精确部分分解与非初等余项回归；交叉相乘检查分解恒等式。
- `docs`: 明确记录该输入的初等部分、余项和验证方式。

- `feat`: 严格 Risch 入口支持可消去原变量的递归指数生成元换元，例如 `exp(x)/(1+exp(exp(x)))`；只接受完整低层原函数并传播条件。
- `test`: 增加嵌套 logistic 积分及递归深度预算回归。
- `docs`: 记录指数生成元换元的适用条件、验证方式和预算语义。

- `feat`: 将严格 Risch 的递归换元扩展到显式三角/双曲链式生成元，支持跨 `sin` 与指数塔递归积分。
- `test`: 增加三角/对数跨塔积分以及余弦导数负号回归。
- `docs`: 更新可参与递归换元的生成元集合及当前不支持范围。

- `feat`: 递归生成元换元加入自然对数，允许对数与指数 RDE 跨塔组合。
- `test`: 增加 `ln(x)` 到指数二次率的递归积分回归。
- `docs`: 补充对数生成元的换元语义与示例。
- `fix`: 提出变量无关因子后，若因子抵消了子积分的非零参数条件，且零值特化后的原函数仍通过精确导数验证，则不再传播该冗余条件。
- `test`: 覆盖 `a*cos(a*x)/(1+exp(sin(a*x)))` 无需 `a!=0`，以及隐式斜率输入仍需 `a!=0`。
- `test`: 为递归指数生成元换元增加三层指数 logistic 回归，验证原函数结构及嵌套链式导数。
- `docs`: 记录当前递归深度验证结果，并澄清它不等于一般超越塔 Risch 求解完备。
- `feat`: 递归生成元换元扩展到反三角与反双曲函数，使用完整 Jacobian 变换 cofactor。
- `fix`: 非乘积形式的复合换元按完整 `D(generator)` 除 cofactor；不再丢掉内层链导数。
- `test`: 覆盖六类反函数 logistic 积分及复合生成元 `atan(x^2)`。
- `test`: 检查 `atan(a*x)` 在显式链式导数抵消后不遗留多余的 `a!=0` 条件。
- `test`: 反函数生成元增加有理 cofactor `D(g)/(1+g^2)` 的 R0 递归回归。
- `feat`: 将 `log_2`、`log_10` 纳入严格入口的递归生成元换元，导数使用精确 `ln(base)`。
- `test`: 为不同底数对数增加 logistic cofactor 递归积分回归。
- `feat`: 将平方根提升为递归代数生成元，精确使用 `D(sqrt(g))=D(g)/(2*sqrt(g))`。
- `test`: 增加复合平方根生成元下 logistic 与三角 cofactor 的递归积分回归。
- `docs`: 记录反函数换元的局部可微域条件与尚未支持的通用代数扩张边界。
