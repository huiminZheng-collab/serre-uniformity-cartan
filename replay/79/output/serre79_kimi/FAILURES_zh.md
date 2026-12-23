# 79 级失败与修正记录

- `loops_common79.out`：本机 PARI 2.15.5 的 `polmodular` 不支持合成级 12、14、16，该路线未产生证书；改用原始 CM 范数与超奇异约化审计。
- `closure79/choose_first8.out`：Eisenstein 乘积只取 `b≤8` 时秩为228，不足 `H^0(M)` 的266维；扩大到 `b≤16` 后秩266，常数秩38、正则核228，见 `choose.out`。
- `check_curve79_main.py` 初版把 JSON 的二元列表直接放入 `set`，触发 `TypeError`；改为二元组后通过。这是检查器类型错误，不是数学数据错误。
- `check_hecke79_main.py` 初版把四个228×228矩阵按行堆叠，由于恒等块已占满列秩，错误地以228判失败；改为每个矩阵展平为一个长度228²的行后，秩4并通过。
- `rank79/screen79.py` 和 `centralizer317.py` 曾把228维特征多项式的 `det(T)` 写成 `-P(0)`，正确为 `P(0)`。因此旧值 `det T317=287`、`det T7=235` 应改为30、82；`det(I-T317)=137` 和全部可逆性不变。旧日志保存为 `aux317_sign_bug.out`、`centralizer317_sign_bug.out`。修正后 `closure79/link79.out` 两边均为30，并新增相等断言。
- 主代理一次在 `closure79` 错目录调用 `screen79.py` 产生的路径错误日志已删除；随后已在 `rank79` 正确目录完整重跑。
- `closure79/span79.err` 曾把坐标 RREF 的主元列误作原始指标行号，选出的228行不可逆。现改为对转置做 RREF 以选择独立行；`span79.py`、`indices79.py` 与光滑指标版本均统一此修正，并重新断言主元矩阵行列式非零。
- `height79/incomplete_missing_valuation1/` 的直接高度初版只枚举 `79^2|M_x`，漏掉 `v_79(M_x)=1`、`g1(1)=1/78` 的纯竖直贡献。水平项比较通过不能捕获此遗漏。已从头重算完整候选。
- 主代理总高度比较器曾把闭包已含 `B_q^2` 的 Brandt 项再做一次 `1,-2,1` 位移，形成虚假差异。正确比较的最小例两边均为303；该比较错误不视为 Brandt 反例。det=176 β 已由独立九组审计及后续52个直接样本支持。
- `closure79/stage_log48.json`：O_-48 轴与39个射影点完成，但形式群切向量未过独立 Wronskian、Cartier 未过 T317，故对数路线失败且 `complete=false`。完整分裂12扭点的2760次扩域路线放弃。另发现 closed_log48 对已共轭的第二个根再次取共轭，得到2L而非L+σL；已修正。最终变参数模型和权二缩放由 Codex 指出并经闭包重跑，`stage_closed48.json` 现为 complete/cartier/scale=true，旧失败保留。

- `alternate79/trace_zero79.py` 初版光滑筛把素性谓词误写为 `n%s`，使含大素因子的合数混入并在 Hecke 递推出现 `KeyError: 79`。改为 `r%s` 后完整重跑通过；接受的零迹扫描只使用修正后输出。
- 模317零迹路线本身经完整扫描判定不经济：n=289,329,812 的固定次数均远超公共三列，不计作闭包进展。

- 恢复后的只读独立复核发现 `fixed16.py` 的 `normalized()` 多减了一次 `y16`。旧式非尖点次数为89，且与已验收 `Y_-64=T2Y_-16-Y_-4` 的形式对数不一致；若不修正会在次数90断言处失败。主代理已对照 `check_transport79_main.py` 删除多余项，修正为 `remainder+C2(eta_-16)-eta_-4`。静态修正记录见 `third_kind79/fixed16_transport_correction.json`，尚不把它计作 F16 数值证书。

- `O64_cache_audit_main.py` 拒绝现有两个 O_-64 环境作为证书：每环境实部 Cartier 失配9091，半线性虚部失配9092。虚部直接求和全抵消，说明第二环境已存实际共轭值，不能再额外取负；但直接和仍有9091个实部 Cartier 失配，直接/轴向切向量更有全部9120坐标不一致。因此这里同时存在合并方向错误和底层数据/收缩不一致，必须重建或定位权重，不允许仅靠合并补丁验收。

- O_-64 调试中曾假设把40维域表示截成20维半轨道即可修复；该假设错误，`EE` 赋值和 corr 断言均拒绝。原始 `F^40=-I` 自洽，已恢复原维数断言。此试验无证书；确定修正仅为直接共轭求和，direct 根因继续由独立 outer_log79 路线排查。

- `outer64_main.out`：独立 outer_log79 轴构造在40次域后请求 degree multiple 12264，已在实际扩域前停止，未生成 `outer64_main.json`。direct 缓存的首轨道射影 j 实测 `[99,0]`，而 root_lift 要求 `[35,108]`；因此 direct 原始收缩本身无效，不能仅修合并代码。

- O_-64 direct 的具体根因已由独立复核定位：`trace_value` 把40维域 Frobenius 求和误写为20次循环，漏掉后20项。现改为 `for k in range(d)` 且 `case=cases[k % r]`，区分40个域 Frobenius 位置与20个 Cartan bucket。此前关于截断值坐标的尝试已撤回；最终接受标准仍是射影 j、逐环境 Cartier、轴向切向量及40轨道全部通过。

- `audit_small_correspondences79.py` 开发中依次暴露：漏计已定位的 Y_-8/Y_-16 和外标记数；把 Legendre 的 `P-1=78` 误与整数−1比较；用正判别式模4代替负判别式模4；把固定次数写成2d−tr而非2d−2tr。所有断言修正后从零重跑通过，`small_correspondences79.json` 只含最终核对结果，旧失败输出不作为证书。

- `audit_components79.py` 初版把七中心纤维都预设为41个反交换点，忽略普通中心的单点纤维及 −4 四扭曲共享同一模点。改为核对 `fixed_count_sum=sum(cartan_counts)` 与去重关系后通过；这不是局部表错误。
