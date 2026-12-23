# 79 级原程序与证明材料导读

[主证明和四份附录](output/serre79_unconditional_review/README.md) · [复算入口](../../REPRODUCING.md#levels-73-and-79) · [七盘终判](output/serre79_unconditional_review/verify79.py)

本目录已包含 79 级离线包中的数据及补充源码。原说明中的 output/ 位于本目录下。请按 bundle.md 的独立 FQ 入口复算 O16。

供原批量任务迁移到 83 至 211 级时参考。以下路径相对项目的 output/。先看 serre79_unconditional_review/README.md 的完整证明稿和 descent/README.md、coordinates.md、height/README.md、forms/README.md 四个附录。以下将这一目录简称 U，将 serre79_kimi/closure79/ 简称 C。原件为尚待外审的计算机辅助证明稿，旧版实验与结果应按日期及实际适用条件取舍。

## 优先迁移的算法

1. **完整模点定位**。U/descent/regen.py 从零构造 317、1423 两张表。serre79_codex/alt79.py 用另一除法多项式复核。serre79_kimi/local79/replay79.py 串起坏处、好处、相对筛与重数。U/descent/arm79.py 和 verify.py 核对轨道、交矩阵和共同标度。移植时先重算非平方元、完整稳定子轨道、代表的 CM 轴和坏处特殊分量。参数为零的深盘须用同一光滑剩余点上的单位代换。79 的 317 表中 −8 和 −163 有相同 j，不可按 j 合并。
2. **秩、坐标及展开**。serre79_kimi/rank79/ 中 generate79.py、make_matrix79.gp、old79.gp、dimension_check79.py、rank79.py 及 C/generate_height79.py 是原程序。U/rank.py 独立使用所给整数矩阵做有界误差解析验算。C/forms79.py 选基并求 Hecke 作用，C/phi79.py 借用 serre73_wave2/logs/phi.py。U/tate.py 核对尖点展开与 Laurent 恒等式。素数、生成元、旧空间剔除、多项式精度与 Fourier 截断均须为新级别单独选择。
3. **混合高度**。先读 serre73_unconditional_review/SEPARATION.md。用 U/height/Recount.cs、findbasis.py、verify.py 和 U/angles.py 两路检验。原有 C/brandt79.gp、Horizontal79.cs、Even79.cs、beta79.py 与 serre79_kimi/height79/direct79.py 供比较。关键是证明竖直项始终属于同一干扰空间，再找 Hecke 坐标与其模形式系数联合的单位子式。79 仅需 −11、−67 一对 CM 点，两个 Krylov 行列式均为单位。新级别用完整轨道和相应的重数，逐一核实相交公式与两个可逆性条件。不得假设每级都能选出一对。
4. **固定项与局部微分**。先读 gemini_general_lemmas_1223/lemma1_discs/discs_theorems_en.tex 与 U/forms/README.md。C/points79.py、direct79.py、sscenter79.py、scale79.py 分别提供扭点、常规及超奇异中心的数据处理。serre79_kimi/third_kind79/、codex_1722/main79/、codex_1722/agent79/ 包含原始运算。U/forms/angular.py、recheck.py 和 small.py 核对角度、留数、循环输运和外轴。79 在 317 处选 U23、U26 两个角度对应，再逐盘选 C2 或 C4。23 和 26 是角度标签，两列的对应次数都是 80，固定除子为四倍尖点和。两条几何分支要合计。避开 C16 不等于免算 O−16 的两个二十次闭点。未找到够用的纯尖点列时才转向原有混合列和非尖点固定项。
5. **终判**。U/angles.py 从前述输入形成三列，U/verify79.py 验证 11 组选择。整数迹零约束应精确满足。先在局部域中除以非零 j 位移，再约化 L+sQ，包含 s=0。逐级区分已证和只读既有数组的部分。

## 复算范围

core_sources.txt 与 extra.txt 是相对项目根目录的源文件清单。若只收到证明稿和源码，可直接研究实现并迁移。完整数据复算还需原 79 级 ZIP 内的模符号整数矩阵、曲线数据、尖点展开及其余中间结果。仅有源码时不要宣称完整复跑。历史的 C12、C16 试验、review1722 下的复核副本和其他替代路径可能引用未附的原始缓存。旧记录有已被后续纠正的结果。

有完整 79 离线包时请在单独目录解压，保留相对层级。在 U 目录按 bundle.md 运行 python -B -X utf8 bundle.py --local，若需完整扩展再加 --extended。使用 Python 3.12、python-flint 0.9.0、NumPy 2.2.0，保留断言。O−16 请用 bundle.py --o16 单独复核，FQ 后端与原始定义多项式保持一致。旧的合并调用 small.py 16 曾在退出时垃圾回收崩溃。重建上游还可能需要 PARI/GP 和 PowerShell 7。历史生成器有的会写回工作目录，只在副本运行。
