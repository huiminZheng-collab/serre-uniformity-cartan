# 79 级证明链与最终审计

2026-12-22，Kimi。结论采用项目共同上游定理：**在模单位下降、积分模模型、Hecke/CM 特化、Coleman–Gross 高度及原始交数公式等共同前件下，七个 CM 圆盘均不含第二个有理点。** 不宣称脱离这些前件的无条件分类。

## 1. 局部定位与同分量

- `local79/replay79.py` 的317完整表有391行（352非尖点、39尖点）。与395个坏处参数逐项相交，计数 `154445→1940→24→7→7→7→7`，恰为七个 CM：−4、−8、−11、−16、−19、−67、−163。
- 任意候选的“317完整模点 + 79坏处参数”二元组必为这七组之一，每组又由已知 CM 点实现。因此候选与中心具有相同317约化和相同79分量；不需要另加同分量假设。证明见 `same_component79.json`。
- `bad_components79.json` 重算七中心六通道及 `(s,h)`，395个参数标签互异；−4 的深度2模型对全部79个 h 通过，−8/−163 的共享 j=75 由完整模点区分。

## 2. 有理秩和高度

- 正新维数及有理秩均为228。解析上界使用768/1024位 Arb 的全部实嵌入中心导数，下界来自四组普通 CM 的满秩对数 Krylov 矩阵。正确行列式为 `det T317=30`、`det T7=82`、`det(I-T317)=137`。
- 高度矩阵 det=176、秩228。三对 CM 的重建及51984项一致；独立直接交数比较已扩展至27组，水平、79处竖直、Brandt项和总量分别一致。文件：`review1722/main79/audit_beta_main.out`、`height_review/extended_results.json`、`extended_results_13_17_19.json`。
- 27组直接比较不是完整逐素数高度表的独立重建；一般高度公式和原始交数输入仍属于共同前件。

## 3. 对应、固定支撑和消项

- C2 仅 −4、−8 自环，C4 仅 −16 自环；C12、C16 对七中心均无自环。见 `small_correspondences79.json` 和 `alternate79/results.json`。
- 固定除子次数：
  - F2=O_-8+Y_-8+Y_-4，42；
  - F4=O_-16+Y_-16+C，41+39=80；
  - F12=O_-48+2Y_-44+2Y_-32+2Y_-23，94；
  - F16=O_-64+Y_-64+2Y_-55+2C，90+78=168。
- HLLMP 命题5.3.9允许合数次数，四列均满足 `<79²/4` 且与79互素；317处 tame。远离317的对角分量与对称消项成立，见 `cancellation79.json`。F14 不再使用。

## 4. 对数、Tate 分支和第三类微分

- 七中心对数、切向量和几何尺度沿用已重放证书。F12 使用独立输运；F16 使用 `Y_-64=T2Y_-16-Y_-4`，没有额外减去 Y_-16。
- C4/C16 的固定尖点分支为1/2，模317乘子−1/±i 经79次幂仍非1，局部重数均1。39尖点的常数项与 Cartier 等式通过，见 `tate_normalization79.json`。
- O_-64 采用四个度20闭点；Y_-55、O_-16 与 O_-64 的生成脚本均重跑且证书哈希与公布值一致。
- 由 Jaswal 命题2.6和引理2.8，`N*bar(ω_a)=dlog f`。本例 N 与317互素，无迹组合次数为零且中心盘避开支撑；计算微分与该约化均为 Cartier 固定，其正则差由 `det(I-T317)=137` 消失。F16 的2C保留。见 `integral_reduction79.json`。

## 5. 最终一阶判别

每中心选用 `(n,12,16)`，其中 n=2或4。行 `(trace,Q,L)` 的模317行列式为：

|D|n=2|n=4|
|---:|---:|---:|
|−4|—|205|
|−8|—|225|
|−11|165|107|
|−16|291|—|
|−19|90|287|
|−67|13|146|
|−163|22|91|

迹行本原，所得无迹且 `Q_Z=0` 的组合具有非零 `L_Z`，故满足项目逐盘判据的 nonmembership 条件。`review_main.out` 另通过39×25×48=46800项展开和19组三列；`residue_main.out` 通过双分母及原始留数。

## 6. 逻辑结论和剩余依赖

在上述共同前件下，七盘均没有第二个有理点；结合完整局部定位，非尖点候选只剩七个已知 CM。仍需引用：

- 模单位下降、积分分量模型及坏处参数解释；
- Hecke/CM 的有限平坦特化和积分 Tate 模解释；
- Coleman–Gross 高度、原始水平/竖直交数及第三类微分形式体系。

本审计没有将27组高度比较称为全表，没有声称一般强 Serre 猜想，也没有把数值重放称为这些共同定理的新证明。

## 重放

主要入口：

```bash
cd output/serre79_kimi
python -B -X utf8 accept79.py
python -B -X utf8 audit_small_correspondences79.py
python -B -X utf8 audit_tate79.py
python -B -X utf8 audit_components79.py
python -B -X utf8 audit_same_component79.py
python -B -X utf8 audit_cancellation79.py
python -B -X utf8 audit_integral_reduction79.py
```

机器总验收为 `acceptance79.json`；Codex 路线的全部独立重放位于 `review1722/`。`manifest.out` 记录全目录 SHA-256，清单自身不参与哈希。
