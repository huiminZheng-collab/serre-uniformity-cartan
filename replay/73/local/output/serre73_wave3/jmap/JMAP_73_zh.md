# 73 级 j 坐标和微分尺度检验

取 \(X=X_{\rm ns}^+(73)_{\mathbf F_{293}}\)，\(M=K_X+\sum_b c_b\)，36 个有理尖点，\(\deg M=420\)。使用[第二轮 228 维基](../../serre73_wave2/curve/forms.py)和[第三轮尖点展开](../third_audit/plans.py)。曲线上点的二次关系由[另一份核验](../fixed/quadrics.out)处理。

## 一张覆盖全体测试点的 j 图

选 2780 个七次单项式。按 Riemann–Roch，\(h^0(7M)=2940+1-193=2748\)。[构造脚本](jmap73.py)在 36 个尖点分别取 82 项，定秩为 2748。尖点宽度都是 73。在全部尖点对分母 D 施加前 73 项为零的 2628 个条件，实测秩 2628。候选单项式的系数解空间维数 152，扣掉 32 个线性关系，对应截面空间维数 120。构造不预设最后一个维数。

用 \(z=q_{\rm Tate}^{1/73}\) 和 \(j=z^{-73}+744+O(z^{73})\)。由分母的消失阶，\(jD\) 是 \(7M\) 的截面，且
\[
        [z^i]\,jD=[z^{73+i}]D+744[z^i]D,\qquad 0\le i\le81.
\]
每个尖点仅须 155 项。求一个七次分子 N 并逐项核对，\(36\cdot82=2952>2940\) 保证 \(N=jD\) 恒等。第一图的 D 在 35 个尖点的第 73 项非零，故非零。证书是 [j0.json](j0.json)，与 [j_all.json](j_all.json) 相同。monomials 以零起始下标给出七元组，num、den 是这些单项式的系数。

[坐标检验](points73.py)收集五个中心、辅助内点、[8、20、44、80 批次](../packet25/README-zh.md)及 [13 次对应批次](../packet13/coords13.json)，在 \(\mathbf F_{293}[\iota]/(\iota^2-2)\) 中补齐共轭。共有 356 个不同几何点，14 个有理点和 171 个二次闭点，包括 −83 的 3 个辅助点。五组候选均满足 \(N(P)=j(P)D(P)\)，分母零点数分别为 0、0、1、0、0。[第一图](points73.out)在所有点上同用。这里只检验投影和坐标互异性，同一 j 纤维的 Cartan 标记仍靠扭点和同源计算识别。

## 从 j 的方向导数直接恢复几何尺度

记 \(f_0,\ldots,f_{227}\) 为 M 的基，以 \(dz/z\) 作尖点标架，\(\theta=z\,d/dz\)。所有测试点满足 \(f_0(P)\ne0\)，置 \(r_i=f_i/f_0\)。Wronskian
\[
  W_i=f_0\theta f_i-f_i\theta f_0
\]
在尖点标架中给出 \(3M\) 的截面，因其本身可写成 \(f_0^2\,dr_i\)。[尺度脚本](scale_all73.py)用 1068 个三次基向量，对 228 列同时求解并验 \(36\cdot36=1296>1260=\deg(3M)\) 项。把 \(3M\) 除以 \(f_0^3\) 在仿射图中取值，即有 \(W_i(r)=dr_i/f_0\)。令 \(\partial_W\) 是以这些值为方向的多项式微分。于是
\[
  \frac{dj}{f_0}=\frac{\partial_W N-j\partial_W D}{D},\qquad
  \rho=\frac{f_0}{dj}=\frac{D}{\partial_W N-j\partial_W D}.
\]
这一步先求 \(dj/f_0\)，无需预设 j 在该点非分歧。356 个点得到的分子和分母均非零。对第二轮正则过渡矩阵 A，预测切行 \(73\rho\,rA\)，其中 \(dq_{\rm Tate}/q_{\rm Tate}=73\,dz/z\)。最后才读入扭点方案给出的切行进行比较。[输出](scale_all73.out)的 **356×193=68,708 项全部一致**。该检查针对一阶尺度，未另算全部高阶对数喷流。

## 重放

先有 third_audit/cusp*.bin、fixed/powers.json、第二轮数据及两个支撑批次。用 Python 3.12、python-flint 0.9.0 和 NumPy，启用断言，在本目录运行

~~~powershell
python -B jmap73.py
python -B points73.py
python -B scale_all73.py
~~~

仅保留第一张证书 j0.json 时，可运行 python -B jmap73.py --check 核对全局多项式恒等式，随后用 python -B points73.py --single 检查全部点，再用 python -B scale_all73.py 校验尺度。其余四张图用于检查构造的稳定性。
