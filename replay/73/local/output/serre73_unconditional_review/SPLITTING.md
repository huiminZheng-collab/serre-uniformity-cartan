# 一阶盘内判据在更换整分裂时是否不变

本节沿用 [Jaswal，§2，特别是引理 2.2、命题 2.6 与引理 2.8](https://arxiv.org/pdf/2611.25183v1#page=6) 采用的 Coleman–Gross 高度和第三类微分约定。以下只讨论第一阶。固定局部对数分支及其他处的规范，\(q\ge5\) 为好素数，假定
\[
                  q\nmid N_q=\#\bar J(\mathbf F_q).
\]
令 \(L=H^0(\mathcal X,\Omega^1)\)，\(H=H^1_{\rm dR}(\mathcal X/\mathbf Z_q)\)。Hodge 正合列是
\[
 0\to L\to H\xrightarrow{\pi}\operatorname{Lie}\mathcal J\to 0 .
\]
取两个整分裂 \(s,s'\)，其差 \(A=s'-s\) 从 \(\operatorname{Lie}\mathcal J\) 映入 \(L\)。在需要对称高度时两补空间都取各向同性。

## 微分与高度

对有理度零除子 \(D\)，第三类微分 \(\omega_D^s\) 的留数为 \(D\)，且 \(\Psi(\omega_D^s)\) 在 \(s\) 的像中。由万有向量扩张投影到 Jacobian 时对数的函子性，\(\pi\Psi(\omega_D^s)=\log_J[D]\)。\(\Psi\) 在全纯微分上为标准嵌入。两微分留数相同、极点至多为一阶，故其差全纯，且
\[
    \omega_D^{s'}-\omega_D^s=A\log_J[D].
\]
因为 \(N_q[D]\) 进入形式群且 \(N_q\) 是单位，\(\log_J[D]\in q\operatorname{Lie}\mathcal J\)。这就说明同一个有理度零留数除子的规范微分在避开极点的盘上模 \(q\) 不受整分裂影响。这里也允许由非有理点组成的有理除子，须先求和再应用结论。

对不交的有理度零除子 \(D,E\)，只有 \(q\) 处的积分随分裂而变。全纯积分是 Jacobian 对数，故
\[
   h_{s'}(E,D)-h_s(E,D)
    =\langle\log_J[E],A\log_J[D]\rangle\in q^2\mathbf Z_q.
\]
取有理等价的不交代表即推广到相应的有理除子类。不要求混合高度的各个局部项分别在两个分裂下相同。定义 \(\kappa=q^{-1}\log_J\)。若 \(\kappa\) 给有理点自由格张量 \(\mathbf Z_q\) 到整切空间的同构，且在一个分裂下 \(h_s=q\beta_s(\kappa,\kappa)\) 的矩阵整，则另一个分裂下矩阵也整，且
\[
                     \bar\beta_{s'}=\bar\beta_s .
\]
即使尚未证明对数同构，两个分裂的 \(h/q\) 在有理点对上的差仍被 \(q\) 整除。

## 直接核查约化微分

对 \(D\) 如上，在特殊纤维选 \(\bar f\) 使 \(\operatorname{div}\bar f=N_q\bar D\)。可通过给极点加足够高重数、令一阶上同调消失来提升 \(\bar f\)，使零极点落在指定的盘内，详见上述引理 2.8。于是 \(N_qD-\operatorname{div} f\) 在每个几何盘上次数零。由命题 2.6，在不遇支撑的盘上
\[
       \bar\omega_D^s=N_q^{-1}d\log\bar f.
\]
右边 Cartier 固定。任取另一个具有相同留数和至多相同单极点的 Cartier 固定解，其差为 Cartier 固定的全纯微分。若在 \(\mathbf F_q\) 上 \(1-\mathcal C\) 在全纯微分上可逆，解便唯一。这里 \(\mathcal C\) 是 Cartier 算子。可以直接检查矩阵，或由 Cartier 与 Hasse–Witt 的对偶以及点数公式得出。需要在 \(\mathbf F_q\) 上取固定解，不能把这个线性可逆结论直接移到代数闭包上。

73 级取 \(q=293\)，\(\det(I-T_{293})=195\bmod293\)，由 Eichler–Shimura 点数公式知 \(N_q\) 是单位。只有迹零组合
\[
 D_Z=\sum_i a_i(F_i-2C_i(y)),\qquad \sum_i a_i\operatorname{Tr}(C_i)=0
\]
自动次数零。对单个次数不为零的差，须先扣除适当倍数的统一基除子，再以组合消去该项。这里的迹始终指在正则微分空间上取迹。

## 边界

这证明了第一阶量 \(\bar\beta,\nu_Z,H_Z,Q_Z,L_Z\) 的分裂不变性。它允许两条独立计算采用不同的整分裂，前提是各自的规范化确实来自上述构造。它没有允许随意增加某个全纯微分、遗漏 Cartier 条件、错配 Weil 基或错用度数。若 \(q\mid N_q\)、分裂有分母、或需要再高一阶的值，上述结论不能照搬。若证明中还需要特征零下精确的 Hecke 自伴性，仍可选择一个相容分裂做证明，不能由一阶相等推出特征零下自伴。
