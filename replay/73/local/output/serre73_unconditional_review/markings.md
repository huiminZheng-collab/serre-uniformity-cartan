# 73 级的 CM 轴、闭点对数与第三类微分

这里分开讨论从 CM 判别式到标记、从标记到对数、从留数到第三类微分三个箭头。第一节形式化了云端 proof73 进度记录给出的低次数识别法，第二节给出允许普通长轨道的版本和两组易错点的负对照，第三节整理现有的消分母法。未使用 Wang。这里只核查了指定环节。

## 1. 低次数轴识别

设 \(E/\overline{\mathbf F}_q\) 是椭圆曲线，\(q>3\) 为素数，\(n<q\)。对 \(\deg\alpha=\deg\beta=n\) 的两个自同态，若它们对不变微分的拉回系数相等，且 \(4n<q\)，则 \(\alpha=\beta\)。事实上 \(\alpha-\beta\) 的微分为零，若非零，其不可分次数至少是 \(q\)。另一方面次数的平行四边形律给
\[
 \deg(\alpha-\beta)+\deg(\alpha+\beta)=4n.
\]
更一般地，不同次数时只需 \((\sqrt{\deg\alpha}+\sqrt{\deg\beta})^2<q\)，由次数二次型的三角不等式即得。

设现有 CM 阶判别式 \(D<0\)，选 \(t=0,1\) 使 \(D\equiv t^2\bmod4\)，\(n=(t^2-D)/4\)。在好约化处，\((t+\sqrt D)/2\) 与其共轭给出两个次数 \(n\) 的自同态。设 \(q\nmid D,\ 4n<q\)，对给定的 \(j\) 采用同一特殊纤维模型。它们的拉回系数分别为 \(x^2-tx+n=0\) 的两根，因为共轭与之和为 \([t]\)，且两根不同。故只需出具一条在该曲线上保原点、次数为 \(n\)、拉回系数满足此式的有理函数恒等式，就必为这二者之一。相应 \(p\) 扭点矩阵 \(M\) 确定 \(\pm(2M-tI)\)。需 \(p\nmid 2D\) 且在非特殊 \(j\) 处将模型同构选到正负号。若有额外自同构须对其作用取轨道。核查时可先算 \(M\) 的迹模 \(p\)，若 \(4\sqrt n<p\)，由 Hasse 型迹界唯一恢复整数迹，即可推出微分的二次式。

在 \(p=73,q=293\)，[13 批](../serre73_wave3/packet13/axes.py) 及 [2、5 批](../serre73_wave3/packet25/axis.py) 属于这个范围。实际用到的所有 CM 判别式均满足 \(4n\le164<293\)，也满足迹唯一性。给定轴后检查标记 \(J^2=5I,\ \mathrm{tr}J=0\) 的交换或反交换条件即可。轴法不能单独辨认两个不同判别式恰落在同一 \(j\) 上的标记，须对两个轴分别运算并在同一扭点基下比较标记，或比较同一嵌入中的射影坐标。见 [−44 与 −80 的分离](../serre73_wave3/packet25/README-zh.md) 以及 [−28 与 −51](../serre73_wave3/packet13/README-zh.md)。无需将 \(q\) 处的 CM 轴和 \(p\) 处模单位的局部尺度 \(G_k\) 联系起来。

## 2. 对数的闭点权与换提升检验

在 \(X_{\mathrm{ns}}^+(p)\) 的好素数 \(q\ne p\)，用 \(q\ge5\)，避开 \(j=0,1728,\infty\)。取未分歧的 CM 提升及其所有共轭，使完整模点在约化及提升时都按同一 Frobenius 轨道排列。用 \(\sigma\) 表示算术 Frobenius，\(u=j(P)\)。设 \(\omega/dj=\sum a_i X^i,\ X=j-u\)，系数在局部整环。计算 \(q^{-1}\log_J[(q+1-T_q)\sum P]\) 对 \(\omega\) 的值，要将每个靶盘的负项取局部积分后取负号，再按标记取迹。

在超奇异盘，设完整点满足 \(\sigma^2P=P\)。全部 \(q+1\) 个 \(q\) 次核的商在特化后由相对 Frobenius 给出，因为超奇异曲线只有一个阶 \(q\) 的几何子群概形。故从 \(\sigma P\) 出发所有像落回 \(P\) 盘。取
\[
 B(X)=\Phi_q(\sigma u,u+X).
\]
在普通盘，要求源为 canonical lift，例如普通 CM 且阶导子素于 \(q\)，其 connected 核的商是 Frobenius 提升。它对标记的作用按素于 \(q\) 的扭点输运，所以从 \(\sigma^{-1}P\) 来的该项位移为零。其余 \(q\) 条来自 \(\sigma P\)，特化为 Verschiebung 商，和相对 Frobenius 的合成是标量 \([q]\)，在此模问题上作用平凡。因而从 \(\sigma P\) 消去 connected 核的因子，取
\[
 B(X)=\Phi_q(\sigma u,u+X)/(X+u-\sigma^2u).
\]
这个公式不限定完整标记的轨道长度。即使 \(\sigma^2u=u\)，也要区分完整标记，除去 \(X\) 理由是 canonical 项位移为零。一般非 canonical 提升不能这样删项。在本级普通根均有理，所属 CM 阶导子素于 293。还可直接用全多项式末权为零核验。

记 \(B(X)=\prod(X-x_i)=X^d+\sum b_m X^{d-m}\)，各 \(b_m\in q\mathcal O\)，来自同盘特化和整环未分歧性。则
\[
 -\sum_{m\ge1}\frac{\sum_i x_i^m}{m}T^m
 =\log(1+\sum b_mT^m)\equiv\sum b_mT^m\bmod q^2 .
\]
这是形式幂级数逐系数恒等式，右端对数的第 \(k\ge2\) 次幂贡献估值至少 \(k-v_q(k)\ge2\)。且系数随 \(m\) 趋向零，因为 \(k\ge m/d\)。故每靶盘在取迹前的贡献为 \(\sum_{m=1}^d(b_m/q)a_{m-1}\bmod q\)。无需除模 \(q\) 意义下的 \(m\)，因而可保留 \(m=q\)。超奇异的 \(m=q+1\) 也不可擅自截去。这个推导接受标准的良约化模曲线及普通 canonical lift 性质，未重证这些背景定理。

**负对照。** 若 \(\bar u\in\mathbf F_{q^2}\)，用未除因子的 \(\Phi_q\)。由 Kronecker 同余
\(\Phi_q(A,B)\equiv(A^q-B)(A-B^q)\bmod q\)，同时换 \(u\mapsto u+q\delta,\ \sigma u\mapsto\sigma u+q\sigma\delta\)，有
\[
 \Delta\Phi_q(\sigma u,u+X)\equiv q(\delta X^q-\sigma\delta X)\pmod{q^2}.
\]
故只有第 1 和第 \(q\) 权会变。若只验末权，相同剩余 \(j\) 下的两个不同提升无法区分。按旧资料 [模多项式](../serre73_wave2/logs/phi.json) 及 [CM 提升](../serre73_wave2/divisors/packets.json) 在 \((\mathbf Z/293^2)[\iota],\ \iota^2=2\) 用两重 Horner 重新算了 19 个代表。12 个超奇异末权均非零，7 个普通末权均为零。两个差向量按第一判别式减第二判别式为

|判别式|\(\bar u\)|第 1 权的差|第 293 权的差|相同末权|
|---|---|---|---|---|
|−28、−51|212|185|108|272|
|−44、−80|\(229+47\iota\)|\(64+48\iota\)|\(229+48\iota\)|292|

复核脚本从工作区根目录运行。此次比较了 13 批和 2、5 批保存的五张表共 1470 项，全部相同。没有从头生成原始 \(\Phi_q\)、类多项式或正则微分。

~~~python
from pathlib import Path
import json
def get(s):return json.loads(Path('output/serre73_wave'+s).read_bytes())
q=293;m=q*q
A=get('2/logs/phi.json')
pack=get('2/divisors/packets.json')
def wt(u,v):
 c=[]
 for row in A[::-1]:
  a=b=0
  for h in row[::-1]:a,b=(u*a-2*v*b+h)%m,(u*b-v*a)%m
  c.append((0,0))
  for k in range(len(c)-1,0,-1):
   x,y=c[k]
   c[k]=((u*x+2*v*y+c[k-1][0])%m,(v*x+u*y+c[k-1][1])%m)
  x,y=c[0];c[0]=((u*x+2*v*y+a)%m,(v*x+u*y+b)%m)
 assert c.pop()==(1,0) and all(a%q==b%q==0 for a,b in c)
 return [[a//q,b//q] for a,b in c[::-1]]
tables={}
for k,ls in pack.items():
 for x in ls:
  w=wt(*x['lift']);tables[(int(k),*x['j'])]=(w,x['lift'])
  print(k,x['j'],w[-1]);assert (w[-1]!=[0,0])==(abs(x['trace_square'])==2*q)
for j,k,l in [((212,0),-28,-51),((229,47),-44,-80)]:
 a,u=tables[k,*j];b,v=tables[l,*j];da,db=[(x-y)//q%q for x,y in zip(u,v)];d={i+1:[(x-y)%q for x,y in zip(ax,bx)] for i,(ax,bx) in enumerate(zip(a,b)) if ax!=bx};print(k,l,d);assert d=={1:[da,db],q:[-da%q,db]}
for s in ['13/log52_233','13/log51_243','13/log51_212','25/log8','25/log20']:
 x=get('3/packet'+s+'.json');b=tables[x['D'],*x['j']][0];print(s,'match',x['weights']==b,x['weights'][-1])
~~~

## 3. 不依赖低次数分母存在性的替代准则

令 \(M=K+C\)，\(C\) 是尖点和，\(D\) 是不交于中心 \(y\) 的有效非尖点极点上界，\(\eta\in H^0(M+D)\)。若有 \(r\ge1,\ \lambda\in H^0(rM),\ U\in H^0((r+1)M)\)，满足 \(\lambda(y)\ne0\) 且 \(\lambda\eta-U\) 在若干尖点（相应线丛局部框架）消失的总次数严格超过 \((r+1)\deg M+\deg D\)，则该差是零截面，给出 \(\eta(y)=U(y)/\lambda(y)\)。总次数按闭点剩余域次数加权。若要保证分母一定存在，只须 \(r\deg M-\deg D\ge 2g\)，Riemann–Roch 给 \(H^0(rM-D)\) 在 \(y\) 满射。低次数先试证书，高次数有保底，故分母存在性不会单独阻断算法。

73 级 \(C_{20}\) 的像次数为 36，\(g=193,\deg M=420\)。\(r=1\) 仅达 384，仍可用已有的 877 项实证等式。\(r=2\) 时可保证存在，检查 1297 项足够。固定项 \(F_{20}\) 次数 164，对应阈值为 1005 与 1425 项。前提是正确的极点及留数、源端尖点展开和 Cartier 修正。后者由 \(1-T_{293}\) 可逆及 [Jaswal §2 命题 2.6 与引理 2.8](https://arxiv.org/pdf/2611.25183v1#page=8) 的整分裂框架联系到特征零，对应的实际系数和核验见 [第三类微分记录](../serre73_wave3/third_audit/THIRD_73_zh.md)。这里不对高度的水平、竖直修正或所有输入系数做全链独立认证。

