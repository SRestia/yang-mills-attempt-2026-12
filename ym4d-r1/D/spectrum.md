# 弱耦合长环的中性谱计数与所有电通量标签

**状态。** 本文依赖 [精确常数候选](toron.md)，其统一性未独立核验。各推论均为候选，不能用于声称已证明物理谱隙。

本节续 [toron.md](toron.md)。目的是用真实谱校验双副本扇区及中心标签。下界方向仍未达到 Clay 所要求的物理单位正隙。

## 1　结论

取空间 $N^3$、时间 $n$，$3\le N\le n$。$\lambda_j$ 为原始 Wilson 正传递矩阵本征值，$E_j=\log(\lambda_0/\lambda_j)$ 以微观格为长度单位，中心电通量 $\chi\in\widehat{Z(G)^3}$ 为三个空间截面中心变换的特征标。设
$$
 s=\tfrac{3d}2,\quad q=\beta (N/n)^3,\qquad
 \mathcal K(q)=
 \begin{cases}\mathcal M_{\mathfrak g}(\infty),&d>3,\\ c_*\log(q)/4,&d=3.\end{cases}
$$
记号和常数沿用 [toron.md §1](toron.md)，特别 $C_G=|Z(G)|^4 c_0(2\pi)^{-3d/2}$。

**命题。** 存在 $\delta>0$，使 $N\le n\le\beta^\delta$、$n/N\to\infty$ 时，每个固定 $x>0$ 和每个中心标签均有
$$
 \#\{j:\ E_j\le x/n,\ j\ \text{在}\ \chi\ \text{中}\}
 \ \sim\
 \frac{C_G}{|Z(G)|^3}\ q^{d/2}\mathcal K(q)\,\frac{x^s}{\Gamma(1+s)} .
 \tag{1}
$$
不随群或表示以外数据猜定数值指数 $\delta$。特别地，中性子空间的第一个非真空能量满足 $nE_1^{\rm neut}=o(1)$。有中心群中所有电通量的底也按此尺度趋于零。无中心群时公式直接覆盖整个物理空间。这里 $n$ 远短于物理时间所需的 $a_{\rm latt}^{-1}$，故这和物理正隙相容。

## 2　扭曲行列式的长环一致性

在 [weakboxes.md §2](weakboxes.md) 的标量记号下，设 $N_1=n,N_2=N_3=N_4=N$，$Q=n\sqrt{\lambda_{0,\theta}}\asymp(\theta_1^2+(n/N)^2\sum_{i>1}\theta_i^2)^{1/2}$。有
$$
 \log(D_\theta/D_0)\ge cQ-\log(1+Q^2)-C,\qquad
 \log(D_\theta/D_0)=o(1)\quad (Q\to0),
 \tag{2}
$$
第二式一致于这些盒。前一式还适用于其余三边不相等的情形，只须取 $n$ 为最大边。

证明用 $H_\theta(u)$ 表全热迹，在
$$
 \log(D_\theta/D_0)=
 \int_0^\infty[H_0(u)-H_\theta(u)+e^{-u\lambda_{0,\theta}}-1]\,du/u
$$
中，$H_0-H_\theta\ge0$ 由绕数可见。$u\ge n^2$ 的总贡献绝对有界，因两边去零标号后的谱均有 $c|m|^2/n^2$ 的下界。$u\le n^2$ 的后两项贡献 $\ge-\log(1+Q^2)-C$。若 $Q$ 大，取 $u\in[A/\lambda_{0,\theta},2A/\lambda_{0,\theta}]$，$A$ 充分大的固定数。此段在 $[0,n^2]$，且
$$
 H_\theta(u)\le C e^{-u\lambda_{0,\theta}/2}\prod_i(1+N_i/\sqrt u)
 \le H_0(u)/2,\qquad H_0(u)\ge c n/\sqrt u .
$$
均由一维频率和或乘积直接得到。该段贡献至少 $cQ$，证得下界。

下面设 $Q\le1$。$u\ge n^2$ 段因逐项相位偏差
$|n^2\lambda_{m,\theta}-n^2\lambda_{m,0}|\le C(Q\sqrt{n^2\lambda_{m,0}}+Q^2)$，
对非零 $m$ 用高频热迹支配，积分为 $O(Q)$。低段的后两项给 $O(Q^2)$。在绕数公式中写 $y_i=k_i N_i$，则 $1-\cos(k\cdot\theta)\le C Q^2 |y|^2/n^2$。当 $u\le N^2$，用前稿八阶矩给 $p_u(y)\le C(u+u^2)|y|^{-8}$，$y\ne0$，于是
$$
 \int_0^{N^2}(H_0-H_\theta)\,du/u
 \le C Q^2 V n^{-2} N^{-6}(N^2+N^4)\le C Q^2.
$$
当 $N^2\le u\le n^2$，一维热核在空间绕点 $kN$ 上的总质量与二阶矩分别至多 $C/N, C u/N$，在时间绕点 $kn$ 上分别至多 $C/\sqrt u,C\sqrt u$。由一维半时卷积同样可得 $p^{(1)}_u(z)\le C u^{-1/2}(1+|z|/\sqrt u)^{-8}$，求和即见。故中段的热迹差至多 $C Q^2\sqrt u/n$，积分亦为 $O(Q^2)$。这就证明了 (2)。

## 3　改算长环配分函数

对所有 $3\le N\le n\le\beta^{\delta_0}$，其中 $\delta_0>0$ 充分小，[toron.md](toron.md) 的 (A) 仍成立，只需把 $K(\beta)$ 改成 $\mathcal K(q)$。下面逐项说明修订，避免默认使用有界长宽比。

1. 前稿 §§2–4 的高频、树规、局部切片和根圈抽取只需 $V\le n^4$，最小高频 $\ge c/n^2$，各几何映射成本为 $n$ 的固定幂。根圈抽取指数可用 $c\beta/n^6$。$D_\theta\asymp D_0$ 改为由 (2) 给 $D_\theta\ge cD_0$，已足够在 (3.1) 作上界。前稿中根梯度余子式的特征值交错如需换回 $O(1)$ 的低频，每个所损至多 $C n^2$，只有固定个数，允许并入 $n^C$。坏面指数小项仍可略去，因 $|\log D_0|\le C V(1+\log n)$。全体 $n^C$ 损失均可最后缩小 $\delta_0$ 吸收。法管半径、二阶导数和逆微分估计均只需上述幂次界，特别正则最小奇异值 $\ge c r(\alpha)/n$。商体积和角向投影乘积 $V$ 都不变。
2. 中央片在低频变量 $X=(\beta V)^{1/4}A$ 上，精确截面应按 $\sum N_i^2 |X_i|^2\le c^2 (\beta V)^{1/2}u^2$ 作内、外夹持，$u=\beta^{-a}$，两个 $c$ 是适当固定常数。它含有半径 $c u q^{1/4}$ 的球，且包含在 $|X_1|\le C u q^{1/4}$ 内。前者发散，故 $d>3$ 的结果不变。$d=3$ 时，后者在该球外只多 $O(1)$ 的矩阵积分。确实矩阵能量关于四个腿的 $O(4)$ 混合不变，在半径 $R$ 上将第一腿随机旋转后，满足 $|X_1|\le v$ 的概率至多 $C v/R$。这是因为 $X:\mathbb R^4\to\mathfrak g$ 的最大奇异值至少为 $R/2$，均匀单位向量在该奇异方向上的坐标有界密度。前稿 (2.3) 给每个二倍壳质量有界，求和即可。所以中央片系数变成
$$
 c_*\big(\tfrac14\log q-a\log\beta\big)+O(1).
$$
这里说的是误差 $1+o(1)$ 外的矩阵积分系数。
3. $d=3$ 正则角积分沿用前稿 (5.2)。对每个扭曲基本角域，以中央点为原点，把角位移写成 $s_i=(N_i/n)p_i$。有 $Q\asymp|p|$，$d^4 s=V n^{-4}d^4p$，$\lambda_{0,\theta}\asymp |p|^2/n^2$。按 (2) 大 $p$ 尾乘径向 $dp/|p|$ 后可积，一致于长宽比。小 $p$ 时 $\lambda_{0,\theta}\sim b^2 |p|^2/n^2$ 且 $D_\theta/D_0=1+o(1)$ 均一致。径向下限为常数倍的
$$
 u/\left(\omega_1^2+(N/n)^2\sum_{i>1}\omega_i^2\right)^{1/2},\qquad \omega\in S^3.
$$
与球下限 $u$ 相比的对数积分之差为 $O(1)$，因为 $|\log|\omega_1||$ 在球面可积。故正则部分仍给 $c_* a\log\beta(1+o(1))$，两个截断对数再度消去。

这证明所述长环公式。

## 4　中心缝的非平凡标签

取 $z=(z_2,z_3,z_4)\in Z(G)^3$，$Z_z$ 为在时间传递迹插入相应中心酉算子。它可直接写成 Wilson 积分，只在时间末层与三个空间绕边相交的面上乘相应中心元或其逆元。依取向约定这些元定义反对称的中心矩阵 $z_{ij}$，空间对为单位元，以下估计与逆元选择无关。若 $z\ne1$，则
$$
 0< Z_z/Z= O(\beta^{-\zeta})                              \tag{3}
$$
其中 $\zeta>0$，允许再缩小 $\delta_0$。

证明把根圈交换子 $[h_i,h_j]$ 换成 $[h_i,h_j]z_{ij}^{-1}$。树规排序时每条单边对应的比较路径最多含一次绕步，交换过程中没有同时跨两向绕缝的面，因而标准边仍是普通非绕边或单一 $h_i$。只有整圈交换时才多一个 $z_{ij}$。若修订的零集为空，紧性使小面区域为空。否则用同一 Łojasiewicz 距离定理到投影对易元组。背景的绕边取 $H_i$，交叉绕面由 $z_{ij}$ 抵消，伴随作用相互对易。高频扭曲 Fourier 计算、固定根圈 Jacobian 和 (3.1) 逐字沿用修订后的面曲率。

群切片 (2.2) 中，因 $z_{ij}$ 中心，四个 $\operatorname{Ad}H_i$ 仍对易，六个投影交换子的线性化仍为外积；在公共不变代数方向上仍只剩通常 Lie 括号。每片的 $h<d$，否则四个 $H_i$ 全为中心，与 $z\ne1$ 不合。若 $d=3$ 还必有 $h=0$，因为公共不动向量会使全部元落在同一环面内。这就保证 (2.1) 的严格指数。因此根圈积分上界 $Ct^{-d-\eta}$ 一致于有限片，代 $t=c\beta/n^6$ 即得 (3)。

于是中心变化的傅里叶投影全为
$$
 Z_\chi(n)=\frac{Z(n)}{|Z(G)|^3}(1+o(1)).
 \tag{4}
$$
这说明此处实际发生的是中心各扇区的相对热权趋同。它没有提供胶球正质量下界。

## 5　真空能和能级计数

令空间格点频率 $k_i=2\pi m_i/N$，定义
$$
 2\cosh\gamma(k)=2+\sum_{i=2}^4 4\sin^2(k_i/2).
$$
逐频率作时间积，分离空间零频，得
$$
 D_0=n^2\prod_{k\ne0}e^{n\gamma(k)}(1-e^{-n\gamma(k)})^2.
$$
$\sum_{k\ne0}|\log(1-e^{-n\gamma(k)})|\le C e^{-cn/N}$，按居中整数壳计数即可。故沿 $n/N\to\infty$，
$$
 Z(n)= e^{n A_{\beta,N}} C_G q^{d/2}\mathcal K(q)(1+o(1)),\quad
 A_{\beta,N}= N^3\!\left(3\log c_0+\tfrac{3d}2\log(2\pi/\beta)\right)
                   -d\sum_{k\ne0}\gamma(k).
 \tag{5}
$$
先取 $\delta<\delta_0/4$，以 $m=\lfloor\beta^{\delta_0/2}\rfloor$、$2m$ 的热迹夹住
$$
 \frac{F(2m)-F(m)}m\le\log\lambda_0\le\frac{F(m)}m.
$$
式 (5) 给 $\log\lambda_0=A_{\beta,N}+O(\log\beta/m)$，故 $n(\log\lambda_0-A_{\beta,N})=o(1)$。这一步避免把线性项与实际真空能混同。

记 $R=C_G q^{d/2}\mathcal K(q)/|Z(G)|^3$，在固定标签上置 $\nu=R^{-1}\sum_j\delta_{n E_j}$。对每个固定整数 $k\ge1$，将 (4)、(5) 用于 $kn$，得
$$
 \int e^{-ky}\,d\nu(y)\longrightarrow k^{-s}.
$$
把有限测度 $e^{-y}d\nu$ 推到 $v=e^{-y}\in[0,1]$ 上，多项式矩收敛，且极限矩由 $e^{-y} y^{s-1}dy/\Gamma(s)$ 的推前实现。由多项式逼近得弱收敛，目标在 $v=e^{-x}$ 与 $v=1$ 均无原子。在 $[e^{-x},1]$ 乘回 $1/v$ 即得 (1)。因 $R\to\infty$，去掉真空也不影响结果。初始的真空是中性，由全正核首本征向量唯一可见。

**核查边界。** 这个结果只给 $E\asymp1/n$ 级别的积分谱计数。有限体积极小能级、连续极限低能谱和严格正的物理质量均未由此算出。尤其不可把 $nE_1^{\rm neut}=o(1)$ 与 $E_1/a_{\rm latt}\to0$ 等同。
