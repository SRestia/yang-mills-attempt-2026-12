# 四维 SU(2) 的星更新与两道切缝

以下是可独立核查的格点强耦合推导。目标是实证[单环判据](单环条件信息判据.md)的纯度输入，兼测适用区间。没有证明弱耦合或连续极限。星更新思想已见 [Bhattacharjee 等预印本 §9](https://www.preprints.org/manuscript/202611.1282/v1)，那里使用商度量耦合给出 $\beta_W=9/25$。这里使用条件协方差矩阵、固定星的规范稳定子以及加权梯度。下文不需该预印本的数值或定理。未作优先权认定。

**命题。** 在各边为偶数且至少 6 的四维正周期环上，设
$$
 \mu(dU)=Z^{-1}\exp\{\textstyle\sum_p b_p\operatorname{Re}U_p\}\prod_e dU_e,
 \qquad 0\le b_p\le B=2/5.
$$
这里 $SU(2)=S^3$ 为单位四元数，$\operatorname{Re}U_p=\tfrac12\operatorname{Tr}U_p$，常数情形 $b_p=\beta_W$。规范不变可微函数满足第 6 节指数协方差界。均匀耦合下，每个所述空间三环上的规范物理转移满足
$$
 -\log(\lambda_1/\lambda_0)\ \ge\ 1/100.
$$
其中 $\lambda_0$ 为首值，$\lambda_1$ 为其余谱的上确界。在 $t=8192$ 时，$t\times(2t)^3$ 环上的单方向纯度缺陷小于 $1/50$。

## 1. 单旋子

单位 $S^3$ 上的密度 $\nu_h\propto e^{h\cdot x}$ 满足
$$
 \operatorname{Cov}_{\nu_h}(x)\le\tfrac14 I_4,\qquad
 \operatorname{Var}_{\nu_h}f\le \tfrac13\int|\nabla f|^2\,d\nu_h .                 \tag{1}
$$
为证第一式，取 $u=x_1,\ h=r e_1$，配分 $M(r)=\sum_{k\ge0}(r^2/4)^k/(k!(k+1)!)$，由球面矩展开可得。$M'(r)/(rM(r))$ 是 $1/(2(k+2))$ 按原级数权重的平均，随 $r$ 递减，故对数配分的切向和径向二阶导均不超过 $1/4$。

为证第二式，按其余球面 $S^2$ 的角动量 $\ell$ 分解，加权 Laplace 算子为
$$
 L_\ell=(1-u^2)\partial_{uu}+[r(1-u^2)-3u]\partial_u
 -\ell(\ell+1)/(1-u^2).
$$
径向非恒定本征函数取导数 $v$，满足本征方程
$$
 [- (1-u^2)\partial_{uu}-(r(1-u^2)-5u)\partial_u+3+kru]v=\lambda v
$$
且 $k=2$。$\ell=1$ 时把函数写为 $\sqrt{1-u^2}\,v$ 得同一方程且 $k=1$。算子在 $(1-u^2)^{3/2}e^{ru}du$ 下对称，正函数 $e^{-kru/5}$ 代入后相除为 $3+(k/5)(1-k/5)r^2(1-u^2)\ge3$。把测试函数写成此正函数乘商，分部积分后余下导数平方非负。端点项由权的消失及球面光滑本征函数的正规径向展开消失。$\ell\ge2$ 的原二次型不小于 $\ell=1$，故 (1) 成立。

## 2. 条件更新的微分估计

对若干不交变量块 $v$，记 $P_v$ 为给定其余变量后的条件平均，$H=\sum_v(I-P_v)$，$S$ 为 Gibbs 指数。记 $\nabla_w$ 为 $w$ 内各单位球面的梯度，外积向量或固定左乘微分标架均可。$w\ne v$ 时
$$
 \nabla_wP_v f=P_v\nabla_w f+\operatorname{Cov}_v(f,\nabla_w S).
$$
令 $f_s=e^{-sH}f$。若权 $a_w>0$，记 $D(f)^2=\sum_w a_w^2\|\nabla_w f\|_2^2$，则
$$
 -\tfrac12\partial_s D(f_s)^2
 =D(f_s)^2+\sum_w a_w^2\sum_{v\ne w}\|(1-P_v)\nabla_w f_s\|_2^2
 -\sum_w a_w^2\langle\nabla_w f_s,\sum_{v\ne w}\operatorname{Cov}_v(f_s,\nabla_w S)\rangle .       \tag{2}
$$
有限乘积上的条件算子保 $C^1$ 且在此范数有界，故可直接对半群级数微分。若由此得 $D(f_s)\le e^{-\gamma s}D(f)$，则 $H$ 在该闭不变子空间的常数补有谱隙 $\ge\gamma$。确实固定有限图上 $\mu$ 和 Haar 积的密度比上下有界，故某个图依赖的 Poincaré 常数有限，$L^2$ 距平均以同一指数收敛，对稠密可微类用谱定理即可。规范不变光滑类的稠密性亦可通过对光滑逼近作规范平均得到。

若图上各点为一个旋子，边作用 $b_{ij}\langle x_i,R_{ij}x_j\rangle$，$R_{ij}$ 正交，$|b_{ij}|\le B$，另有任意线性外场，取单点更新。由 (1) 及 Cauchy，每个邻点传入的条件协方差的 $L^2$ 范数不超过
$B\|\nabla_j f\|_2/\sqrt{12}$。故 (2) 用常权、舍中间正项，得谱隙 $\ge1-B\rho/\sqrt{12}$，$\rho$ 为邻接矩阵谱半径。若正，则
$$
 \operatorname{Var} f\le
 (1-B\rho/\sqrt{12})^{-1}\sum_i\mathbb E\operatorname{Var}_i f.             \tag{3}
$$

## 3. 一颗星的两项常数

对偶点 $v$（坐标和偶），所有出向八边 $x_s$ 为一颗星，$s\in\{\pm e_1,\ldots,\pm e_4\}$。它们划分所有无向边。面在 $v$ 取两条正交方向 $s,t$，第二个偶点为 $w=v+s+t$。其作用为 $b_p\langle A_{v,p}, A_{w,p}\rangle$，其中 $A_{v,p}=x_s^{-1}x_t$，$A_{w,p}$ 亦取沿同一对奇点、同一方向的二步路。次序反转只对两因子同时作四元数共轭。故条件于星外，星上作用是 $K_{2,2,2,2}$ 图的 24 项，均形如 $b_e\langle x_i,R_e x_j\rangle$，且对共同左乘不变。

**星内 Poincaré。** 给定一个锚旋子后，余 7 点的图为六点度 5、一点度 6，邻接首值为 $2+\sqrt{10}$（按这两类取正常数向量）。若 $f$ 对星共同左乘不变，其给定锚后的条件均值恒定。对各锚用 (3)、(1) 后平均，得
$$
 \operatorname{Var}_v f\le L\,P_v|\nabla_v f|^2,\qquad
 L=\frac{7/8}{3-(\sqrt3/2)(2+\sqrt{10})B}<0.723 .                          \tag{4}
$$

**星的相对路协方差。** 对所有外部场和各 $0\le b_e\le B$，有
$$
 \sum_{p\ni v}|\operatorname{Cov}_v(f,A_{v,p})|^2\le C\operatorname{Var}_v f,
 \qquad C=1.71 .                                                          \tag{5}
$$
下节证明此有限维估计。它同时控制各面，避免在输出侧再损失一个 24。

## 4. 二阶矩的有限验证

记 $d=4$，$\mathbb E_0$ 为八个独立均匀旋子，$T_e=x_i\cdot x_j$，$S_0=\sum_e b_e T_e$。令
$$
 N_{ef}(b)=\mathbb E_0 T_e T_f \, e^{S_0}.
$$
为证 (5)，只须对 $\sum_e c_e\cdot A_e$ 的条件方差作上界。先舍均值平方。非零 $c_e$ 对应的标量为 $|c_e| x_i\cdot R'_e x_j$，$R'_e$ 正交。实作用每项也有此形式。按面展开指数，用球面矩
$$
 \mathbb E_0 x_{i_1}\cdots x_{i_{2m}}
 =\frac{\sum_{\rm 配对}\prod\delta_{i_a i_b}}{d(d+2)\cdots(d+2m-2)}
$$
在每个顶点配对，奇数消失。每个闭圈给正交积的迹，绝对值至多 $d$，全取恒等时达 $d$。故二阶矩分子至多 $\sum_{ef}|c_e||c_f|N_{ef}(b)$。展开绝对可积。

分母对真作用 $S$ 用 $e^S\ge1+S+S^2/2+S^3/6$。二次仅同边，三次仅三角形，其积分绝对值至多 $1/16$。每边在四个三角形内，各三角乘积至多 $B$ 乘三边平方均值。故
$$
 \mathbb E_0 e^S\ge D(b)=1+(1/8-B/12)\textstyle\sum_e b_e^2.
$$

为同时处理切缝处的较小 $b_e$，断言 $N_{ef}/D$ 随每一 $b_j$ 递增。先证 $\partial_{b_j}^2 N_{ef}\ge N_{ef}/d$。对每个单项式的配对加两根有标记的 $j$ 边，设原两端度为 $m,n$。在每个端点，新半边可自配，或拆一个旧对、按两种顺序插入，故分别有 $1+m,1+n$ 种，删除新半边并还原旧对是唯一的。两端自配多一圈；一端插入不改圈数；两端插入至多少一圈（两段旧路重新相接）。于是新贡献与原贡献比至少
$$
 \frac{d+m+n+mn/d}{(d+m)(d+n)}=1/d .
$$
一阶导在零处非负，故与 $\cosh(b_j/2)$ 比 Wronskian 得 $\partial_{b_j}\log N_{ef}\ge \tfrac12\tanh(b_j/2)$，零值处由连续性处理。此下界至少为 $2(1/8-B/12)b_j$，用 $\tanh z\ge z-z^3/3$ 即得。它控制 $\partial_{b_j}\log D$，断言成立。

现在全置 $b_e=B$，非负对称矩阵 $N$ 的行和因图边传递相同，等于 $M_*''(B)/24$，其中 $M_*(b)=\mathbb E_0 \exp(b\sum T_e)$。有理数检验证明
$$
 M_*''(2/5)/24<2.31,\qquad
 2.31/(1+3B^2-2B^3)<1.71 .
$$
故任意线性投影的方差受 $C\sum_e|c_e|^2$ 控制，由 Cauchy 及对偶得 (5)。

检验算法见 [star_cert.py](star_cert.py)。为方便独立复算，把四对不相连的旋子之和记为 $y_i$，则 $\sum T_e=(|\sum y_i|^2-\sum |y_i|^2)/2$。引入四维标准正态 $z$，$u=|z|^2/2$。$\mathbb E u^j=(j+1)!$，$\mathbb E|y_i|^{2n}=\operatorname{Cat}_{n+1}$，后式来自 $|y_i|^2=2+2x\cdot x'$ 及半圆密度积分。于是
$$
 M_*(b)=\mathbb E_u\left\{\left[\sum_{n\ge0}\frac{b^n}{2^n}
 \operatorname{Cat}_{n+1}\sum_{j=0}^n
 \frac{(-1)^{n-j}u^j}{j!(j+1)!(n-j)!}\right]^4\right\},
$$
这里明确指**先取括号的四次幂，再对 $u$ 积分**，即四份独立 $y_i$ 共用同一个 $z$，展开 $\mathbb E_y e^{\sqrt b z\cdot y-b|y|^2/2}$。逐阶只需有限多项。取至 48 阶，$M_*''/24$ 的余项由 $|\sum T_e|\le24$ 控制为
$24(24B)^{47}/(47!(1-24B/48))<2\cdot10^{-12}$。部分和约为 $2.30425545744$，不等式使用有理数核验。

## 5. 固定本星的规范旋转

令 $w$ 为任意偶点，本星出边为 $x_s$。固定本星以及远处所有变量，仅保留八个奇邻点 $w+s$ 各自向外的七条边，共 56 条，记集为 $R_w$。用群左乘微分 $f(\ldots,\exp(uX)x_s,\ldots)$ 定义 $\nabla_w f$ 的分量。对规范不变 $f$，
$$
 \mathbb E(\nabla_w f\mid R_w^c)=0 .                                       \tag{6}
$$
确实，在 $w$ 作 $g$、在 $w+s$ 作 $x_s^{-1}g x_s$、其余点不动的规范变换固定全部条件变量。条件分布不变，梯度各分量组按 $\operatorname{Ad}_g$ 变换。这里先对任意固定规范变换微分，再在给定配置上选稳定子。伴随表示无不变向量，故 (6)。

条件模型的每个面若碰 $R_w$，恰含两条保留边。取保留边 $w+s\to w+s+t$，$t\ne-s$，同奇点的另一方向为 $q\perp t$。若 $q\ne-s$，两保留边均在同奇点，另一奇点 $w+s+t+q$ 不是 $w$ 的邻点。若 $q=-s$，两个保留边均在偶点 $w+s+t$，另两边属本星。因此这是度 6 的双线性旋子模型，无需约束外部矩阵。按保留边另一端的偶点 $v$ 划分，有 8 个单点块（轴向 $w+2s$），24 个双点块（$s\perp t$）。每个双点块内恰一条相互作用。令 $P'_v$ 更新这些小块，外部度 $d_v$ 依次为 6、5。

在条件模型上 $H'=\sum_v(1-P'_v)$ 的谱隙至少
$$
 \gamma=1-6B/\sqrt{12}=1-\sqrt3 B .
$$
证明如下。置 $c=B/\sqrt{12}$，单点块 $\epsilon_v=0$，双点块 $\epsilon_v=c$。给定块外，用 (3) 及 (1) 得小块的梯度 Poincaré 常数 $\le1/[3(1-\epsilon_v)]$，全部块内旋子坐标的协方差矩阵范数 $\le1/[4(1-\epsilon_v)]$，后者对每个线性组合用 (3)。故
$$
 \sum_{j\in v}|\operatorname{Cov}'_v(f,x_j)|^2
 \le [12(1-\epsilon_v)^2]^{-1}P'_v|\nabla_v f|^2.
$$
用 (2)，取 $a_v^2=1/d_v$。传入每个旋子的协方差和至多含 $d_v$ 项，均为邻块相应旋子协方差经正交变换、切向投影再乘面强度。平方和用 Cauchy 的 $d_v$ 因子被权抵消，输出每个源旋子计 $d_v$ 次。因此加权向量范数的放大率至多 $c\max_v d_v/(1-\epsilon_v)\le6c$，这里 $5/(1-c)\le6$。由 (2) 得谱隙。

现在 $P_v$ 是整星更新。对任一函数整星条件方差的平均不小于对应小块条件方差的平均，因后者固定更多变量。对梯度分量用 (6) 及条件谱隙并积分得
$$
 \sum_{v\ne w}\|(1-P_v)\nabla_w f\|_2^2\ge\gamma\|\nabla_w f\|_2^2.          \tag{7}
$$

## 6. 全图收缩与空间协方差

对偶点星作整星更新。它们与规范变换对易，故半群保持规范不变。偶点图以同面的两个偶点相邻，取 $a_w=e^{\alpha\,d(w,S_f)}$，$\alpha=1/50$，$S_f$ 为 $f$ 的支撑星集，$d$ 为图距。传入星 $w$ 的协方差和为
$$
 \sum_{p\ni w} b_p (\nabla_w A_{w,p})^* \operatorname{Cov}_{v(p)}(f,A_{v(p),p}),
$$
其中 $v(p)$ 为面的另一偶点。相对路的微分映射 $X=(X_s)\mapsto(dA_{w,p}X)_p$ 满足
$$
 \sum_{p\ni w}|dA_{w,p} X|^2=\sum_{s\perp t,\ {\rm 无序}}|X_s-X_t|^2
 \le 8\sum_s|X_s|^2
$$
（补全成八点完全图即可），左乘标架下 $d(x_s^{-1}x_t)=x_s^{-1}(X_t-X_s)x_t$。所以 (4)、(5) 给传入向量加权 $L^2$ 范数 $\le e^\alpha B\sqrt{8CL}\,D(f)$。代入 (2)、(7)，
$$
 D(f_s)\le e^{-\lambda s}D(f),\quad
 \lambda=2-\sqrt3 B-e^\alpha B\sqrt{8CL}>1/50 .
$$
数值上 $B\sqrt{8CL}<1.26$，$e^\alpha<1.021$。对另一规范不变 $g$，由半群积分、(4) 和 Cauchy 得
$$
 |\operatorname{Cov}(f,g)|
 \le\int_0^\infty\sum_v |\mathbb E[(1-P_v)f_s(1-P_v)g]|\,ds
 \le\frac{L}{\lambda}e^{-\alpha d(S_f,S_g)}
 \|\nabla f\|_2\|\nabla g\|_2 .
$$
面实部梯度范数至多 2，故两面协方差至多 $145e^{-\alpha d}$。以上均对不等强度成立。

## 7. 两缝变分及转移隙

取偶时间长 $n\ge6$ 与固定空间三环，空间格点数为 $V$。在时层 $0\to1$ 及 $n/2\to n/2+1$ 将全部跨层面的强度分别乘 $u,v\in[0,1]$，在时间长 $2n$ 时每隔 $n$ 重复。令
$$
 F(u,v)=2\log Z_n(u,v)-\log Z_{2n}(u,v).
$$
任一参数为零，切断后的两个几何完全因子化为相同柱段的积，切缝时间边只积 Haar，故 $F(u,0)=F(0,v)=0$。混合导数为两组面协方差的线性组合。每道缝有 $3V$ 个面，$2n$ 上各有 $6V$ 个，异组距至少 $n/2-1$。故
$$
 0\le F(1,1)\le54V^2 B^2\,145\,e^{-(n/2-1)/50}.
$$
取 $n=8192,\ V=(2n)^3$ 即得单方向种子。另固定 $V$ 送 $n$ 偶数趋于无穷。以 $\rho=T^n/Z_n$ 记，$\operatorname{Tr}\rho^2\le\|\rho\|$，故
$F(1,1)\ge\log(1+(\lambda_1/\lambda_0)^n)$，得到所称格点转移隙。

**限制。** 推导只控制 $SU(2)$ 且 $0\le\beta_W\le0.4$，未证明沿 $\beta_W\to\infty$ 物理尺度的所需界。尤其不能把固定裸耦合的格点质量下界直接解释为连续质量下界。
