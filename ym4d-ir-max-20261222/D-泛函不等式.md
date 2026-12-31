# D　Wilson 随机量子化的传播界与远期应力探针

2026-12-22，研究稿。记号和证明限于本稿。没有证明四维杨–米尔斯质量隙。

## 1　结论

在 Wilson 周期格上取全链 Langevin 算子 $H_a=(\beta a^2)^{-1}d_\mu^*d$，作用量与群度量的归一见下。本文给出三个结论。

1. 对沿欧氏时间分离 $R>0$ 的两组链观测 $F_a,G_a$，二者 $L^2(\mu)$ 范数不超过 1，证明
   $$
   \left|\langle F_a,(1-e^{-tH_a})G_a\rangle\right|
      \le (1+\eta^{-1})\exp\{-R^2/(6(1+\eta)t)+o(1)\}.
   \tag{1}
   $$
   这里 $t>0$ 是固定的朗之万时间，$\eta>0$ 任意，$a\to0$。不需要观测梯度上界。§3 给出精确的有限格版本。对沿实际弱耦合细化列、上确界按 $1/a$ 至多多项式增长的同类观测，§4–5 把分母的 6 改进到 4。证明利用带符号的面 Hessian 和大场簇的局部处理。
2. 另有允许同点方差按 $1/a$ 任意固定幂发散的波传播估计。若 $(\|dF_a\|+\|dG_a\|)/(\sqrt\beta a)$ 至多多项式增长，则对任意 $T<R/\sqrt{3/2}$，
   $$
       \sup_{|u|\le T}|\langle F_a,(1-\cos(u\sqrt{H_a}))G_a\rangle|=o(1).
   \tag{2}
   $$
   这是对实际格点应力插入可直接使用的界。§7.1 进一步证明，满足弱耦合参数和上确界条件 (12) 时，只要作正的谱平均，允许同点方差发散也可取速度 1。附录给任意低能一形式上的严格 Hessian 估计。
3. 设 $O$ 是标定的无迹空间应力差，$C_a(u)$ 是其同轴二点。取固定 $r>T>0$。在周期 $L=2n$ 的环上，把 $-s$ 处的 $O$ 投到时刻 0 和 $n+r$ 两个切面的空间链，所得条件期望记为 $q_{a,s,r}$。令
   $$
      J_{s,r,T}=\liminf_{j\to\infty}\liminf_{a\to0}
       \frac{\|\operatorname{sinc}(\tfrac12 T\sqrt{H_a})q_{a,s,r}\|^2}{C_a(2s)}.
   \tag{3}
   $$
   体积沿同一见证 $L_j$ 取极限。若 $\liminf_{s\to\infty}J_{s,r,T}\le 1-\delta$，$0<\delta<1$，则
   $$
          \Delta_{\rm phys}\ge-\frac{\log(1-\delta)}{2r}.
   \tag{4}
   $$
   这允许别的扇区任意慢。分母是对径两面预测的方差，分子先在一段较短的区间求条件期望，再作固定带宽的谱平均。**尚未证明这项严格收缩。**

§9 单列投影的方差增加，给出一次朗之万更新的充分估计。不能把两对平移后的对径切面当成互不交错的切面。应力到全谱使用 [R1 的能量密度定理](../ym4d-r1/能量密度与全谱.md) 和 [固定模板](../ym4d-r1/E/固定模板.md) 中明列的相对论与上游输入。

借用 R1 A3–A5 的粗层估计，§10 还证明只要一个固定对径探针在某个固定朗之万低谱窗中的权重趋零就有物理隙。§11 把方差增加压到同一 Wilson 盒中整片互信息的二阶差分。若对径附近互信息增量趋零，无物理隙将迫使远期对径探针的朗之万谱向零集中。§11.1 给出同一盒转移谱上另一条充分条件，所需的是固定时间偏移内热迹对数的弯曲程度。§12 对单张空间片给出转移能量差与朗之万频率的联合谱约束，容许谱质量逃向无穷。

## 2　算子和面上的二次型

取紧连通矩阵群 $G$，以忠实酉表示书写。置 $\mathrm{tr}=\mathrm{Tr}/\dim R_G$，矩阵实内积为 $\operatorname{Re}\mathrm{tr}(A^*B)$，李代数和群取由此诱导的双不变度量。四维周期格每轴格数为 4 的倍数。正向链集记为 $\mathcal L$，每个无向基本面只数一次。
$$
 S=\beta\sum_p(1-\operatorname{Re}\mathrm{tr}\,U_p),\quad
 d\mu=Z^{-1}e^{-S}dU,\quad dU=\text{乘积概率 Haar}.
$$
以 $t_e$ 表示链中点的物理时间。先固定物理周期 $L$，然后可取 $L\to\infty$。下文所有 $L^2$ 内积均含 $\mu$ 积分。令
$$
 H_1=d d_\mu^*+d_\mu^*d=\nabla_\mu^*\nabla+\mathrm{Ric}+\nabla^2 S,
 \qquad \mathfrak h(\omega)=\langle\omega,H_1\omega\rangle/(\beta a^2)
$$
为加权 Hodge 算子在一形式上的作用及其缩放二次型。这里 $H_1$ 没有缩放。公式由普通 Weitzenböck 公式加上 $d_\mu^*=d^*+\iota_{\nabla S}$ 得到，额外的 Lie 导数等于 $\nabla_{\nabla S}+\nabla^2S$。故 $H_1\ge0$，并且 $H_1 d=d(d_\mu^*d)$。光滑函数上计算即可，有限格紧流形的热半群给出所需的闭包。由于乘积几何，一形式按链分组时，只有
$K_{ef}=(\nabla^2 S)_{ef}$，$e\ne f$，在不同链间传递。

在面 $p$ 上按回路顺序编号 $1,2,3,4$。给定四个链变分 $\omega_i$（以度量把一形式视为向量），对反向链计入取逆微分，并以前缀积将左变分搬到回路根，得 $A_i\in\mathfrak g$，$|A_i|=|\omega_i|$。测地变分的回路积就是
$\exp(hA_1)\cdots\exp(hA_4)Q$，其中 $Q=U_p$。因此
$$
 \beta^{-1}\langle \omega_i,K^{p}_{ij}\omega_j\rangle
    =\langle A_i,A_jQ\rangle,\quad i<j .
 \tag{5}
$$
对角项用 $i=j$ 同式。特别 $\|K^{p}_{ij}\|\le\beta$。

时空面取 1、3 为空间链，2、4 为时间链。以 $d_{ij}=|t_i-t_j|/a$ 表示面内时间差，跨周期按短距离取值。于是 $d_{13}=1$，四个混合对为 $1/2$，$d_{24}=0$。按每链累加邻链的 $d_{ij}^2$ 恰为 3（空间链 $2+4/4$，时间链 $12/4$）。空间面上时间差全为零。

更精确地，当 $\|Q-I\|_{\rm op}\le \epsilon$ 时
$$
 -2\sum_{i<j}d_{ij}^2\langle A_i,A_jQ\rangle
 \le (2+C\epsilon)\left(\frac{|A_1|^2+|A_3|^2}{2}
                          +\frac{|A_2|^2+|A_4|^2}{6}\right).
 \tag{6}
$$
先取 $Q=I$，记 $x_\pm=(A_1\pm A_3)/\sqrt 2$，$y_\pm=(A_2\pm A_4)/\sqrt2$。左边是
$|x_-|^2-|x_+|^2-\langle x_+,y_+\rangle$，用平方配方即得。扰动由 Cauchy 控制。右边括号在所有时空面求和恰为全链模平方。此处保留混合项的符号很重要。

## 3　无梯度前因子的热传播估计

记 $P_t=e^{-tH_a}$，$\omega(u)=dP_u F/(\sqrt\beta a)$。则
$$
 \partial_u\omega=-H_1\omega/(\beta a^2),\qquad
 \int_0^\infty Y(u)du\le \|F\|^2/2,\qquad Y(u)=\|\omega(u)\|^2 .
 \tag{7}
$$
对按链的实权 $v_e(U)$ 令 $J(u)=\|v\omega(u)\|^2$。展开 $\langle v^2\omega,H_1\omega\rangle$ 并对称化非对角项，得
$$
 \begin{split}
 J'={}&-2\mathfrak h(v\omega)
  +\frac2{\beta a^2}\sum_e\mathbb E |\nabla v_e|^2|\omega_e|^2\\
 &-\frac1{\beta a^2}\sum_{e\ne f}
    \mathbb E (v_e-v_f)^2\langle\omega_e,K_{ef}\omega_f\rangle .
 \end{split}
 \tag{8}
$$
乘积联络保各链子丛，故第一行来自普通的分部积分。取 $w_e=\exp(\alpha h_e)$，$v_e=w_e-1$，$\alpha>0$。令 $h=0$ 在 $F$ 读取的链上，则 $J(0)=0$，即使 $\|dF\|$ 很大也成立。先对光滑 $F$ 做，下述仅依赖 $L^2,L^\infty$ 范数的界可由在原支撑上光滑逼近传到有界可测函数。

先取 $h$ 为中点时间到 $F$ 所在时间集合的距离，截断到两支撑时间间距 $R$。由
$(w_e-w_f)^2=2 w_e w_f(\cosh(\alpha(h_e-h_f))-1)$
及行和界，
$$
 J'\le B_a\|w\omega\|^2,\quad
 B_a=\frac2{a^2}\max\{2(\cosh \alpha a-1)+4(\cosh(\alpha a/2)-1),\
                         12(\cosh(\alpha a/2)-1)\}\to3\alpha^2 .
 \tag{9}
$$
第二项的 $K$ 对每个共同面分别计。对 $W=\|w\omega\|^2$，任意 $\eta>0$ 有 $W\le(1+\eta)J+(1+\eta^{-1})Y$。故由 (7) 及积分 Gronwall，
$$
 \int_0^u W(z)\,dz
 \le \tfrac12(1+\eta^{-1})\|F\|^2\exp((1+\eta)B_a u).
 \tag{10}
$$
对 $G$ 改取 $R-h$，两权相乘恒为 $e^{\alpha R}$。由
$$
 \langle F,(1-P_t)G\rangle=2\int_0^{t/2}
             \langle dP_z F,dP_zG\rangle\,\frac{dz}{\beta a^2}
$$
和 Cauchy 得
$$
 |\langle F,(1-P_t)G\rangle|
 \le (1+\eta^{-1})\|F\|\|G\|
        \exp\big(-\alpha R+(1+\eta)B_a t/2\big).
 \tag{11}
$$
这条式子无需 $\beta$ 大。取细化极限并优化 $\alpha$ 给分母 $6(1+\eta)t$。保留可调的 $\eta$ 即足以传到波传播界。

## 4　大场簇上的能量和局部坐标修正

从本节到 §5 假设
$$
        \beta\ge b_0\log(1/a),\qquad
        \max(\|F\|_\infty,\|G\|_\infty)\le C_L a^{-B},
 \tag{12}
$$
其中 $b_0>0,B<\infty$ 固定。先给出两个辅助估计。

**引理 1（大场簇的耗散）**　写 $\ell_p=\|U_p-I\|_{\rm op}$。固定小数 $\epsilon>0$。把所有 $\ell_p>\epsilon/2$ 的面称为候选面，按面心格距小于固定常数 $D$ 连边，事件 $\mathcal B$ 表示存在至少 $m+1$ 个候选面组成的连通簇。可先取 $m=m(b_0,B,\epsilon,G)$，再任意固定 $D<\infty$，使每个 $u<\infty$ 都有
$$
             \int_0^u\mathbb E\,1_{\mathcal B}|\omega(z)|^2 dz=o(1).
 \tag{13}
$$
这里的 $\omega$ 可取自 $F$ 或 $G$，$|\omega|^2$ 已对全部链求和。

**证明。** 对指定的 $k$ 个不同面，同时 $\ell_p\ge\epsilon/4$ 的概率不超过 $\exp(-c_\epsilon\beta k)$，$\beta$ 充分大。给出棋盘论证以明确量词。格子分成格长 2 的闭立方瓦片，每轴瓦片数为偶数。对任一轴的两张对径格点超平面，给定平面上的链，两半条件独立且反射同分布。Cauchy 因而给反射棋盘界。具体地，可把各瓦片的非负测试按交替反射摆放，除以同一测试铺满全环时期望的瓦片数次根。在常数 1 与指定测试两种字母的全部阵列中取乘积期望最大者，反射任一半边复制到另一半，仍为最大者。沿一轴把整个横截面字阵当成一片，取最长连续相同片段。从其端点向外反射复制，段长至少加倍或可直接填满该轴。逐轴进行即成常阵，归一后最大值为 1。零期望情形可先对测试加正常数后取极限。

从指定面中按朝向及底点模 4 抽出固定比例，使它们在各自瓦片上的放法是同一测试的反射像。散布后的每瓦片含一大面，面重数至多 16，各至少付 $c_\epsilon\beta$ 作用。所有链限制在单位元 $O(\beta^{-1/2})$ 球内给 $Z\ge \exp[-C|\Lambda|\log(2+\beta)]$。取棋盘根即得所述概率。抽取比例与 $D$ 无关。相同的棋盘步骤也可对照 [R1 F/03 §3](../ym4d-r1/F/03-同环边界律与一步反向估计.md)。

对每组 $k=m+1$ 个连通面 $A$，取光滑截断 $\chi_A$ 为对应单面截断的积，在这些面全为候选时等于 1，支撑在全部 $\ell_p\ge\epsilon/4$ 内。可在群上用光滑分离函数，$|\nabla\chi_A|\le C_{m,\epsilon}$。写 $f_z=P_zF$，分部积分得
$$
 \frac d{dz}\|\chi_A f_z\|^2
 \le -\mathbb E\chi_A^2|\omega(z)|^2+
             \frac4{\beta a^2}\|F\|_\infty^2\,\mathbb E|\nabla\chi_A|^2.
$$
这里用到 Markov 收缩。连通集合数至多 $C_{m,D,L}a^{-4}$。积分求和后右界为
$C_{m,D,L,\epsilon,u}a^{-4-2B}(1+(\beta a^2)^{-1})e^{-c_\epsilon\beta(m+1)}$，按 (12) 可取 $m$ 使之趋零。证毕。

**引理 2（修正时间权）**　取欧氏时间圆上光滑实函数 $\rho$，$|\rho'|\le1$。对上面的 $m,\epsilon$，可固定一个充分大的 $D$，构造依赖于 $U$ 的光滑 $h_e$，使

* $h_e=\rho(t_e)+O_{m,\epsilon}(a)$，且 $\|\nabla_U h_e\|\le C_{m,\epsilon}a$。若 $\rho$ 在 $t_e$ 的固定邻域内为常数，则充分细时 $h_e$ 取同一值。
* 对每个面 $p$，存在 $q_p(U)\in[-1,1]$，使任两边均有
  $$
   h_i-h_j=q_p(t_i-t_j)+O(\epsilon a)+O_{\rho,m,\epsilon}(a^2).
   \tag{14}
  $$
  $O(\epsilon a)$ 的常数与 $m,\epsilon$ 无关。
* 在 $\mathcal B^c$ 上，对 $\ell_p\ge\epsilon$ 的每个面，四边的 $h_i$ 完全相同。

**证明。** 先按格点单位在四维平直环面上作几何构造。给定一个标记面集 $A$，按距离小于 $D$ 连边。每个大小不超过 $m$ 的分量单独处理，过大的分量略去。选径向映射
$$
     \Phi_c(x)=c+f(|x-c|)(x-c),\quad 0\le f\le1,
$$
其中 $f=0$ 在 $[0,2]$，$f=1$ 在 $[R_0,\infty)$，$|r f'(r)|\le\epsilon/(10m)$。在对数半径上光滑过渡即可，$R_0$ 只依赖 $m,\epsilon$。在每个小分量内按预定次序处理诸面，每一步把上述映射复合在前面映射的左侧，中心 $c$ 取该面心在先前映射下的像。每一步 Lipschitz 常数至多 $1+\epsilon/(10m)$，全过程小于 2。因此轮到某面时，其四个边中点均距当前中心小于 2，被同时映到一点。以后的复合保持这个相等关系。

每一步移动至多 $R_0$。取 $D=10(m+1)R_0$，各分量的作用邻域不交，故可同时进行，得到映射 $\Phi^A$。每个微分是 $f I+E$，$\|E\|\le\epsilon/(10m)$，复合微分等于 $\lambda(x)I+O(\epsilon)$，其中 $\lambda\in[0,1]$ 是各步标量的积。每步的标量相对原坐标的 Lipschitz 常数至多 $2\epsilon/(10m)$，故 $\lambda$ 在单面内振幅为 $O(\epsilon)$。这也适用于分量作用邻域边缘，取邻域外的标量为 1。环面足够大时所有局部构造均可用平直坐标，映射离恒等至多 $mR_0$。因此在边中点 $x_i$ 上读 $\rho(a\Phi^A(x_i)_0)$，由线段积分和 $\rho$ 的 Taylor 公式得 (14)。

最后将每个面以只依赖本面回路的光滑概率独立标记，$\ell_p\le\epsilon/2$ 时概率为 0，$\ell_p\ge\epsilon$ 时为 1。定义 $h_e$ 为上述读数对标记的期望。式 (14) 由平均保持，非坏事件上所有必标面均被压平。某边的读数只需知道距离 $C_m D$ 内的标记。确实，能影响该边的小分量必有一面在 $(m+1)R_0$ 内，从该面逐步搜索至发现 $m+1$ 面或搜完即可。改变单个标记使读数改变至多 $2mR_0 a$。对这有限个 Bernoulli 参数求导并用链式法则，得到所述 $\nabla_U h_e$ 界。没有对随 $U$ 跳变的簇划分直接求导。证毕。

## 5　物理速度 1

取 $R'<R$。在时间圆上可取 $0\le\rho\le R'$，在 $F$ 所在时间集合的固定邻域为 0，在 $G$ 的为 $R'$，$|\rho'|\le1$。例如把到第一集合的距离先压平两端再光滑卷积。用引理 2 取 $h$，另一观测用 $R'-h$。

在 (8) 中，权的场导数项至多 $C_{m,\epsilon}\alpha^2 W/\beta$。最后一项把 $\zeta_e=w_e\omega_e$ 代入，系数为
$$
       \frac{2\cosh(\alpha(h_e-h_f))-2}{a^2}
       =\alpha^2 q_p^2 d_{ef}^2+O(\alpha^2\epsilon)+o(1)
$$
（先固定全部参数再令 $a\to0$）。在 $\mathcal B^c$ 上，大面系数为零，小面用 (6)，空间面只贡献误差。面数重叠有统一界，且 $q_p^2\le1$。在 $\mathcal B$ 上可用每行绝对值的粗界及 $w_e\le e^{\alpha R'}$。故
$$
 J'\le \big[(2+C\epsilon)\alpha^2+o(1)\big]W+
       C_{\alpha,R'}\mathbb E 1_{\mathcal B}|\omega|^2 .
$$
由 (13) 最后一项的积分趋零。重复 (10)–(11)，先取 $a\to0$，再取 $\epsilon\downarrow0, R'\uparrow R$，最后优化 $\alpha$，得到
$$
 \boxed{\quad
 \limsup_{a\to0}|\langle F_a,(1-P_t)G_a\rangle|
   \le (1+\eta^{-1})\exp\{-R^2/[4(1+\eta)t]\}
 \quad}
 \tag{15}
$$
对 $\|F_a\|,\|G_a\|\le1$ 成立。常数与 $L$ 无关，允许先固定 $L$ 再取体积极限。若支撑间距只在极限中至少为 $R$，先用任意严格小于 $R$ 的数。空间平移或反射不影响估计。

## 6　由热估计到波恒等式

对分离的 $F_a,G_a$，取实有符号谱测度
$$
     \mu_a(B)=\langle F_a,1_B(\sqrt{H_a})G_a\rangle .
$$
全变差至多 1。在 $[0,\infty]$ 上取任一弱极限 $\mu_*$，也可先取网格再取体积的两次弱极限。由 (15)
$$
 \left|\int(1-e^{-tx^2})d\mu_*(x)\right|
     \le(1+\eta^{-1})\exp[-R^2/(4(1+\eta)t)] .
$$
令 $t\downarrow0$ 可知 $\mu_*(\{\infty\})=0$。再置
$W(u)=\int(1-\cos(ux))d\mu_*(x)$，为偶连续有界函数。高斯 Fourier 变换给左边为
$$
 \left|(\pi t)^{-1/2}\int_0^\infty e^{-u^2/(4t)}W(u)du\right|.
$$
于是
$$
             W(u)=0,\qquad |u|\le R .
 \tag{16}
$$

为避免把有符号测度当作正测度，给出最后一步。令 $1/(4t)=n+1$，将 $e^{-u^2}W(u)du$ 推到 $z=e^{-u^2}\in[0,1]$。所得有限实测度的第 $n$ 阶矩的 $n$ 次方根上极限至多 $\exp[-R^2/(1+\eta)]$，令 $\eta\downarrow0$。它的 Cauchy 变换在 $|w|>1$ 有矩展开，因而可由同一展开延至 $|w|>e^{-R^2}$，在实轴上取实值。由 Poisson 核逼近恒等式，测度在 $(e^{-R^2},\infty)$ 消失。故 $W$ 在所述区间恒零。若只用 (11)，同样得到 $|u|\le R\sqrt{2/3}$ 的版本。

注意 (16) 给的是极限测度的波恒等式。没有先假设 $\cos(u\sqrt{H_a})$ 的矩收敛，亦未对任一有限格声称严格有限传播。

## 7　允许同点方差发散的波估计

设 $A=H_1/(\beta a^2)$，$D_a=d/(\sqrt\beta a)$。下面给出 (2) 的证明，它不要求极限谱律存在，且能容许任意固定幂的范数增长。取 $h_e$ 为到 $G$ 支撑的时间距离并截断在 $R$，$A_w=e^{wh}Ae^{-wh}$。由于权不依赖 $U$，对角微分算子不变，只有异链矩阵元乘上 $e^{w(h_e-h_f)}$。

**引理 3。** 取 $\alpha=a^{-1/2}$ 及 $v>\sqrt{3/2}$，写 $z=v\alpha+i\xi$。则充分细格上对每个实 $\xi$ 有
$$
        \|(A_\alpha+z^2)^{-1}\|\le C_v\alpha^{-2}.
 \tag{17}
$$

**证明。** 对任意定义域内的复单位向量 $\omega$，令 $f(t)=\langle\omega,A_{it}\omega\rangle$。由酉等价 $f\ge0$。二阶导的矩阵元多出因子 $-(h_e-h_f)^2$，行和与列和界 3 给 $|f''|\le3$，因而 $|f'(0)|^2\le6f(0)$。令 $h_0=f(0)$。按实部和虚部分开矩阵指数展开，有
$$
 \operatorname{Re}\langle\omega,A_\alpha\omega\rangle
              \ge h_0-(3/2+o(1))\alpha^2,\qquad
 |\operatorname{Im}\langle\omega,A_\alpha\omega\rangle|
              \le\alpha\sqrt{6h_0}+o(\alpha^2).
$$
余项分别由 $\cosh-1$ 和 $\sinh x-x$ 控制，因 $\alpha a\to0$ 对 $\omega,\xi$ 一致。若 $|\langle\omega,(A_\alpha+z^2)\omega\rangle|\le c\alpha^2$，则
$$
 h_0+(v^2-3/2-c-o(1))\alpha^2\le\xi^2,\quad
 2v\alpha|\xi|\le\alpha\sqrt{6h_0}+(c+o(1))\alpha^2 .
$$
先令 $c$ 小于 $(v^2-3/2)/2$，首式迫使 $|\xi|\gtrsim_v\alpha$ 且 $\sqrt{h_0}\le|\xi|$。再把 $c$ 取小即与次式矛盾。逆存在由与 $A+z^2$ 相似得出，故 (17) 成立。

**推论。** 写 $I(u)=\langle F,(1-\cos(u\sqrt{H_a}))G\rangle$。对 $\operatorname{Re} z>0$，由 $D_a H_a=AD_a$ 及谱定理，
$$
  \int_0^\infty e^{-zu}I(u)du
       =z^{-1}\langle D_a F,(A+z^2)^{-1}D_a G\rangle .
$$
在 $\operatorname{Re}z=v\alpha$ 的线上，右边绝对值除以 $\|D_a F\|\|D_a G\|$ 后至多
$$
       |z|^{-1}\min\{C_v\alpha^{-2}e^{-\alpha R},\
                          (2v\alpha|\xi|)^{-1}\}.
$$
第一项来自 (17) 及两端的支撑，第二项直接用自伴算子 $A$ 的预解式。以 $|\xi|=e^{\alpha R}$ 分段，两项给可积上界。作一维 Fourier 反演得到
$$
 |I(u)|\le C_{v,R}\alpha^{-1}\|D_a F\|\|D_a G\|
                              e^{-\alpha(R-v|u|)}
 \tag{18}
$$
（$R>0$ 固定）。若一端导数为零则两端矩阵元直接为零。取 $\sqrt{3/2}<v<R/T$ 即得 (2)，这里需要 $\|D_a F\|,\|D_a G\|$ 至多按 $a^{-1}$ 的幂增长，实际 Wilson 细化列满足 $\beta\to\infty$。

令 $S_T=\operatorname{sinc}(\tfrac12T\sqrt{H_a})$，其中 $\operatorname{sinc} x=\sin(x)/x$ 在零处取 1。因 $\operatorname{sinc}^2(Tx/2)$ 是 $[-T/2,T/2]$ 均匀概率自卷积的特征函数，积分 (18) 得
$$
        \langle F,G\rangle
          =\langle S_TF,S_TG\rangle+o(1).
 \tag{19}
$$
这一式在 $T<R$ 且两端 $L^2$ 范数一致有界并满足 (12) 时也成立。此时用 (16) 对连续函数 $\operatorname{sinc}^2(Tx/2)$ 积分即可，它在 $x=\infty$ 连续取零。

## 7.1　同点方差发散时，正的谱平均仍可取速度 1

下面加强 (19) 的用途。设 $F,G$ 光滑，满足 (12)，且 $\|D_aF\|+\|D_aG\|\le C_La^{-B}$（可增大 $B$）。只要 $0<T<R$，就有
$$
        \boxed{\quad |\langle F,G\rangle|
           \le \|S_T F\|\,\|S_T G\|+o(1).\quad}
 \tag{19a}
$$
这里无需两端的 $L^2$ 范数一致有界。(19a) 是上界，未声称无额外平均的点态波也能取此速度。

**参数。** 取 $\delta>0$、$R'<R$、$v>1$，使 $v(T+\delta)<R'$。取 $\alpha=K\log(1/a)$，其中 $K$ 足够大使 $K(R'-v(T+\delta))>2B+4$。记 $z=v\alpha+i\xi$。本段先固定任意大的 $M_0<\infty$，只看 $|\xi|\le M_0\alpha$。取 §5 的修正权 $h$，在 $G$ 的支撑为 0，在 $F$ 的支撑为 $R'$，$0\le h\le R'$。两端方向与 §5 互换。引理 2 中的 $\epsilon$ 依 $v$ 取小，簇的阶数 $m$ 稍后依 $M_0,K,\epsilon$ 选定。

**预解式对坏集的估计。** 令 $g=(H_a+z^2)^{-1}G$。存在只依赖 $v,M_0$ 的 $p>2$，使
$$
          \|g\|_p\le C_{v,M_0}|z|^{-2}\|G\|_p .
 \tag{19b}
$$
事实上用 $|g|^{p-2}\overline g$ 乘方程并积分。数 $\int |g|^{p-2}\overline g H_a g\,d\mu$ 实部非负，虚部绝对值至多为实部的 $(p-2)/(2\sqrt{p-1})$ 倍。在 $g=\rho e^{i\theta}$ 上展开，实部被积式除去共同因子为 $(p-1)|\nabla\rho|^2+\rho^2|\nabla\theta|^2$，虚部为 $(p-2)\rho\nabla\rho\cdot\nabla\theta$，零点可用实坐标链式法则。因 $z^2$ 与负实轴夹角至少 $\pi-2\arctan(M_0/v)>0$，取 $p$ 充分接近 2，左端两个复数相加后的模至少为 $c |z|^2\|g\|_p^p$，再用 Hölder。

对引理 1 中每个连通 $m+1$ 面的截断 $\chi$，用 $\chi^2\overline g$ 乘同一方程取实部。Cauchy 后有
$$
 \int\chi^2 |D_ag|^2d\mu
 \le C_{m,\epsilon}\!\int_{\operatorname{supp}\chi}
   \big[|G||g|+(|z|^2+(\beta a^2)^{-1})|g|^2\big]d\mu .
$$
每项由 (19b) 及 Hölder 多出 $\Pr(\operatorname{supp}\chi)^{1-2/p}$ 因子。按引理 1 的棋盘界和计数，先取 $m$ 大使
$b_0 c_\epsilon (m+1)(1-2/p)>2KR'+2B+8$，再固定引理 2 的邻接半径 $D$。故
$$
    u=e^{\alpha h}D_ag,\qquad
    \|1_{\mathcal B}u\|=o(1)
 \tag{19c}
$$
在该频带一致。这里先取固定物理周期下的网格极限。

**低频共轭。** 若 $\|u\|\ge1$，取 $\omega=u/\|u\|$，令 $f(t)=\langle e^{-ith}\omega,Ae^{-ith}\omega\rangle$。该函数对实 $t$ 非负。此时 $h$ 依赖场，二阶导多出导数项。写 $\omega(t)=e^{-ith}\omega$，直接求导得
$$
 f''(t)=\frac{2}{\beta a^2}\sum_e\mathbb E|\nabla h_e|^2|\omega_e|^2
 -\frac1{\beta a^2}\sum_{e\ne j}\mathbb E(h_e-h_j)^2
       \langle\omega_e(t),K_{ej}\omega_j(t)\rangle .
$$
用 (6)、(14)、(19c) 及 §5 的逐面估计，对全部实 $t$ 有 $f''(t)\le 2+C\epsilon+o(1)$。复向量的实二次型按实部与虚部分开，异链项按两方向求和取实值。导数项为 $O_{m,\epsilon}(1/\beta)$。取 $c_1$ 严格介于 $1+C\epsilon/2$ 与 $v^2$，有 $|f'(0)|\le2\sqrt{c_1 f(0)}$。共轭对角微分算子关于共轭参数至多二次，异链项的三阶及以上余项在数值域中为 $O(a\alpha^3)=o(\alpha^2)$，因为相邻时间权差为 $O(a)$。在 $f(t)=\langle\omega,A_{it}\omega\rangle$ 右边展开并取 $t=-i\alpha$ 得
$$
 \operatorname{Re}\langle\omega,A_\alpha\omega\rangle
       \ge f(0)-c_1\alpha^2-o(\alpha^2),\qquad
 |\operatorname{Im}\langle\omega,A_\alpha\omega\rangle|
       \le 2\alpha\sqrt{c_1 f(0)}+o(\alpha^2) .
$$
重复引理 3 的数值域论证，$v>\sqrt{c_1}$，故
$\|(A_\alpha+z^2)u\|\ge c_v\alpha^2\|u\|$。由 $(A_\alpha+z^2)u=e^{\alpha h}D_aG=D_aG$，并计入 $\|u\|<1$ 的情况，在整个频带上
$$
  |\widehat I(z)|\le
     |z|^{-1} e^{-\alpha R'}\|D_aF\|\,(1+C_v\alpha^{-2}\|D_aG\|),
 \tag{19d}
$$
其中 $\widehat I$ 为 (18) 证明中用的单侧 Laplace 变换。此处只对该预解式向量证明，没有假定 (19c) 对任意向量成立。

**高频及反演。** 取 $\ell=\lceil\alpha\rceil$，令 $\kappa_a$ 为对称概率密度，特征函数为
$$
           \phi_a(x)=\operatorname{sinc}^2(Tx/2)
                     \operatorname{sinc}^{2\ell}(\delta x/(2\ell)).
$$
即作一次额外的短时间平均，支撑落在 $[-T-\delta,T+\delta]$。对竖线上的 $z$ 有
$$
 \left|\int e^{zu}\kappa_a(u)du\right|
   \le e^{v\alpha(T+\delta)}
          \min\left(1,\frac{2\ell}{\delta |z|}\right)^{2\ell}.
$$
这是 $\sinh w/w$ 的直接界。把 $I$ 在负半轴补零，在竖线上 Fourier 反演再对 $\kappa_a$ 平均。对每个有限格，$|\widehat I(z)|$ 在无穷处有 $O(|\xi|^{-2})$ 界，故可交换积分。由于 $\kappa_a$ 对称，所得正半轴积分是原来偶函数全轴积分的一半。低频部分由 (19d) 及 $K$ 的选取趋零。高频部分用
$$
      |\widehat I(z)|\le
         \frac{\|D_a F\|\|D_a G\|}{2v\alpha|\xi||z|}.
$$
在 $|\xi|>M_0\alpha$，短平均多给至多
$(4/(\delta M_0))^{2\alpha}$ 的因子。只要预先选 $M_0$ 使
$2\log(\delta M_0/4)>v(T+\delta)+(2B+4)/K$，这部分也趋零。参数选择没有循环，$M_0$ 在 $p,m,D$ 之前固定。

所以 $\langle F,G\rangle=\langle F,\phi_a(\sqrt{H_a})G\rangle+o(1)$。因 $0\le\phi_a(x)\le\operatorname{sinc}^2(Tx/2)$，用谱定理和 Cauchy 得 (19a)。最后一步靠正平均，不要求使额外短平均趋于恒等时在高频上一致。

## 8　投影与应力谱

取 $P$ 为 [R1 E/固定模板 §§1–4](../ym4d-r1/E/固定模板.md) 中把轴换为 1 和 2 后的实模板。所用性质是规范不变、空间轴 1 和 2 交换反号、各坐标反射为偶、支撑半径固定格数、同一见证下标定后分离二点收敛到混合 $T^E_{11}-T^E_{22}$ 的二点。其均值精确为零。以下 $O$ 表示标定后模板，$O_u$ 表示其平移，$C_a(u)=\mathbb E O_0 O_u$。

**核对 (12)。** 对所用十一月见证，沿同一提取先固定充分大物理周期。日程的整除见 [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean) 的 side_four，裸斜率输入见 [R1 E/接口 §1](../ym4d-r1/E/接口.md)。度量采用本稿的实迹归一，$\beta$ 必须是本稿 $S$ 的实际前系数，故正对数斜率足够。取同一四级标签的标定插入 $O=Z_{a,L}P$。[D01.terminal_ball](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean) 对同一 Family.Makes、固定层级 4、固定有界坐标球，给 terminal 逆像的范数至多 $a^{-\varepsilon}$（任意固定 $\varepsilon>0$，充分细时对周期一致）。[Source/Insertion.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean) 的 initial 和 cylinder 另给 $a^{-4}$ 因子及 [scaled](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean)。后者只取有限个固定幂，[Calendar.threshold](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean) 的逆至多 $\sqrt{\widehat\beta}$，其中 $\widehat\beta=O(1+\log(1/a))$。固定模板在紧群上有界，故 $\|O\|_\infty\le C a^{-5}$ 足够。同一固定多项式微分一次亦有相同幂界。

写 $L=2n$，$\mathcal X_u$ 为时刻 $u$ 的全体空间链。固定 $s,r>0$，格上取格距整数倍逼近，要求 $2s+2r<n$。定义
$$
 \begin{split}
 f&=\mathbb E[O_{-s}\mid\mathcal X_0,\mathcal X_n],\\
 q&=\mathbb E[O_{-s}\mid\mathcal X_0,\mathcal X_{n+r}],\\
 q'&=\mathbb E[O_{r+s}\mid\mathcal X_r,\mathcal X_n].
 \end{split}
$$
则
$$
 \boxed{\quad \|f\|^2=C_a(2s),\qquad
   \langle q,q'\rangle=C_a(2s+r),\qquad
   \|q\|^2=\|q'\|^2=C_a(2s)+\|q-f\|^2 .\quad}
 \tag{20}
$$
第一式来自穿过 $0,n$ 的时间反射，两半给定切面后独立且同分布。第二式中两段 $(n+r,2n)$ 与 $(r,n)$ 不交，给定四张切面，内部条件独立，且各段内部只读自己的两端。第三式先用 $t\mapsto r-t$ 反射，再用 Markov 性，给定 $0,n,n+r$ 时左插入的预测仍为 $q$，故给定 $0,n$ 后 $q$ 的预测为 $f$。所有叙述都在插入的固定格点支撑已经容于相应开区间时使用。

这里用的是严格短于半周期的两段。若把 $q,q'$ 都换成对径两面条件期望，切面会交错，后两式一般不能合用。不能凭 $L\to\infty$ 把 $\|q-f\|$ 略去。

条件期望 $q$ 光滑，只读取两张切面。对其中一条空间链 $e$，微分公式为
$$
    d_e q=-\operatorname{Cov}(O_{-s},d_e S\mid
                          \mathcal X_0,\mathcal X_{n+r}) .
$$
直接微分插入项为零，作用导数为 $O_G(\beta)$，每切面链数为 $O_L(a^{-3})$。由裸系数的对数渐近，$\|D_a q\|$ 和 $\|D_a q'\|$ 至多按 $a^{-1}$ 的幂增长。两支撑时间距离为 $r$，由 (19a) 和反射等变性，
$$
 C_a(2s+r)\le\|S_T q\|^2+o(1),\qquad r>T .
 \tag{21}
$$
若只取 $r>\sqrt{3/2}\,T$，则可直接引用 §7 的 (19)，不需 §7.1 的额外平均。

设 $C(u)=\lim_j\lim_a C_a(u)=\int e^{-uE}d\nu(E)>0$，其中 $\nu$ 为正谱测度，$M=\inf\operatorname{supp}\nu$。按给定周期及网格次序，(21) 给
$$
        C(2s+r)/C(2s)\le J_{s,r,T}.
 \tag{22}
$$
倾斜概率 $e^{-2sE}d\nu(E)/C(2s)$ 在 $s\to\infty$ 时弱收敛到 $\delta_M$，因为 $M$ 的每个右邻域有正质量，而较高能量的尾可用任一固定正时间处的有限 Laplace 矩压住。故左边趋于 $e^{-rM}$。按 [R1 E/固定模板 §4](../ym4d-r1/E/固定模板.md) 的无迹应力差到全谱推论，$M$ 给每个满足相应接口的真空相 $\Delta_{\rm phys}\ge M/2$，从而得 (4)。用空间 1、2 轴的差时也可从 [四频率应力正矩 §1、§3](../ym4d-r1/四频率应力正矩.md) 核对谱底。对非零空间动量开集，两种非负应力谱的乘子在 $k_1^2\ne k_2^2$ 处均正，故其同轴积分与能量密度有相同正能底。向每一相传递时，沿用 [R1 E/接口 §3](../ym4d-r1/E/接口.md) 的满支撑及紧频测试连续性。

## 9　一次随机更新与未证的差额

写 $\tau=T^2/4$，$U=\|q-f\|^2$，
$$
       A_\tau=\langle q,(1-e^{-\tau H_a})q\rangle .
$$
逐谱有
$$
 \tfrac16(1-e^{-x^2})\le 1-\operatorname{sinc}^2 x
                       \le2(1-e^{-x^2}),\qquad x\ge0 .
$$
左边在 $[0,\pi]$ 用 $\sin x/x\le e^{-x^2/6}$，由 $(1-x^2/3)\sin x-x\cos x$ 的导数为 $x(\sin x-x\cos x)/3\ge0$ 即得。在更大处用 $1/x$ 界。右边在 $[0,1]$ 用 $1-\sin x/x\le x^2/6$，其余显然。于是
$$
  1+\frac{U-2A_\tau}{C_a(2s)}
   \le \frac{\|S_Tq\|^2}{C_a(2s)}
   \le 1+\frac{U-A_\tau/6}{C_a(2s)} .
 \tag{23}
$$
对平稳 Langevin 过程，$A_\tau$ 正是两端 $q$ 之差的均方的一半。生成元为 $-H_a$，对未缩放的 $-d_\mu^*d$ 经历的时间是 $\tau/(\beta a^2)$。要用右边证隙，足以使
$$
 \limsup_{s\to\infty}\limsup_{j\to\infty}\limsup_{a\to0}
          \frac{A_\tau/6-U}{C_a(2s)}>0 .
 \tag{24}
$$
这允许探针在其他模上任意慢。若远端移动 $r$ 对预测的额外方差 $U$ 可忽略，则只需有一部分归一方差在固定时间内耗散。这里未证明 $U$ 可忽略，未证明耗散比例下界，也未证明无条件的 (24)。

不运行朗之万过程也有变分表达。因 $1-e^{-z}\ge z/(1+z)$，
$$
 A_\tau\ge\langle q,\tau H_a(1+\tau H_a)^{-1}q\rangle
 =\sup_{\zeta\ne0}
 \frac{|\langle D_a q,\zeta\rangle|^2}
      {\tau^{-1}\|\zeta\|^2+\|D_a^*\zeta\|^2}.
 \tag{24a}
$$
最后取光滑一形式，按闭二次型对偶即得。反向用 $1-e^{-z}\le2z/(1+z)$ 只损失 2。可把 $\zeta$ 平均到规范等变、轴 1 和 2 交换反号、各空间轴反射为偶的对应一形式扇区，分子不变且分母不增。单纯的拓扑荷函数在这些对称性下与 $q$ 正交，理由是轴交换和单轴反射都令赝标量反号，二者的复合保赝标量而反转探针。这不排除携带相同空间张量变换律的复合慢模。

## 10　固定一个对径探针的另一条路

本节使用的附加输入恰为 [R1 A4 的 (21)–(22)](../ym4d-r1/A/A4-单标记局域化与两源交换.md)、[A5 的实际双源接口](../ym4d-r1/A/A5-实际Wilson见证的双源接口.md) 和 [A3 §2 的核读取半径](../ym4d-r1/A/A3-局域边缘密度与覆盖控制.md)。在 A5 的单连通、李代数单、同一有标定见证与满足其预算条件的固定粗层范围内引用。这里不把这些输入自动推广给未经核实的有限中心商。§§2–9 不依赖它们。

**结论。** 只固定一个正整数 $s$，取 §8 的对径预测 $f$，$F=f/\sqrt{C_a(2s)}$。若某个 $b>0$ 满足
$$
   \liminf_{j\to\infty}\liminf_{a\to0}
       \|1_{[0,b^2)}(H_a)F\|^2=0 ,
 \tag{A}
$$
则 $M>0$。这条路不需要对 $q-f$ 作任何估计，代价是需要本探针在一个固定低能窗内的**全部**权重消失。其他扇区和与它正交的模式不受约束。

**单边替换。** 令 $O_1=O_{-s}$，$O_2=O_r$，其中 $r$ 为充分大的整数，$L>8(r+s)$。记 $U_c$ 为上述固定粗层变量，$S_i=\mathbb E(O_i\mid U_c)$，$S_{12}=\mathbb E(O_1O_2\mid U_c)$。在 $O_2$ 附近取物理半径约 $r/4$ 的粗格窗口 $W$。固定层把一切速率改用物理长度，A4 给
$$
 \|S_i\|_{1+\epsilon}+\|S_{12}\|_{1+\epsilon}\le C,\qquad
 \mathbb E |S_{12}-S_1S_2|^{1/2}+
 \|S_2-\mathbb E(S_2\mid W)\|_1\le C e^{-cr}.
$$
对任意充分小的 $\eta>0$，置 $B=e^{\eta r}$，$A=e^{\eta' r}$，其中 $\eta<\epsilon\eta'$ 且 $0<\eta'<c/2$。令 $b_2=\operatorname{clip}_B\mathbb E(S_2\mid W)$。则存在 $c'>0$ 使
$$
         |\mathbb E O_1O_2-\mathbb E O_1 b_2|\le C e^{-c' r}.
 \tag{B}
$$

证明时不能直接对 $S_1S_2$ 用一致一次矩。先用 $S_2^B=\operatorname{clip}_B S_2$，写 $D=|S_{12}-S_1S_2|$。在 $|S_1|\le A, |S_2|\le B, |S_{12}|\le AB$ 上，误差至多 $\sqrt{2AB}\sqrt D$。补集内 $S_{12}$ 的一阶尾均值由 Hölder 指数小。在 $|S_1|>A$ 上 $S_1S_2^B$ 的一阶尾至多 $CB A^{-\epsilon}$。余下补集上
$$
     |S_1 S_2^B|\le \min(AB,|S_{12}|+D)
                       \le |S_{12}|+\sqrt{AB}\sqrt D.
$$
最后从 $S_2^B$ 到 $b_2$ 的误差乘上 $|S_1|$ 后期望至多 $CAe^{-cr}+2CB A^{-\epsilon}$。这证明 (B)，所用源价格和常数与体积、网格无关。

按核回拉 $Y=\mathbb E(b_2\mid\text{全部裸链})$。A3 给额外物理读取半径至多 $C_m$，$m$ 是固定粗层。故 $Y$ 只读开半环 $(0,n)$ 的链，与 $\Sigma=\{0,n\}$ 的时间间距至少 $r/2$，且 $\|Y\|_\infty\le e^{\eta r}$。因此由真正的单次对径投影
$$
   C_a(s+r)=\sqrt{C_a(2s)}\,\langle F,Y\rangle+O(e^{-c'r}).
 \tag{C}
$$
只有第二个源被替换，第一个仍是 §8 的原探针。

**谱滤波。** 对每个固定大 $r$，置 $T=r/2-2$，令
$$
    g_t(x)=\cos(t\sqrt{x^2-b^2}),\qquad
    \phi(x)=\operatorname{sinc}(x)\,g_T(x)/\cosh(Tb).
$$
平方根为虚数时按双曲余弦解释。此 $\phi$ 是支撑在 $[-T-1,T+1]$ 上的对称概率的特征函数。事实上
$$
   g_t(x)=\cos(tx)+b^2\int_0^t(t-u)\operatorname{sinc}((t-u)x)
                                     g_u(x)\,du .
$$
由二阶方程或直接微分得到该式。从 $\cos(tx)$ 开始逐项迭代，新增项均为支撑在 $[-t,t]$ 上的正测度的 Fourier 变换，总质量逐项为 $(bt)^{2k}/(2k)!$。再除以总和并卷积均匀概率即得。因而 $|\phi|\le1$，在 $x\ge b$ 上 $|\phi|\le2e^{-Tb}$，且 $\phi(\infty)=0$。

对 $F,Y/e^{\eta r}$ 用 (16)，因为 $T+1<r/2$，
$$
       \langle F,Y\rangle=\langle\phi(\sqrt{H_a})F,Y\rangle+o(1).
$$
在 (A) 所允许的子列中，先网格后体积，上式绝对值上极限至多 $2e^{-Tb+\eta r}$。先于所有 $r$ 选 $\eta<b/2$ 并满足 (B) 所需条件。于是 (C) 的极限给
$$
 M\ge\min(c',\, b/2-\eta)>0 .
$$
这里 $r\to\infty$ 放在两个格点极限之后，$Y$ 可依 $r$，而 $F$ 与 $b$ 从头固定。归一化没有一致性问题，固定 $s$ 时 $C(2s)>0$，故在充分大的周期、各自充分细的格上 $C_a(2s)\ge C(2s)/2$。不假设 (A) 时，同一计算给出
$$
 \liminf_j\liminf_{a\to0}\|1_{[0,b^2)}(H_a)F\|
 \ge e^{-\eta r}\frac{C(s+r)-Ce^{-c'r}}{\sqrt{C(2s)}}
                         -2e^{-(r/2-2)b}.
$$
若 $M=0$，则 $C(s+r)=e^{-o(r)}$，右边在充分大而固定的 $r$ 上为正。因此每个这样的 $F$ 在每个固定朗之万低谱窗都有严格正的下极限权重。本节没有证出 (A)。

## 11　两切面互信息的远端增量

本节把 §9 的方差增加同 [主控 III §3](主控III-互信息与热谱.md) 的整片互信息接起来。先给出不依赖粗层的有限格公式。

记 $I(t)=I(\mathcal X_0;\mathcal X_t)$。若有任意实有界 $B$ 只读时间段 $(-h,0)$ 内的链，$h+r<n$，用 $B$ 代替 $O_{-s}$ 定义 $q_B,f_B$。则
$$
 \boxed{\quad
 \|q_B-f_B\|^2\le2\|B\|_\infty^2
 \big[I(n-h-r)-I(n-h)-I(n-r)+I(n)\big].
 \quad}
 \tag{D}
$$
证明如下。给定时刻 $0,n$ 的空间链，再给 $n+r$ 切面，预测的变化即为 $q_B-f_B$。Pinsker 和条件资料处理将方差界为 $2\|B\|_\infty^2$ 乘
$I(\mathcal X_{-h};\mathcal X_{n+r}\mid\mathcal X_0,\mathcal X_n)$，因为给定 $-h,0$ 切面后该时间段与外部独立。

设 $K_t$ 是转移的 $t$ 时长核，$F(t)=\mathbb E\log K_t(\mathcal X_0,\mathcal X_t)$。有序若干切面的联合密度是相邻弧长所给核的连乘除以 $Z_L$。故其相对乘积 Haar 的微分熵为 $\log Z_L-\sum F(t_i)$。代入条件互信息，得到
$$
             F(n-h-r)-F(n-h)-F(n-r)+F(n).
$$
同理，$F(t-u-v)-F(t-u)-F(t-v)+F(t)\ge0$ 对 $0<u+v<t<L$ 且 $u,v>0$ 成立，只要把两个内切面分置在长 $t$ 的弧两端往内 $u,v$ 处并给定端面。特别 $F$ 在可用的正弧长内部离散凸。又 $I(t)=F(t)+F(L-t)+\text{常数}$。用同样的非负差分于补弧一项即得 (D)。因此 $I$ 对径最小，(D) 的方括号至多 $I(n-h-r)-I(n)$。

**条件推论。** 仍在 §10 所列 A3–A5 范围内。假设对每个固定正整数 $d$，
$$
    \limsup_j\limsup_{a\to0}\big[I(n-d)-I(n)\big]=0 .
 \tag{E}
$$
此处未要求 $I(n)\to0$。则若 $M=0$，对所有固定 $b>0$ 必有
$$
      \lim_{s\to\infty}\limsup_j\limsup_{a\to0}
         \|1_{[b^2,\infty)}(H_a)F_{a,s}\|^2=0,
     \qquad F_{a,s}=f/\sqrt{C_a(2s)} ,
 \tag{F}
$$
其中 $s$ 沿正整数。因而在 (E) 下，只需 (F) 左侧上极限严格为正即可推得正隙。

**证明。** 用 §10 的单源截断与回拉作 $B_{-s}$，以物理半径约 $s/4$、高度 $e^{\eta s}$，同一固定粗层、同一裸参数。取 $h=2s$，充分大 $s$ 时其支撑在 $(-h,0)$。平移和反射在对齐的粗格网点进行。对每个固定正整数 $r$，另取反射像 $B_{r+s}$。A4 的 (23) 及上文 (B) 给
$$
 \begin{split}
 |\mathbb E B_{-s}B_{r+s}-C_a(2s+r)|&\le Ce^{-cs},\\
 \|f_{B_{-s}}-f\|^2&\le Ce^{-cs}.
 \end{split}
$$
第一行可用未中心化版本，均值误差由 A4 的一次尾界控制。第二行将平方按 $0,n$ 反射展开，两个交叉项用 (B)，两端替换项用 A4 (23)。回拉的两个窗口以正物理距离分离，逐层所读噪声也不交，故乘积的回拉等于各自回拉的乘积。这里先逐个固定 $s,r$，常数来自固定层和与 $s$ 成比例的窗口。

由 (D) 和 (E)，在每个固定 $s,r$ 先取两重极限时 $\|q_{B_{-s}}-f_{B_{-s}}\|\to0$。因此对 $B_{-s}$ 用 (20)–(21) 并以 $f$ 替换，得到
$$
 C(2s+r)\le
     \liminf_j\liminf_a\|S_T f\|^2 +O(e^{-c' s}),
 \qquad r>T .
$$
误差用模平方差的 Cauchy 不等式估计，$\lim_j\lim_a\|f\|^2=C(2s)$ 在 $s\ge1$ 有界。若 $M=0$，则 $C(2s)=e^{-o(s)}$，且 $C(2s+r)/C(2s)\to1$。上式迫使 $S_T$ 保留 $F_{a,s}$ 趋于 1 的平方范数。因 $\sup_{x\ge b}|\operatorname{sinc}(Tx/2)|<1$，即得 (F)。

**尚缺之处。** (E) 只要求对径附近增量消失。由主控 III 的固定距离面积界 $I(t_0)\le C L^3$ 和上述凸性，直接只能得到 $I(n-d)-I(n)=O_d(L^2)$。这个量级的界尚不能使用 (F)。即使 (E) 成立，(F) 左侧的非零性仍需额外的红外估计。

## 11.1　以热迹对数的二阶差分代替 (E)

仍在同一裸参数、同一空间盒。写 $Z_t=\operatorname{Tr}K_t$，只按原转移算子改变幂次，不在其他周期调用重整化结论。给定固定 $d\ge 2(h+r)$，$d<L$，记
$$
       \Theta=\log Z_{L+d}+\log Z_{L-d}-2\log Z_L\ge0.
$$
则在 §11 的有限格设定下，
$$
 \boxed{\quad
  \|q_B-f_B\|^2
   \le 3\|B\|_\infty^2(1+e^{\Theta/2})\sqrt{2(e^\Theta-1)} .
 \quad}
 \tag{D'}
$$
特别地，若每个固定偶整数 $d>0$ 都满足
$\limsup_j\limsup_{a\to0}\Theta=0$，则 (F) 在 $M=0$ 时成立，不需假设 (E)。这里热能可以随盒子平移，条件只看热能之差。事实上 $e^\Theta$ 是两次独立取样热能 $E,E'$ 后 $\cosh(d(E-E'))$ 的均值。

**证明。** 用标量 $e^{t e_*}$ 乘 $K_t$，其中 $e_*$ 是周期 $L$ 热能均值。所有环概率和 $\Theta$ 不变，下文 $Z,K$ 都指乘后量。有限格上 $K_a$ 是对称正算子，见 §12，热迹对数凸。乘后在 $L$ 的导数为零，因而
$$
      Z_L\le Z_{L+c}\le e^\Theta Z_L,\qquad |c|\le d .
$$
这里只在估计迹时以谱定义实次幂。于是当 $|u-n|,|v-n|\le d/2$，有
$$
   \|K_u-K_v\|_{\rm HS}^2
        = Z_{2u}+Z_{2v}-2Z_{u+v}\le2(e^\Theta-1)Z_L .
$$

把两种预测中的远端空间片都标为 $y$。设 $x=\mathcal X_0,z=\mathcal X_{-h}$。远端时刻分别为 $n+r,n$ 时，三片的联合密度是
$$
      P=K_h(x,z)K_{n-h-r}(z,y)K_{n+r}(y,x)/Z_L,\qquad
      Q=K_h(x,z)K_{n-h}(z,y)K_n(y,x)/Z_L.
$$
对后两个因子逐一作差。核非负，第一项先积 $x$，第二项先积 $z$，再用 Hilbert–Schmidt 的 Cauchy 不等式，
$$
 Z_L\|P-Q\|_1\le
   \|K_{n-h-r}-K_{n-h}\|_{\rm HS}\|K_{n+r+h}\|_{\rm HS}
  +\|K_{n+r}-K_n\|_{\rm HS}\|K_n\|_{\rm HS}.
$$
两种密度下，给定 $x,z,y$ 后 $B$ 的条件均值是同一函数 $b(x,z)$。预测的平方范数分别是
$\sup_{|g|\le\|B\|_\infty}\mathbb E[2b(x,z)g(x,y)-g(x,y)^2]$ 在两个密度下的值。二者相差至多 $3\|B\|_\infty^2\|P-Q\|_1$，而差正是 (20) 中的方差增量。这证明 (D')。在 §11 的证明中先固定 $s,r$，取 $h=2s,d=2(h+r)$ 代入即可。仍未证明真实见证下 $\Theta$ 的消失。

## 12　单张空间片的联合谱约束

这里得到一条无须 (E) 的直接比较，比较对象是单片函数的全部转移能量差。它不适用于依赖两张对径切面的 $f$，不能用它跳过 §8 的方差校正。

取实的规范不变单片函数 $F_a=F_a(\mathcal X_0)$，$\|F_a\|_2=1$，满足 (12)。可在固定 $L$ 下允许不同的幂界常数。以下不要求去真空。转移的最大值归一为 1，以 $\{i\}$ 表示正转移谱实正交本征基，物理能量为 $E_i$。非零时间隔处零特征值部分不贡献，且在本空间内无核。事实上时间桥含各条空间链的卷积，其类函数 $\exp(\beta\operatorname{Re}\mathrm{tr}\,U)$ 的级数含忠实表示和共轭的全部张量幂，每个不可约表示都有正系数，外侧空间面乘子严格正。写 $F_{ij}$ 为乘法算子矩阵元，$p_i=e^{-LE_i}/\sum_k e^{-LE_k}$。令
$$
       \rho_a=\sum_{i,j}p_i|F_{ij}|^2\,\delta_{|E_i-E_j|}.
$$
这是概率，投影到能量差而非绝对能量。时间平移与 $H_a$ 对易，在 $F_a$ 中取 $K\in[-\pi/a,\pi/a)$、$X=\sqrt{H_a}$ 的联合谱律，约定 $\tau_a=e^{iaK}$。在各自实半轴或实轴的扩充紧化中，取任意共同的先网格后大体积弱极限，分别记作 $\rho,\lambda$。记 $\lambda_0$ 为两个坐标都有限时的限制，$\rho_0$ 为有限部分。允许存在逃向无穷的谱权重。

**命题。** 若 $\sigma$ 是独立的等概率正负号，则在 $\lambda_0$ 上，对所有 $|v|\le1$，
$$
      \operatorname{Law}(K+v\sigma X)
            =\int \mathrm{Cauchy}_E\,d\rho_0(E).
 \tag{G}
$$
这里两边都是质量 $\rho_0([0,\infty))$ 的有限测度，$\mathrm{Cauchy}_E$ 的密度为 $E/[\pi(k^2+E^2)]$，$E=0$ 按原点原子。特别在同一极限上，对每个 $b>0$ 有
$$
       \lambda(X\ge b)
        \le \rho(\{\infty\})+\frac4\pi\int\arctan(E/b)\,d\rho_0(E).
 \tag{H}
$$
右边第一项显式保留接触奇性。若一列实际单片探针的转移能量差向零集中，则其归一朗之万频率也向零集中。

**证明。** 固定 $r\ne0$，取格点 $r_a\to r$ 为最近格距倍数。由 $i,j$ 两次序配对，
$$
  \langle F_a,\tau_{r_a}F_a\rangle
    =\int \frac{e^{-|r_a|E}+e^{-(L-|r_a|)E}}{1+e^{-LE}}\ d\rho_a(E)
    \longrightarrow\int e^{-|r|E}d\rho_0(E).
$$
最后一步对固定 $L$ 先作网格极限，再用核与 $e^{-|r|E}$ 的差至多
$2|r| E e^{-(L-|r|)E}$ 在 $E\ge0$ 一致趋零。令 $w$ 是 $(-1,1)$ 上偶的光滑紧支概率密度，$\widehat w$ 为特征函数。对该单片函数及其平移运用 (16)，得到
$$
    \int e^{ir_a K}\widehat w(r_a X)\,d\lambda_a
          \longrightarrow\int e^{-|r|E}\,d\rho_0(E).
 \tag{I}
$$
这里 $\lambda_a$ 为有限格联合律。固定周期的每个交叉谱聚点都满足 (16)，且 $\widehat w(r_a x)$ 一致逼近 $\widehat w(rx)$ 并在无穷处消失，故该步不给 $\cos(uX)$ 的点态极限附加假设。

为辨认 (I) 的左极限，须处理高时间频率。对任意支撑远离零的 $h\in C_c^\infty(\mathbb R)$，先乘 $h(r)$ 并积分。所得函数
$$
     B_a(k,x)=\int h(r)e^{ir_a k}\widehat w(r_a x)\,dr
$$
在 $x\to\infty$ 时一致趋零。固定 $0\le x\le J$ 时，按 $r_a$ 分箱，系数
$\widehat w(ja x)\int_{r_a=ja}h(r)dr$ 的总变差为 $O_{h,w,J}(a)$。几何级数分部求和及 $|k|\le\pi/a$ 给 $|B_a|\le C_{h,w,J}/|k|$。在有界 $k,x$ 上又有普通的一致收敛。因此两重弱极限只留下有限部分，所得积分核是 $B_a$ 中把 $r_a$ 改为 $r$ 的函数。另一方面，先选足够大的周期使支撑内均有 $0<|r|<L/2$，(I) 即可按有界收敛逐层积分。由 $h$ 任意及两边连续，
$$
       \int e^{irK}\widehat w(r X)\,d\lambda_0
             =\int e^{-|r|E}d\rho_0(E)
$$
对所有 $r$，包括零，均成立。取 $w$ 逼近 $\tfrac12(\delta_v+\delta_{-v})$，即得 (G)。在有限部分上用
$\{X\ge b\}\subset\{|K+\sigma X|\ge b\}\cup\{|K-\sigma X|\ge b\}$，其余质量用 (G) 在零处的等式计入，得 (H)。

**限度。** 该约束是单向的。抽象上令 $X=0$ 并让 $K$ 服从右侧混合律也满足 (G)。在自由非紧高斯场的单个空间模上，固定能量 $E>0$，取 $K$ 为尺度 $E$ 的 Cauchy 变量，$X=\sqrt{K^2+E^2}$，同样满足 (G)。可令 $K=E\sinh y,\ v=\tanh h$，对正负 $h$ 平均后作变量代换核对。这后一模型在 $|v|>1$ 时 $K+v\sigma X$ 避开零附近，故一般不能把速度 1 再调低。两种情形也说明，仅凭传播上界没有排除低谱的动力学机制。

## 附录　不限制观测上确界时的带符号严格估计

这里不借助 (12) 或棋盘界。证明对任意光滑一形式 $\omega$，$\beta\ge\beta_G$ 时有
$$
 -\beta^{-1}\sum_{e\ne f}d_{ef}^2
       \mathbb E\langle\omega_e,K_{ef}\omega_f\rangle
 \le (3-1/171)\|\omega\|^2+\frac{19}{12312\beta}
                       \langle\omega,H_1\omega\rangle .
 \tag{25}
$$
只在同面边上用 $d_{ef}=|t_e-t_f|/a$。常数 $\beta_G$ 只依赖紧矩阵群及表示。这里阐明，梯度即便把 $L^2$ 质量集中到不利构型上，也不可能在低能下把 §3 的粗行和 3 饱和。

取每个时空面 $p$ 上
$$
 D_p=\sum_{i<j}d_{ij}^2|A_i+A_jQ|^2,\qquad
 D=\mathbb E\sum_p D_p,\quad N=\|\omega\|^2,\quad E_1=\langle\omega,H_1\omega\rangle .
$$
由 (5) 知 (25) 左边恰为 $3N-D$。对某条时间链 $T$，令
$B_T=6I+\beta^{-1}K_{TT}$，则 $0\le B_T\le12I$。每个时空面有两条时间链。对 2 号链，
$$
 A_2(I+Q)=(A_1+A_2Q)-(A_1+A_3Q)+(A_2+A_3Q).
$$
由加权 Cauchy 得 $|A_2(I+Q)|^2\le9D_p$。对 4 号链，改用三角形 1、3、4，先对 $A_4 Q(I+Q)$ 做同样估计，再用右乘酉矩阵等距。每一面在 $B_T$ 上的对角贡献为 $\frac12|A_T(I+Q)|^2$，于是
$$
            \sum_T\mathbb E\langle\omega_T,B_T\omega_T\rangle\le9D .
 \tag{26}
$$

对每条 $T$，用全部 18 条同面异链 $e$ 构造搬到 $T$ 的变分 $v_{Te}=M_{Te}\omega_e$。若 $e$ 为空间链，取 $M_{Te}=-K_{Te}/\beta$，反向取伴随。若 $e$ 是对边时间链，取通过该面两条空间链的两个长度二乘积的平均。所有 $M$ 为收缩，协变导数在紧群上有固定界。

对收缩记
$d(M;u,w)=|u|^2+|w|^2-2\langle u,Mw\rangle$。
它等于 $|u-Mw|^2+|w|^2-|Mw|^2$，且
$$
 d(MN;u,z)\le 2[d(M;u,w)+d(N;w,z)].
$$
展开后交叉项是 $-2\langle M^*u-w,Nz-w\rangle$，用 Cauchy 即得。对面 $p$ 的四个直接混合对，$d$ 的和至多 $4D_p$。对两个有向时间对，按两条路平均后各至多 $4D_p$。故
$$
 \sum_{T,e}\mathbb E\big[|v_{Te}-\omega_T|^2+
                |\omega_e|^2-|v_{Te}|^2\big]\le12D.
 \tag{27}
$$
每条空间链在此出现 4 次，每条时间链出现 6 次。因此 $\sum_{T,e}\|v_{Te}\|^2\ge4N-12D$。由 (26)–(27) 及三角不等式，
$$
  \sum_{T,e}\|B_T^{1/2}v_{Te}\|^2
       \le(\sqrt{18\cdot9}+\sqrt{12\cdot12})^2D\le612D .
$$
从而
$$
 A=-\beta^{-1}\sum_{T,e}\mathbb E\langle v_{Te},K_{TT}v_{Te}\rangle
             \ge24N-684D .
 \tag{28}
$$

另一方面，固定所有其他链，单链加权 Hodge 算子非负，故
$$
 -\mathbb E\langle v_{Te},K_{TT}v_{Te}\rangle
 \le \|\nabla_T v_{Te}\|^2+C_G\|v_{Te}\|^2
 \le (19/18)\|\nabla_T\omega_e\|^2+C'_G\|\omega_e\|^2 .
$$
以同一单链非负性保留每条链自身的对角项，再对全算子的异链 Hessian 用绝对行和 $18\beta$，便有
$\sum_{i\ne j}\|\nabla_i\omega_j\|^2\le E_1+18\beta N$。
因此 $\beta$ 足够大时
$$
            A\le (19/18) E_1/\beta+20N .
$$
代入 (28) 即证 (25)。

式 (25) 也可在 (11) 的细化极限中把 3 换为 $3-1/171$。取 §5 的光滑 $\rho$，直接用 $h_e=\rho(t_e)$ 而不作依赖场的修正。由 Taylor 展开，(8) 的异链项为 $\alpha^2$ 乘 (25) 左边在 $\rho' w\omega$ 上的值，误差 $O_{\alpha,\rho}(a)W$。拆成 $\rho'v\omega+\rho'\omega$，对前项用 (25)，交叉及后项由行和控制为 $\epsilon\alpha^2 J+C_\epsilon\alpha^2Y$。对实标量 $q=\rho'$，有
$$
       \mathfrak h(qz)\le4\mathfrak h(z)+C_\rho\|z\|^2.
$$
确实，对 $q/2,\sqrt{1-q^2/4}$ 作平方和为 1 的分割，二者在相邻中点上变化 $O_\rho(a)$，展开两份二次型再用另一份非负即可。故 (25) 的能量误差 $O(\alpha^2a^2)\mathfrak h(v\omega)$ 能吸收于 (8) 第一项。积分得 $J'\le [(3-1/171+\epsilon)\alpha^2+o(1)]J+C_\epsilon\alpha^2Y$ 所给的 Gronwall 界，进而对 $W\le2J+2Y$ 积分，所得前因子仅依赖 $\epsilon$。这给相应的波速度 $\sqrt{(3-1/171)/2}$。对本文的应力入口，§5 的速度 1 更好。
