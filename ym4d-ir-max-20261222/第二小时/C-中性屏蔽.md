# 真实 Wilson 格上的中性双管相互作用与相对颜色定位

2026-12-22，C2 席。研究稿。**长管主要结论在 §§7–15，可单独阅读**。四维 Wilson 原环的偶周期为 $L\times n^3$，$n\ge100\lceil\beta^{1/3}\rceil$。沿第一轴取两只 $1\times k$ 矩形，$k\le L$。矩形等高，短边均沿空间方向 $e_1$，间距为另一空间方向上的 $D$ 格。各取归一迹 $W_1,W_2$。对李代数为单李代数的紧连通群和任意固定非平凡不可约酉表示 $\pi$，若 $\beta\to\infty$、$D\to\infty$、$D^6\log\beta=o(\beta^{1/4})$、$k/\beta\to\infty$，则
$$
 \frac{\beta}{k}\log\frac{\mathbb E[W_1\overline W_2]}
                         {|\mathbb E W_1|^2}
   =\frac{C_2(\pi)^2}{16\pi^2\,\dim\mathfrak g\, C_{\rm ad}\,G_3(e_1)}
                 \frac{1+o(1)}{D^6}.                                \tag{A}
$$
$G_3$ 是三维无限格上的普通拉普拉斯格林函数，$C_{\rm ad}$ 是伴随 Casimir。矩形长边可有正的物理长度。比值精确扣去两只单管的自由能，右端来自颜色单态和两组伴随态之间的二阶混合。对**全部** $1\le D\le n/2$，不要求上述增长限制，若 $\beta\le k\le L$ 则还有
$$
 0\le\frac{\beta}{k}\log\frac{\mathbb E[W_1\overline W_2]}
                         {|\mathbb E W_1|^2}
         \le C\left((1+D)^{-6}+\frac{\log\beta}{\beta^{1/4}}\right).   \tag{B}
$$
因此即使横向为宏观距离，也给出比裸线自能低阶的上界。**首项 (A) 的适用距离仍在紫外**，(B) 的误差在物理单位下太大。证明直接对真实测度作上、下界，未使用形式微扰级数，未推出长距离质量隙。

另一个独立结论为 §§1–6 的双副本定理。给定全部切向链，每个时间步的法向链可以按后验重抽。两次重抽所得的相对旋转，在任意一点模中心的均方距离是 $O(1/\beta)$。两点选中的中心元不同的概率至多 $\exp(-c\beta^{1/100})$，**不随两点距离增长**。这包括相距宏观尺度乃至任意远的中性端点对。

其后果是，对横跨 $k$ 步的固定条数裸线，取总中心荷为零的色张量，先给定全部切向链取条件均值，再对模长平方取真实平均，其衰减尺度从上下两方夹在常数倍 $\beta$。该量与 (A) 所测的无条件关联不同。

两部分在 §§16–17 合用。若 $\tau=k/\beta$ 只要求 $\tau\ge1$，则 (A) 右端的 $1+o(1)$ 换成
$$
                 1-\frac{1-e^{-\gamma\tau}}{\gamma\tau}+o(1),
                           \qquad \gamma=C_{\rm ad}G_3(e_1).
                                                                    \tag{C}
$$
该式来自有界 $\tau$ 上整组颜色单态的矩阵指数。时间长度远超过 $\beta$ 的结论 (A) 不依赖 (C)。

**两根管各读一整列矩形和乐的互信息**见 §§18–19。沿管长取任意 $m$ 个内点不交、各长 $k$ 的步段，允许首尾相接。每段读宽一格的矩形和乐，每侧合成一列，记为 $\mathbf U,\mathbf V$。则
$$
   \frac{I(\mathbf U:\mathbf V)}{m}
         \le C e^{-c\tau}\left((1+D)^{-12}+\frac{\log\beta}{\beta^{1/4}}\right)
                 \qquad(1\le D\le n/2,\ \tau=k/\beta\ge1).           \tag{D}
$$
对 $1\le\tau\le T_*$、$D\to\infty$ 且 $D^{12}\log\beta=o(\beta^{1/4})$，每段互信息是显式正系数乘 $D^{-12}(1+o(1))$，误差对段数一致。此时单管边缘趋于非均匀的群热核，间距增大时的衰减发生在单管仍有非平凡信号的范围。每段仍只读一个轮廓，尚未控制整管所有局域记录的联合信息率。

**复核路径**　(A)、(B) 用三个步骤。§8 对法向链作分部积分给出颜色矩阵下界。§9 的正核混合导数估计与 §10 的最小电流试探态把上界也压到同一个矩阵。§§12–15 分离单管能量，估计双管的二阶项及端点误差。(D) 的上界只再用 §§18–19 的表示求和、后验二阶矩及条件独立性。§§1–6 的额外定位只在有限 $\tau$ 精确系数 (C)、(72)、(78) 中需要。

## 1　定义和定理

$G$ 为紧连通矩阵李群，李代数 $\mathfrak g$ 非零且中心为零。$\rho$ 为忠实有限维酉表示，$d=\dim\rho$。用内积 $-\operatorname{Tr}(d\rho(X)d\rho(Y))/d$ 及相应双不变距离 $d_G$。令
$$
 s(g)=1-\operatorname{ReTr}\rho(g)/d,\qquad
 \mathscr S=\sum_p s(U_p),\qquad d\mu_\beta=Z^{-1}e^{-\beta\mathscr S}\prod_e dU_e .
$$
取偶周期 $L\times n^3$ 的四维环面，时间 $L\ge4$，$n\ge100\lceil\beta^{1/3}\rceil$。$\beta$ 充分大。下文 $C,c>0$ 只依赖群及所用表示，允许逐式改变。所有长度用裸格步计。

给定所有时间的空间链 $\mathcal A$，不同时间步的法向链相互独立。固定一个步，其起末片记为 $A,B$。本步 $h=(h_x)$ 的后验密度正比于
$$
   \exp\!\left[-\beta\sum_{e=(x,y)}s(T_e)\right],\qquad
             T_e=h_x B_e h_y^{-1}A_e^{-1}.                            \tag{1}
$$
取两份条件独立的 $h,h'$，只重抽这一层，其他层的法向链两份共用。各份四维场的边缘都是 $\mu_\beta$。记 $g_x=h'_xh_x^{-1}$，$\zeta_x$ 是距 $g_x$ 最近的中心元，并列任选。记 $Z_G=Z(G)$，$d_Z(g)=d_G(g,Z_G)$。

**定理 1（相对旋转）**　对任意 $x,y$，
$$
 \mathbb E d_Z(g_x)^2\le C/\beta,\qquad
 \Pr(\zeta_x\ne\zeta_y)\le C e^{-c\beta^{1/100}}.                    \tag{2}
$$
更具体地，设 $R=\lceil\beta^{1/3}\rceil$。任意同一步上两两 $\ell^\infty$ 环距至少 $10R$ 的点集 $I$ 均有
$$
   \Pr\{d_Z(g_x)>\beta^{-1/8}\ \text{对所有 }x\in I\}
                  \le \exp(-c\beta^{1/100}|I|).                     \tag{3}
$$
平均包括 $\mathcal A$。不要求对任意事先指定的 $A,B$ 成立。

**定理 2（中性双线）**　取非平凡不可约酉表示 $\pi$，$x\ne y$，$D(h)=\pi(h_x)\otimes\overline{\pi(h_y)}$，$d_D=(\dim\pi)^2$。连续 $k$ 个不同时间步中各点的法向积记为 $P(k)$。置
$$
 F_k(x,y)=\mathbb E\,\frac{1}{d_D}
       \big\|\mathbb E[D(P(k))\mid\mathcal A]\big\|_{\rm HS}^2.
$$
对 $1\le k\le L$，
$$
                   e^{-C k/\beta}\le F_k(x,y)\le e^{-c k/\beta}.
                                                                        \tag{4}
$$
这是先对整段色张量取条件均值再平方。若先对外部空间链积分，颜色方向的相消会改变结论。

证明的关键是使两片中位置相同的小方格同时参与取样。对起片里的四条边作一次同向无穷小转动。在两片间，每个顶点带来的未知法向链差分在这个方向之和为零。余下的响应读出相对伴随旋转。独立小方格的分部积分使读取误差只有平方根量级。在三维空间，结合协变离散拉普拉斯的逆迹，这足以给出 (2) 的 $1/\beta$。

与已有材料的关系见[上轮 C §9](../C-中心与屏蔽.md)、[R1 B 局部标架](../../ym4d-r1/B/局部标架与协变谱.md) 及 Claude 的相邻片分析 §5（未收录）。这里不把 $A,B$ 置成同一背景，也不预设相对旋转近单位、误差服从高斯律、或协变拉普拉斯有体积一致谱底。

## 2　局部积分与两片的公共旋度

### 2.1　小场计价

用[上轮 A 引理 2，式 (5)](../A-时间片.md)，对任意指定的不同面组成的集合 $P$，
$$
         \mathbb E_{\mu_\beta}\exp((\beta/8)\textstyle\sum_{p\in P}s(U_p))
                                                   \le C^{|P|}.      \tag{5}
$$
其条件是周期均偶、$\log\beta$ 不超过顶点数，已满足。由忠实性和紧性，$s$ 与 $d_G(\cdot,1)^2$ 可比。写 $L_p=\sqrt\beta\,d_G(U_p,1)$。固定大小邻域中 $1+\max L_p$ 的任意固定次矩一致有界。给定 $m$ 个互离的此类邻域，若每处至少有一份副本出现 $L_p>K$，概率至多 $(Ce^{-cK^2})^m$，只须把各次事件分给两份后用 Cauchy，再用 (5)。这些计价只对实际边缘使用。

### 2.2　探测方格与标架

在空间三维立方块 $Q$ 中，各边长在 $[R,2R]$。选一批 $12$ 方向的单位方格，根 $r_j$ 按间隔八的方格网分布，离边界至少三步，记个数为 $m\asymp R^3$。每点到某个根在块内的距离至多固定常数。各方格的四条边在 $A,B$ 中均称为私有边，其他空间链称为公共链。由间隔选择，任一私有边可沿第三方向上移一格绕行三步，绕行全用公共链。任意两点可在块内沿公共链用 $O(R)$ 步连起。不同方格的私有边没有公共作用面。块内所有指定方格和下述有界绕行均放在同一步的起末片上。

单独考虑探测方格 $j$。从根依次取到各角点的公共路径，长度有界，例如把沿方格的边换成上述绕行。两片分别沿这些路径平移到根的标架，根本身不动。在此标架下沿方格正向记四条起片私有边为 $U_i$，末片为 $V_i$，$i$ 按模四记，法向链为 $H_i$，$H_0=h_{r_j}$。具体地，起末片根到角点 $i$ 的公共平移为 $a_i,b_i$ 时，
$$
   U_i=a_i A_{i,i+1}a_{i+1}^{-1},\quad
   V_i=b_i B_{i,i+1}b_{i+1}^{-1},\quad H_i=a_i h_i b_i^{-1}.
$$
反向边取逆，面作用不变。取光滑有界的局部对数延拓 $\ell:G\to\mathfrak g$，在单位元固定邻域取对数，稍大邻域外置零。记
$$
      u_j=\tfrac{\sqrt\beta}{2}\sum_{i=0}^3\ell(U_i),\qquad
      v_j=\tfrac{\sqrt\beta}{2}\sum_{i=0}^3\ell(V_i),\qquad
      R_j(h)=\operatorname{Ad}(h_{r_j}).
$$
用 $L_j$ 表示 $1+$ 根附近某固定半径内所有 $L_p$ 的最大值，半径容纳以下所有固定路径的填面。则
$$
  \max_i\{d_G(U_i,1),d_G(V_i,1),d_G(H_i,H_0)\}
                                  \le C L_j/\sqrt\beta .            \tag{6}
$$
前两项来自把短闭路填成有界多个基本面，第三项沿公共路径逐边使用 (1) 中的时间面。求积可用双不变距离的三角不等式。特别 $|u_j|+|v_j|\le C L_j$。同样约定 $L'_j$ 用 $h'$ 所在副本。

### 2.3　分部积分

对 $X\in\mathfrak g$，$D_{j,X}$ 表示在局部标架同时将四条 $U_i$ 变成 $\exp(tX/2)U_i$ 的微分，只动起片私有边。定义 $\xi_j(h)$ 为
$$
       \langle X,\xi_j(h)\rangle=\sqrt\beta\,D_{j,X}\mathscr S .
$$
这个定义用四维全作用。两份副本之差满足
$$
 \xi_j(h)-\xi_j(h')=(R_j(h')-R_j(h))v_j+e_j,\qquad
             |e_j|\le C\beta^{-1/2}(L_j^2+(L'_j)^2).               \tag{7}
$$
事实上除本步时间面外各项完全抵消。每个时间面为 $H_i V_i H_{i+1}^{-1}U_i^{-1}$。写 $\alpha_i=\sqrt\beta\ell(H_iH_0^{-1})$，在 (6) 右侧小于固定常数时，$\sqrt\beta$ 乘该面作用的导数对应的向量等于
$$
  \tfrac12\left(\sqrt\beta\,\ell(U_i)-
       R_j(h)\sqrt\beta\,\ell(V_i)-\alpha_i+\alpha_{i+1}\right)
                                      +O(\beta^{-1/2}L_j^2).
$$
这里 $s(\exp X)=|X|^2/2+O(|X|^3)$，在单位邻域对导数作二阶余项估计。四项相加消去所有 $\alpha_i$，再作副本差得 (7)。若任一副本离开该邻域，$L_j$ 或 $L'_j$ 至少为固定常数倍 $\sqrt\beta$，全局有界导数和有界 $\ell$ 仍给 (7)。

给定起片私有边以外的全部变量，在**单份真实场**上，对不依赖这些边的 $X_j$ 有
$$
    \mathbb E\!\left[\exp\!\left(t\sum_j\langle X_j,\xi_j(h)\rangle\right)
                    \,\middle|\,\text{其余链}\right]
                    \le\exp(C t^2\textstyle\sum_j |X_j|^2).
                                                                        \tag{8}
$$
确实 $D=\sum D_{j,X_j}$ 保持底 Haar，$|D^2\mathscr S|\le C\sum_j|X_j|^2$，这由单面至多四条边及每边至多六个面得到。设 $M(t)$ 为左边，分部积分给 $M'(t)=t\,\mathbb E[D^2\mathscr S\exp(t\sqrt\beta D\mathscr S)\mid\text{其余链}]$。分别用 $D,-D$ 积分即得。本式用于 $h'$ 时只给定该份的其余链。不能同时给定另一个副本再调用本式。

### 2.4　旋度在每个方向有涨落

对任意单位 $b\in\mathfrak g$，在给定除某条末片私有边 $V_0$ 以外全部链后，有
$$
   \Pr\big\{d_G(V_0,1)<c_0,\ |\langle b,v_j\rangle|\le t
                     \,\big|\,\text{其余链}\big\}\le Ct,\qquad 0<t<1. \tag{9}
$$
允许 $b$ 由其余链确定。$c_0$ 固定充分小。证明沿 $V_0\mapsto e^{sb}V_0$ 取一段固定短弧。若弧命中事件，在整段上 $\langle b,\ell(e^{sb}V_0)\rangle$ 的导数至少 $1/2$，所以命中长度 $\le Ct/\sqrt\beta$。条件密度 $p$ 满足 $|(\log p)''|\le C\beta$，沿一阶导非负的一侧取长 $c/\sqrt\beta$ 的子弧，便有 $p(V_0)\le C\sqrt\beta\int_{-c_1}^{c_1}p(e^{sb}V_0)\,ds$。乘事件指标积分，再用 Haar 不变性及上述长度界。方向可按标架转回原链，所用二阶界不变。

在每个方格挑同一位置的一条末片私有边，给定其余链后它们独立。因此 (9) 可以在任意一批探测方格上相乘。它给出下文所需的矩阵下界，完全不需要外场对角化。

## 3　先把相对旋转定位到中心附近

### 3.1　一个块与多个分离块

取 $K=\beta^{1/200}$，$t=\beta^{-1/8}$。在块 $Q$ 选定一个点 $o$。从 $o$ 到各 $r_j$ 选同一组公共路径，沿 $A,B$ 的伴随平移分别记作 $P_j,Q_j$。它们将 $r_j$ 的颜色搬回 $o$。若两份副本在块内及固定厚度邻域的面都有 $L_p\le K$，则
$$
   \|R_j(h)-P_j^{-1}\operatorname{Ad}(h_o)Q_j\|
                    \le C R K/\sqrt\beta                                  \tag{10}
$$
及 $h'$ 的同式成立。沿公共路径将时间面的弦距相加即可，路径上的空间和乐无须接近单位。

写 $b_j=Q_j v_j$，$G_Q=\sum_j b_j b_j^\top$。在上述小场事件上，除了概率 $\le e^{-cm}$ 的例外，
$$
                         G_Q\ge c m I.                              \tag{11}
$$
对固定单位 $b$，令 $t_0>0$ 足够小。若 $\sum|\langle b,b_j\rangle|^2<m t_0^2/2$，至少一半根满足 $|\langle b,b_j\rangle|\le t_0$。小场事件又保证各处 $d_G(V_0,1)<c_0$。只保留这些条件，用 (9) 及子集求和给 $2^m(Ct_0)^{m/2}$。对单位球取网距 $c/K$ 的网，每个 $|b_j|\le CK$，所以网点的下界给全体方向的下界，代价只是 $K$ 的固定次幂。此论证只在交上估计事件，不把条件独立性用于钉住了小场事件的律。

对任意固定 $\varepsilon>0$，在同一小场事件上，除概率 $\le C e^{-c_\varepsilon mt^2/K^2}$ 的例外，
$$
        \left\|\sum_j P_j\,\xi_j(h)\, b_j^\top\right\|
                              \le\varepsilon m t                     \tag{12}
$$
及 $h'$ 的同式都成立。逐个矩阵元用 (8)。权向量只读公共链及末片私有边，范数平方和至多 $CmK^2$，若该界失败则小场事件已失败。两份分别估计。

用 (7) 作差并用 (10)，在 (11) 与两份 (12) 成立时有
$$
 \begin{aligned}
 \|(\operatorname{Ad}(h'_o)-\operatorname{Ad}(h_o))G_Q\|
    &\le 2\varepsilon mt+Cm\beta^{-1/2}(K^3+RK^3),\\
 d_Z(g_o)&\le C'\{\varepsilon t+\beta^{-1/2}(1+R)K^3\}.
 \end{aligned}                                                       \tag{13}
$$
第二步用了 $\ker\operatorname{Ad}=Z_G$，以及李代数上 $\operatorname{ad}$ 单射和紧性。因 $-1/2+1/3+3/200<-1/8$，取 $\varepsilon$ 充分小便得 $d_Z(g_o)\le t$。

对 (3) 每个点各取一个以其为中心、边长约 $R$ 的块。若全部点失败，则每块至少有以下一种情形。

1. 某一份有 $L_p>K$。给定 $k$ 个块要求此类失败，按 (5) 的计价及每块 $O(R^3)$ 种见证，概率至多 $(CR^3 e^{-cK^2})^k$。
2. 小场成立，(11) 失败。给定 $k$ 块重复上述方向和子集选择，所有挑出的末片私有边可以同时条件积分，给 $\exp(-cmk)$，这里 $m$ 取各块根数的最小值。
3. 小场成立，某一份 (12) 失败。同一副本同一批块可在 (8) 中同时测试，也可给定所有起片私有边以外的链后，按块独立积分。给定 $k$ 块同一副本失败，概率至多 $(Ce^{-c_\varepsilon mt^2/K^2})^k$。

在两份的选择也指定后，取出现次数最多的一类，至少占五分之一。对失效类型求和即得 (3)，因为 $m\asymp\beta$。即使只看一个点，此处也已用到三维切片里有 $R^3$ 个探测方格。

### 3.2　中心元的一致性

称一点坏，若 $d_Z(g_x)>t$，或其任一邻边在两份中至少一份的时间面 $L_p>K$。相邻好点的中心元必相等。事实上
$$
             T'_e=g_x T_e A_e g_y^{-1}A_e^{-1}
$$
使 $\zeta_x\zeta_y^{-1}$ 离单位元至多 $2t+2K/\sqrt\beta$，中心有限。对两两距离至少 $10R$ 的一批点，由 (3) 和 (5) 分配坏因，联合坏概率仍至多 $e^{-c K^2|I|}$。

任取一个二维空间坐标平面。每轴按长度 $R$ 至 $2R$ 划成 $N=\lfloor n/R\rfloor$ 段，形成 $N^2$ 个矩形。含坏点的矩形称为坏格。给定 $l$ 个不同格，可选出 $c l$ 个两两相隔至少 $10R$ 的格，再逐格对 $O(R^2)$ 个见证点求和。因此这 $l$ 个格联合坏的概率至多 $e^{-c K^2 l}$。

若两指定点所在格均好且没有好格近邻路径连接，取第一点所在的好格连通分量。其边界的对偶边组成偶度图，分解为简单回路。连接两点所在格的任一原格路与该边界相交奇数次，故至少一个对偶回路与该路相交奇数次。长度 $l<N$ 的这种回路在环面上围出一个圆盘，盘内含两端之一，数目至多 $C l^2 4^l$，因为可从距端点 $O(l)$ 之内起步。$l\ge N$ 时用 $N^2\le l^2$ 也有同一计数。沿回路每条边至少一侧为坏格，至少有 $l/4$ 个不同坏格，选择相邻侧的代价至多 $2^l$。求和并加两端为坏的概率，得到两点中心元不一致的概率 $\le C e^{-cK^2}$。任意空间两点可沿三个坐标段连接，每段都在一张这样的平面内。这就证明了 (2) 的第二式。

## 4　由协变梯度估计非低频部分

取光滑有界 $q:G\to\mathfrak g$，在各中心元的互离固定小邻域令 $q(g)=\log(g\zeta^{-1})$，稍大邻域外令它为零。记 $q_x=q(g_x)$，$q$ 也表示整个向量。空间片大小 $M=n^3$。在这片取
$$
  (D_A f)_e=f_x-\operatorname{Ad}(A_e)f_y,\qquad
   \mathcal L=D_A^*D_A,\quad G_\rho=(\mathcal L+\rho_0^2 I)^{-1},
               \quad \rho_0=1/R .
$$
这里下标 $\rho$ 只标记有质量的逆，不改变表示。记
$$
       \mathcal E(q)=\langle q,(I-\rho_0^2G_\rho)q\rangle .
$$

**引理 3**　有
$$
        \mathbb E\mathcal E(q)
               \le CM/\beta+o(1)\,\mathbb E\|q\|_2^2 ,              \tag{14}
$$
其中 $o(1)$ 对 $L,n$ 一致。

**证明**　记 $c(T)$ 为 $s$ 的左乘梯度，以单位元处的李代数为值。因 $s$ 为类函数，右乘梯度相同。在 (1) 中对 $h$ 各点左乘微分，作用梯度为 $D_A^*c(T)$。有
$$
          c(T')-c(T)=D_A q+\eta,\qquad
 \mathbb E\|\eta\|_2^2\le
       C(K^2/\beta)\mathbb E\|q\|_2^2+C M e^{-cK^2}.                \tag{15}
$$
只需证两端好的单边估计。记 $X=q_x,\ Y=\operatorname{Ad}(A_e)q_y$。此时 $T'=e^X T e^{-Y}$。函数 $c(e^X T e^{-Y})-c(T)-(X-Y)$ 在 $T=1$ 时沿 $X=Y$ 为零，且在 $X=Y=0$ 的一阶导数为零。把 $T$ 移回单位元的额外误差至多 $C d_G(T,1)(|X|+|Y|)$，由混合导数有界。故余项为
$$
           O\big((|X-Y|+d_G(T,1))(|X|+|Y|)\big).
$$
又 $|X-Y|\le C(d_G(T,1)+d_G(T',1))$，由对数局部 Lipschitz 性得到。坏点处余项有界，按上一节计价。这证 (15)。

给定 $\mathcal A$，分别在 $h',h$ 上对相同的向量场 $G_\rho q$ 作分部积分并相减。各点 $q_x$ 只依赖本点的两变量且导数有界，$G_\rho$ 与两者无关。因此
$$
 \mathbb E\langle D_A G_\rho q, c(T')-c(T)\rangle
                    \le (C/\beta)\,\mathbb E\operatorname{Tr}G_\rho .
$$
迹至多 $CM$。事实上，协变热核的每个块范数不超过对应标量热核，由随机游走展开逐条路径丢掉正交平移即可。标量热核在三维环面对角上至多 $C((1+s)^{-1/2}+1/n)^3$，对各轴求和 $\exp(-4s\sin^2(\pi j/n))/n$ 即见。乘 $e^{-s/R^2}$ 在正半轴积分，用 $R\le n$ 得到迹界。最后用 $\|D_A G_\rho\|\le R/2$ 和 (15)。误差至多
$$
 C R K\beta^{-1/2}\mathbb E\|q\|_2^2
      + C R M e^{-cK^2},
$$
其中用到 $q$ 有界。因 $R K/\sqrt\beta\to0$，(14) 得证。

**改成只读公共链的局部低频投影**　将整个空间片分成边长 $R$ 至 $2R$ 的块。在每块作第 2 节的选择，把每条起片私有边替换为公共三步绕行的乘积，得 $\widetilde A$。用块内边作 Neumann 型协变拉普拉斯
$$
 \mathcal L_Q=D_{\widetilde A,Q}^*D_{\widetilde A,Q},\qquad
             \Pi_Q=\mathbf1_{[0,R^{-2}]}(\mathcal L_Q).
$$
对任意 $u$，沿绕行路望远相消并用有界重数，给
$\sum_Q\|D_{\widetilde A,Q}u\|^2\le C\|D_Au\|^2$。又有
$$
 \mathcal E(q)=\min_u\{\|q-u\|^2+R^2\|D_Au\|^2\}.
$$
因此记 $q_Q^\perp=(I-\Pi_Q)q|_Q$，则
$$
                \sum_Q\|q_Q^\perp\|^2\le C\,\mathcal E(q).          \tag{16}
$$
确实在单块的变分式中，每个大于 $R^{-2}$ 的谱方向付出至少其平方的一半。这一步没有在原格分部积分时删去跨块边。

还将使用
$$
    \dim\operatorname{ran}\Pi_Q\le C,\qquad
    \|a\|_\infty\le C m^{-1/2}\|a\|_2\quad(a\in\operatorname{ran}\Pi_Q).
                                                                        \tag{17}
$$
在 $s=R^2$ 时用 $\Pi_Q\le e\exp(-s\mathcal L_Q)$ 及同样的热核支配。标量 Neumann 区间长 $l$，特征值 $4\sin^2(\pi j/(2l))$，$0\le j<l$，归一化余弦特征向量的分量至多 $\sqrt{2/l}$。三个区间相乘给对角 $C/R^3$，先取迹再用投影的点值范数即得。非正则边界点的热核支配可在 $I-\mathcal L_Q/6$ 上逐次展开，该核的对角为非负的停留权。

## 5　在低频部分利用非交换性

**引理 4**　对每个块 $Q$，
$$
 \mathbb E\|\Pi_Q q\|^2
      \le C(1+m/\beta)+ C\,\mathbb E\|q_Q^\perp\|^2
                                 +o(1)\,\mathbb E\|q|_Q\|^2 .       \tag{18}
$$
式中 $\Pi_Q q$ 均先限制到块。以下给出证明。

### 5.1　采样的二次型

从块内一点 $o$ 取第 3 节所用的路径。对 $H\in\operatorname{Ad}G$，写
$$
     w_j(H)=P_j^{-1}H Q_j v_j,\qquad
     \mathcal B_H(a,b)=\sum_j
           \langle [a(r_j),w_j(H)], [b(r_j),w_j(H)]\rangle .
$$
除了概率 $\le C e^{-cK^2}$ 的事件，同时有
$$
 \begin{split}
 &\sum_j(L_j^4+(L'_j)^4)\le C m,\\
 &\inf_{H\in\operatorname{Ad}G}\mathcal B_H(a,a)\ge c\|a\|^2
                                       \quad(a\in\operatorname{ran}\Pi_Q).
 \end{split}                                                         \tag{19}
$$
第一式的详细计价如下。对任意指定的 $l$ 个根同时要求 $L_j^2>u$，从相应邻域中先取出固定比例互离者，再用 (5)，概率至多 $\exp(Cl-cul)$。记 $L_{(l)}$ 为降序第 $l$ 大的量，对子集求和可见，除概率 $C e^{-c m^{1/4}}$ 的事件，所有 $l$ 同时满足
$$
       L_{(l)}^2\le C'\{\log(em/l)+m^{1/4}/l\}.
$$
平方求和并对另一副本同做，得第一式。

证明第二式，先给定公共空间链，故 $\Pi_Q,P_j,Q_j$ 固定。对任意 $\Pi_Q$ 像中的单位向量 $a$，有
$$
                   \sum_j|a(r_j)|^2\ge c .
$$
把每点按块内有界长路径分配给最近根，用正交平移的等距性，得 $1\le C\sum_j|a(r_j)|^2+C\|D_{\widetilde A,Q}a\|^2$，最后一项至多 $CR^{-2}$。结合 (17)，至少 $c m$ 个根有 $|a(r_j)|\ge c/\sqrt m$。在这些根上，$\|\operatorname{ad}(a(r_j))\|_{\rm op}\ge c|a(r_j)|$，因为李代数中心为零。故对任意固定 $H$，线性映射 $v_j\mapsto [a(r_j),P_j^{-1}H Q_j v_j]$ 有一个奇异值至少为 $c/\sqrt m$。用 (9) 对相应右奇异方向估计，正如 (11) 的证明，除 $e^{-cm}$ 的概率，在小场事件上至少一半选中根的括号长度 $\ge c'/\sqrt m$。这里 $c'$ 可选得充分小。对 $H$ 及 $a$ 的单位球分别取固定小网。用第一式和 (17)，从低频单位球到括号向量列的算子范数有界，对 $H$ 的 Lipschitz 常数亦有界。由 (17) 网点总数有与块大小无关的上界。计入小场事件本身失败的概率，得到 (19)。若低频空间为零，该断言为空。

### 5.2　用同一组测试比较两个副本

取 $\operatorname{ran}\Pi_Q$ 的任一可测实正交单位基 $a$，逐个使用，选择只依赖公共链。设 $E$ 遍历 $\operatorname{End}(\mathfrak g)$ 的一组固定标准正交基。取
$$
             X_j(a,E)=[a(r_j),P_j^{-1}E Q_j v_j].
$$
这些向量不依赖起片私有边。由 (8) 的二阶矩、(17)、(6) 和 (5)，
$$
        \mathbb E\left|\sum_j\langle X_j(a,E),\xi_j(h)\rangle\right|^2
                              \le C\,\mathbb E m^{-1}\sum_j|v_j|^2\le C .
$$
对 $h'$ 也成立。因此对块上的随机变量
$$
 Z_Q=\sup_{\substack{H\in\operatorname{Ad}G,\ a\in\operatorname{ran}\Pi_Q\\
                      \|a\|\le1}}
       \left|\sum_j\langle [a(r_j),w_j(H)],(R_j(h')-R_j(h))v_j\rangle\right|
$$
有
$$
                        \mathbb E Z_Q^2\le C(1+m/\beta).            \tag{20}
$$
的确，先将 (7) 中的两组 $\xi_j$ 对上述有限个基逐项估计，取上确界只付固定维数。余项至多
$C m^{-1/2}\beta^{-1/2}\sum_j |v_j|(L_j^2+(L'_j)^2)$，由固定六阶矩及 Cauchy 估得其平方均值 $\le Cm/\beta$。特别地，下面可以在 (20) 估完后选 $H=\operatorname{Ad}(h_o)$。取 $h'$ 的条件积分时未把 $h_o$ 当作给定量。

在 (19)、块内两份小场、所有根 $d_Z(g_{r_j})\le t$ 成立时，令 $H=\operatorname{Ad}(h_o)$。由 (10) 和 $\operatorname{Ad}(g_{r_j})=\exp(\operatorname{ad}q_{r_j})$ 得
$$
 \left|(R_j(h')-R_j(h))v_j-[q_{r_j},w_j(H)]\right|
       \le C(t+RK/\sqrt\beta)\,|q_{r_j}|\,|v_j|.
$$
在低频单位球上 $\sum_j |a(r_j)|^2 |v_j|^4\le C$，由 (17)、(19) 可见。故在该球上
$$
   |\mathcal B_H(a,q)|\le Z_Q+C(t+RK/\sqrt\beta)\|q|_Q\|,
      \qquad |\mathcal B_H(a,q_Q^\perp)|\le C\|q_Q^\perp\|.
$$
取 $a$ 沿着 $\Pi_Q q$ 的方向，若该向量为零则无需估计。由 (19) 的下界，
$$
    c\|\Pi_Qq\|\le Z_Q+C\|q_Q^\perp\|+o(1)\|q|_Q\|.
$$
所需事件的补集按 (3)、(5)、(19) 概率至多 $C e^{-c K^2}$。在该补集直接用 $\|q|_Q\|^2\le Cm$。平方平均结合 (20) 即证 (18)。

**定理 1 的收尾**　因 $m\asymp R^3\asymp\beta$，将 (18) 对块求和并用 (16)、(14) 得
$$
  \mathbb E\|q\|^2\le CM/\beta+o(1)\,\mathbb E\|q\|^2.
$$
吸收后由原双副本律的平移不变性，各点均有 $\mathbb E|q_x|^2\le C/\beta$。离开固定对数小邻域的概率由 (3) 控制，故 $d_Z(g_x)$ 也有相同二阶界，(2) 得证。

这里空间维数三使拉普拉斯逆的归一化迹有界，又使长度 $\beta^{1/3}$ 的块中有约 $\beta$ 个探测方格，同时 $RK\ll\sqrt\beta$。非交换性实质用于 (13) 和 (19)。若有连续中心，上述旋度不能辨认沿连续中心的转动。

## 6　任意步数的双线定理

记 $K(A,B)=\mathbb E[D(h)\mid A,B]$。中心共同转动在 $D$ 中消失。由双副本和定理 1，
$$
    1-F_1=\frac1{2d_D}\mathbb E\|D(h)-D(h')\|_{\rm HS}^2
                                  \le C/\beta.                      \tag{21}
$$
确实在 $\zeta_x=\zeta_y$ 上利用有限维酉表示的 Lipschitz 性，另一事件付常数。另一方面给定除 $h_x$ 外所有法向链，单点得分的 Gram 矩阵至多 $6\beta I$，因为每点仅六个邻边且每项沿单位左乘的二阶导数至多一。对任意单位向量 $u$，置 $v=\mathbb E[\pi(h_x)u\mid\text{其余}]$。分部积分及 Bessel 不等式给 $C_2(\pi)|v|^2\le6\beta(1-|v|^2)$，$C_2(\pi)>0$ 为 Casimir。详见[上轮 C 命题 6](../C-中心与屏蔽.md)。于是
$$
           \|K(A,B)\|\le (1+C_2(\pi)/(6\beta))^{-1/2}
$$
对所有 $A,B$ 成立。各步条件独立，直接相乘得 (4) 上界。这里逐次只动一点，故不要求 $x,y$ 非近邻。

**为何下界也能传到任意 $k$**　令 $T(A,B)$ 为真实正转移核，空间面权均分在两端，包含法向链的积分。取 $V$ 为 $D$ 的表示空间，定义
$$
   \mathcal R(A,B)=T(A,B)\,K(A,B)\otimes\overline{K(A,B)},\qquad
   Jf(A)= f(A)\,d_D^{-1/2}\textstyle\sum_{\alpha}e_\alpha\otimes\bar e_\alpha .
$$
这里 $J:L^2(dA)\to L^2(dA)\otimes V\otimes\bar V$ 是等距嵌入。交换 $A,B$ 并令 $h\mapsto h^{-1}$ 得 $K(B,A)=K(A,B)^*$，故 $\mathcal R$ 为自伴 Hilbert–Schmidt 算子，无须半正定。环积分给
$$
     F_k=\frac{\operatorname{Tr}(T^{L-k}J^*\mathcal R^k J)}
                       {\operatorname{Tr}T^L}.                     \tag{22}
$$
取 $T$ 的正本征值 $\lambda_i$ 和相应单位正交本征向量 $u_i$。以 $\lambda_i^L/\operatorname{Tr}T^L$ 抽 $i$，再按 $\mathcal R$ 在 $Ju_i$ 上的谱律抽 $s$。实变量 $s/\lambda_i$ 的一阶矩为 $F_1$，每个偶数 $k<L$ 的矩为 $F_k$，$k=L$ 时该矩至多 $F_L$，差额来自 $\ker T$ 在半正算子 $J^*\mathcal R^L J$ 上的迹。故偶数 $k$ 时 $F_k\ge F_1^k$。对奇数 $k$，固定所有空间链后多乘一步压缩不增加 Hilbert–Schmidt 范数，故 $F_k\ge F_{k+1}\ge F_1^{k+1}$。结合 (21) 即证定理 2。

**扩展**　对任意固定有限个不同端点的张量积，每点一个不可约表示，各中心特征标的乘积为一且至少有一非平凡表示，同一证明给 (4)，常数可依赖端点个数和表示，与彼此距离无关。特别包括单个在中心平凡的非平凡表示。若总中心荷非零，(1) 在全局 $h_x\mapsto z h_x$ 下不变，$K$ 当场为零。

## 7　中性管的真实自由能

以下使用 §1 的环面与记号，只另引 §2 的 (5)，不使用定理 1、2。取
$$
      b=\lfloor\beta^{1/12}\rfloor,\qquad
      G_3(z)=\int_{[-\pi,\pi]^3}
          \frac{e^{ip\cdot z}}{4\sum_{\nu=1}^3\sin^2(p_\nu/2)}
                                          \frac{d^3p}{(2\pi)^3}.
$$
$G_3$ 是边权一的正拉普拉斯 $-\Delta$ 的无限格格林函数。考察固定个数 $s$ 个不同静态端点 $x_i$，均在一个边长至多 $b$ 的空间块中，按短提升计算距离。酉表示 $\pi_i$ 固定，空间 $V=\bigotimes_i V_i$，$D(h)=\bigotimes_i\pi_i(h_{x_i})$。取 $\mathfrak g$ 正交单位基 $X_a$，令 $Q_i^a=i\,d\pi_i(X_a)$ 作用在第 $i$ 因子。定义厄米矩阵及其最小特征值
$$
   \mathcal V=\frac12\sum_{i,j,a}G_3(x_i-x_j)Q_i^a Q_j^a,\qquad
                           \lambda=\min\operatorname{spec}\mathcal V .
                                                                        \tag{23}
$$
因 $G_3$ 正定，$\mathcal V\ge0$。其范数有与 $\beta$ 和位置无关的常数上界。下文所有常数允许依赖这组固定表示。

片函数 $F(A)\in V$ 取规范协变，即 $F(A^g)=D(g)F(A)$，其中 $A^g_{xy}=g_x A_{xy}g_y^{-1}$。设
$$
        W_k(F)=\mathbb E\langle F(A_0),D(P(k))F(A_k)\rangle .
$$
令 $o=x_1$，取在同一边长 $O(b)$ 的块内从各 $x_i$ 到 $o$ 的固定长度 $\le C b$ 的路径 $\gamma_i$。对在对角群下不变的单位向量 $u$ 取
$$
                   F_u(A)=\bigotimes_i\pi_i(A_{\gamma_i})\,u .
$$
路径可以按坐标依次行走，允许有些边被多条路径共用。

**定理 5（多源）**　若 $\mathcal V$ 的最小特征空间中有对角群不变的单位向量 $v$，且 $|\langle u,v\rangle|\ge q>0$，则对 $\beta\le k\le L$，
$$
     \boxed{\qquad
       \lambda-\frac{C}{b}\ \le\ -\frac{\beta}{k}\log W_k(F_u)
                 \ \le\ \lambda+\frac{C_q}{b}+C_q\frac{\beta}{k}.
            \qquad}                                                   \tag{24}
$$
左界对任意模长至多一的片函数都给 $W_k(F)\le\exp[-(\lambda-C/b)k/\beta]$，只要 $1\le k\le L$。右界中的 $\beta/k$ 是把试探向量换回指定端点路径时付出的代价。证明分别使用法向链的多点分部积分、对切向链的正核混合导数，以及同一个环上的正谱。

### 7.1　原环的矩表示

记 $M(A)$ 为片内面权的平方根。在时间规范下，令
$$
   p(A,C)=\exp\!\left[-\beta\sum_e s(C_e A_e^{-1})\right],\qquad
   T_\circ(A,C)=M(A)p(A,C)M(C).
$$
用片 Haar 为基准。这个核正定，由实化酉表示矩阵的 Gram 核作指数展开即得。积分法向链得到
$$
   T(A,B)=\int T_\circ(A,B^h)\,dh,\qquad
   T_D(A,B)=\int T_\circ(A,B^h)D(h)\,dh=T(A,B)K(A,B).
$$
二者均半正定，因为 $T_\circ$ 与同步规范作用交换，第二个算子是 $T_\circ\otimes I_V$ 乘酉表示 $f(A)\mapsto D(h)f(A^{h^{-1}})$ 的群平均正交投影。$K$ 为 (1) 中 $D$ 的条件均值。用 $J_F f(A)=F(A)f(A)$，则
$$
        W_k(F)=\frac{\operatorname{Tr}(T^{L-k}J_F^*T_D^k J_F)}
                         {\operatorname{Tr}T^L}\ge0.                \tag{25}
$$
在直和 $\bigoplus_{j:\tau_j>0}(L^2(dA)\otimes V)$ 上定义
$$
    X=\bigoplus_j T_D/\tau_j,\qquad
    \psi_F=\left(\frac{\tau_j^{L/2}}{\sqrt{\operatorname{Tr}T^L}}
                          J_F u_j\right)_j ,
$$
其中 $(\tau_j,u_j)$ 为 $T$ 的正本征对。由 (25)
$$
 \|\psi_F\|^2=\mathbb E\|F(A)\|^2,\qquad
      \langle\psi_F,X^k\psi_F\rangle\le W_k(F)
              \quad(1\le k\le L),
                                                                    \tag{26}
$$
对 $k<L$ 取等。左边按非负谱的矩解释，$k=L$ 时可多出 $\ker T$ 的非负贡献。这里和 §6 的双副本核不同，$T_D$ 本身已经是正的单份带源转移。

### 7.2　格林函数的局部近似

用到
$$
 G_3(z)=\frac{1}{4\pi|z|}+O((1+|z|)^{-2})\quad (z\ne0),\qquad
                   |\nabla G_3(z)|\le C(1+|z|)^{-2}.               \tag{27}
$$
从积分中减去 $\chi(p)/|p|^2$，其中 $\chi$ 为原点附近取一的径向光滑内截断。余项在零附近的 $j$ 阶导数为 $O(|p|^{-j})$，前两阶可积，两次分部积分即给余项。首项的径向积分为 $(2\pi^2 |z|)^{-1}\int_0^\infty\chi(t)\sin(t|z|)\,dt/t$，给所列主项，余项对任意固定阶都是快速下降的。再取一次格差得第二式。$G_3(z)>0$ 可由标量随机游走展开看出。

取包含上述端点且离各端点有至少 $2b$ 边界余量的边长 $O(b)$ 立方块 $\Lambda$。由 (27) 和最大值原理，Dirichlet 逆 $G_\Lambda$ 在端点对上与 $G_3$ 相差至多 $C/b$。Dirichlet 约定为块外延零，能量含出块边。以后按需以固定倍数扩大 $\Lambda$。

## 8　法向积分给自由能下界

给定 $\mathcal A$ 及一个时间步。令 $\delta=\beta^{-1/2}\log\beta$。要求该步起片在 $\Lambda$ 内全部空间面的 $d_G(U_p,1)\le\delta$，以及
$$
     \mathbb E\left[\max_{e:\ e\text{ 触及 }\Lambda}
                   d_G(T_e,1)\,\middle|\,\mathcal A\right]\le 2\delta .
                                                                    \tag{28}
$$
称满足两条件的步为好步。对指定的 $l$ 个不同时间步，全部非好步的概率至多
$$
                       \varepsilon_\beta^l,\qquad
            \varepsilon_\beta=C b^3\delta^{-1}e^{-c(\log\beta)^2}.   \tag{29}
$$
若 (28) 失败，该步至少有 $c\delta$ 的后验概率出现一个时间面超过 $\delta$，用距离的有界性即可。给定全部切向链，不同步的这些事件独立。要求一批起片有坏空间面，余下一批 (28) 失败，先乘入对应的时间面事件，付出每步 $(c\delta)^{-1}$。回到原场后每个时间步有 $O(b^3)$ 种见证，不同步面都不同，用 (5) 即得 (29)。

在好步的 $\Lambda$ 内，将起片沿坐标依次走的树作规范变换。任一内边在此规范下距单位元至多 $Cb\delta$，因为在两根坐标路径之间把一步横穿其余方向只需 $O(b)$ 个面。$K$ 的算子范数在此变换下不变。取任意实李代数值方向 $a_z$，支撑在 $\Lambda$，$D_a$ 为 $h_z\mapsto e^{t a_z}h_z$ 的生成元。令 $S_h=\sum_e s(T_e)$。有
$$
 \begin{split}
  \mathbb E[(\beta D_a S_h)^2\mid\mathcal A]
   &=\beta\,\mathbb E[D_a^2 S_h\mid\mathcal A]\\
   &\le\beta (1+C b^3\delta)\sum_{e=(z,w)}|a_z-a_w|^2 .
 \end{split}                                                         \tag{30}
$$
在 $T_e=1$，边的 Hessian 为 $|a_z-\operatorname{Ad}(A_e)a_w|^2$。内边换成普通差分并计入 $T_e$ 的误差，每边至多 $C(b\delta+d_G(T_e,1))(|a_z|^2+|a_w|^2)$。出块边有一端为零，不需控制 $A_e$。取条件均值，再用延零后的 Dirichlet Poincaré 不等式 $\|a\|^2\le Cb^2\|\nabla a\|^2$，得 (30)。

取 $V$ 中任意单位向量 $u_0$，$w=K(A,B)u_0$。对 $D(h)u_0$ 分部积分，
$$
       \left(\sum_i d\pi_i(a_{x_i})\right)w
         =\mathbb E[(D(h)u_0-w)\,\beta D_a S_h\mid\mathcal A].
$$
在 Dirichlet 能量内积下对 $a$ 取正交单位基，用 (30) 的 Gram 上界得
$$
   2\langle w,\mathcal V_\Lambda w\rangle
             \le\beta(1+C b^3\delta)(1-\|w\|^2),                    \tag{31}
$$
其中 $\mathcal V_\Lambda$ 把 (23) 内的核换成 $G_\Lambda$。这是因为标量基 $\phi_\nu$ 满足 $\sum_\nu\phi_\nu(x)\phi_\nu(y)=G_\Lambda(x,y)$。用 §7.2、$b^3\delta=O(1/b)$ 及 $\lambda$ 有界，得到每个好步
$$
             \|K(A,B)\|\le \exp[-(\lambda-C/b)/\beta].
$$
其余步用一。对 $k$ 步积，按非好步指示函数展开并用 (29)，右边至多再乘 $(1+C\varepsilon_\beta/\beta)^k$，增大常数 $C$ 后可吸收。结合 $\|F\|_\infty\le1$ 及条件独立，证得 (24) 左界。这里允许任意多个非好步，不需要整条管的每步同时为好。

## 9　切向链的混合导数不等式

**引理 6**　沿单步取 $C=B^h$，于是 $T_e=C_e A_e^{-1}$。记 $c(T_e)$ 为 $s$ 的左乘梯度。对任意光滑有限维向量函数 $F$，写
$$
       Y_A=D_{c(T)}F(A),\qquad Y_C=D_{c(T)}F(C)
$$
表示在两个片上分别沿相同的逐边左乘方向取一阶导，取导时方向固定。在真实原环上有
$$
       \beta\,\mathbb E\operatorname{Re}\langle Y_A,Y_C\rangle
                       \le \mathbb E\|\nabla F(A)\|_{\rm HS}^2 .      \tag{32}
$$
右边是全部空间边及全部正交颜色方向的导数模方和的期望。这里不要求 $F$ 规范协变。

**证明**　积分其余层，并用 $T^{L-1}$ 两端分别规范不变，得到 $(A,C)$ 的联合密度正比于
$$
              p(A,C)\,M(A)T^{L-1}(C,A)M(C).
$$
第二因子为实正定核，$p$ 也正定。任取逐边方向 $X(A)$，将 $p$ 在两端分别沿 $X(A),X(C)$ 作混合一阶导，所得仍是正定核。事实上先对两端同时作相同规则的有限差分，再取极限。将它与第二因子逐点相乘并对两片积分，所得非负。

具体地，令 $X=X(A)$，$Z=X(C)$，对 $p$ 先在起片沿 $X$ 求导，再在末片沿 $Z$ 求导，除以 $p$ 得
$$
 \frac{\beta}{d}\sum_e\operatorname{ReTr}\big(
          d\rho(Z_e)\rho(T_e)d\rho(X_e)^*\big)
     -\beta^2\left(\sum_e\langle c(T_e),X_e\rangle\right)
              \left(\sum_e\langle c(T_e),Z_e\rangle\right).
$$
第一项至多 $\tfrac{\beta}{2}\sum_e(|X_e|^2+|Z_e|^2)$。两端边缘相同。对 $F$ 的每个实坐标取其梯度作 $X(\cdot)$，把所得不等式相加即为 (32)。复向量用实化。证毕。

对规范协变 $F$ 写 $\Delta F=F(C)-F(A)$，则
$$
   2\{\mathbb E\|F(A)\|^2-W_1(F)\}=\mathbb E\|\Delta F\|^2 .        \tag{33}
$$
若 $F$ 是若干路径张量乘单位向量的概率平均，令 $N$ 为所抽路径的总边数，路径分布与场独立，用 $\mathbb E_{\rm path}$ 表示这种平均。则
$$
 \|\Delta F-Y_A\|_{L^2}+\|\Delta F-Y_C\|_{L^2}
                      \le C\beta^{-1}\mathbb E_{\rm path}N^2.       \tag{34}
$$
确实对每条边取最短对数 $t_e$ 使 $e^{t_e}=T_e$，有 $|t_e-c(T_e)|\le C|t_e|^2$，在单位元附近用 Taylor，远处用紧性。沿逐边 $e^{s t_e}A_e$ 的路径对矩阵乘积微分两次，余项连同一阶替换误差至多 $C(\sum_{e\text{ 出现}}|t_e|)^2$，按出现重数计。这是各因子酉及表示导数有界的直接结果。由 (5) 每个 $|t_e|$ 的 $L^4$ 范数 $\le C/\sqrt\beta$。逐项用 Minkowski 再对路径平均得 (34)。

设 $B_F=\sqrt\beta\|\Delta F\|_{L^2}$，$d_F=C\beta^{-1/2}\mathbb E_{\rm path}N^2$。从 (32)–(34) 有
$$
         B_F^2\le\mathbb E\|\nabla F(A)\|_{\rm HS}^2
                                         +2d_FB_F+d_F^2.            \tag{35}
$$
因此只要能把几条端点路径摊成电流能量最小的分布，又能控制路径长度，就有与 §8 对应的反向估计。这个不等式用的是切向变量真实联合律的正核，两份端点的颜色可以相消。

## 10　构造接近最优的路径态

### 10.1　有限盒的单位电流

边流用每条无向边取一次方向，内积为 $\ell^2$ 内积，电势梯度取 $f(z)-f(w)$，散度取流出减流入。在 $\Lambda$ 上只保留内边，令 $j_i$ 为散度 $\delta_{x_i}-\delta_o$ 的最小能量流，若 $x_i=o$ 则为零。令
$$
 j_i^\infty=\nabla\{G_3(\cdot-x_i)-G_3(\cdot-o)\}.
$$
将 $j_i$ 延零到无限格，有
$$
 \|j_i-j_i^\infty\|_2^2\le C/b,\qquad
  \langle j_i,j_l\rangle =
   G_3(x_i-x_l)-G_3(x_i-o)-G_3(o-x_l)+G_3(0)+O(1/b).               \tag{36}
$$
为证第一式，先把 $j_i^\infty$ 乘边截断，离源和汇小于 $b$ 时取一，块边界附近为零，相邻值之差 $\le C/b$，仅在离两点均至少 $b$ 的地方变化。由 (27)，截掉部分平方范数至多 $C/b$，造成的散度误差在过渡层逐点至多 $C/b^3$ 且总和为零。用块内的 Neumann 逆解该散度，修正梯度流的平方范数至多 $Cb^2\cdot C b^{-3}=C/b$，用到边长 $O(b)$ 的普通 Poincaré 界。修正后的流与无限流之差无散度，和每个 $j_l^\infty$ 正交。可直接对有限支撑流求和分部，再以 (27) 对无穷流作边界极限，或用 Fourier 恒等式。最小化即得第一式，正交性还使第二式的误差为 $O(1/b)$。

有限最小流是势的梯度，按非零流方向定向后势严格下降，故无有向圈。依次从源到汇抽取一条正流路径并扣去线上最小流量，能分解成简单路径的概率平均。每条路径长度 $\le Cb^3$，平均长度为 $\sum_e|j_i(e)|\le C b^{3/2}$。零流用空路径。将各 $i$ 的路径独立抽取，总长度 $N$ 满足
$$
     N\le Cb^3,\quad
     \mathbb E_{\rm path} N\le C b^{3/2},\quad
     \mathbb E_{\rm path} N^2\le C b^{9/2},\quad
     \mathbb E_{\rm path} N^{3/2}\le C b^3 .                         \tag{37}
$$

### 10.2　颜色矩阵与真实梯度

取 (24) 假设的最小特征向量 $v$，定义
$$
      F(A)=\mathbb E_{\rm path}\left[\left(\bigotimes_i
                   \pi_i(A_{\gamma_i})\right)v\right] ,
$$
其中 $\gamma_i$ 现在指刚抽到的路径。因 $v$ 对角不变，$F$ 规范协变，$\|F\|_\infty\le1$。在全平坦单位场处直接求导得
$$
 \|\nabla F(I)\|_{\rm HS}^2
      =\sum_{e,a}\left\|\sum_i j_i(e)Q_i^a v\right\|^2
      =2\lambda+O(1/b).                                             \tag{38}
$$
由 (36)，带根 $o$ 的各项都因 $\sum_i Q_i^a v=0$ 消去。

在实际起片上仍沿坐标树作规范变换，记结果为 $\widehat A$。对块内任意边，
$$
             \|d_G(\widehat A_e,1)\|_{L^2}\le C b/\sqrt\beta .
$$
与 §8 相同，只需至多 $Cb$ 个面，此处用 (5) 逐项取二阶矩。规范协变性使 $\|F\|$ 及全梯度的 Hilbert–Schmidt 范数逐构型不变。求导指在变换后的点计算原函数的梯度，不对选择标架的规则求导。对给定路径族，函数值与在单位场的值相差至多 $C\sum_{e\text{ 出现}}d_G(\widehat A_e,1)$。每个有导数的边每种颜色也有同一界，因为每条边至多在每条简单路径中出现一次，端点个数固定。梯度合并再乘 $C\sqrt N$ 即可。因此 (37) 给
$$
 \begin{aligned}
  \|F(\widehat A)-v\|_{L^2}
                &\le C b^{5/2}/\sqrt\beta,\\
  \|\nabla F(\widehat A)-\nabla F(I)\|_{L^2({\rm HS})}
                &\le C b^4/\sqrt\beta .
 \end{aligned}                                                       \tag{39}
$$
对指定端点函数 $F_u$，第一式右侧可换成 $Cb^2/\sqrt\beta$。特别地 $\|\psi_F\|^2=1+O(1/b)$ 且 $|\langle\psi_{F_u},\psi_F\rangle|\ge q/2$。

由 $b\le\beta^{1/12}$，(37) 使 $d_F\le C b^{9/2}/\sqrt\beta\le C/b$。用 (35)、(38)、(39) 先得 $B_F$ 有界，再得 $B_F^2\le2\lambda+C/b$。代入 (33) 和 (26) 即
$$
          \frac{\langle\psi_F,X\psi_F\rangle}{\|\psi_F\|^2}
                         \ge 1-\frac{\lambda+C/b}{\beta}.            \tag{40}
$$

## 11　从试探态回到所指定的矩形

以单位向量 $\psi_F/\|\psi_F\|$ 的非负谱律抽 $\xi$，记 $a=\exp[-(\lambda-C/b)/\beta]$，其中 $C$ 取 §8 的常数。由 (24) 已证的左界及 (26)，
$$
                   \mathbb E(\xi/a)^k\le2.
$$
因此 $\mathbb E(\xi-a)_+\le2a/k$，再由 (40) 得
$$
             \mathbb E(a-\xi)_+\le C(1/(\beta b)+1/k).
$$
取 $c_q$ 充分大，$s_0=a-c_q(1/(\beta b)+1/k)>0$。对 $\beta$ 充分大且 $k\ge\beta$，投影到 $X<s_0$ 的 $\psi_F/\|\psi_F\|$ 范数至多 $q/4$。由 (39) 中的重叠及 $\|\psi_{F_u}\|=1$，得
$$
             \|\mathbf1_{X\ge s_0}\psi_{F_u}\|\ge q/4 .
$$
用 (26) 给 $W_k(F_u)\ge(q/4)^2s_0^k$。对 $s_0$ 取对数即证 (24)。这一传递保留小重叠态，避免把单对路径的等时接近误当作任意长时间的相对误差。

## 12　消去两只单管的自由能

以下 $G$ 的李代数为紧单李代数。写 $g=\dim\mathfrak g$，$C_\pi=C_2(\pi)$，$G_0=G_3(0)$，$G_1=G_3(e_1)>0$。先用 $\pi,\bar\pi$ 两源，位置 $0,e_1$。由 (23)，
$$
 \mathcal V_{12}= \lambda_1 I + \tfrac12 G_1 \sum_a(Q_1^a+Q_2^a)^2,
           \qquad \lambda_1=C_\pi(G_0-G_1)=C_\pi/6 .                \tag{41}
$$
末式由 $-\Delta G_3(0)=1$。第二项的零空间由单位不变向量 $u_{12}=d_\pi^{-1/2}\sum_\alpha e_\alpha\otimes\bar e_\alpha$ 张成，这是 Schur 引理。沿 $0$ 到 $e_1$ 的一条边及其两端的 $k$ 步法向积闭合成矩形。记 $W_1$ 为它的归一化复迹。由 (25) 的矩阵收缩，$\mathbb E W_1=W_k(F_{u_{12}})$，取向反转也给同一个实数。

再在 $D e_2,D e_2+e_1$ 放 $\bar\pi,\pi$ 两源，$D$ 为正整数。取两组不变向量的积 $u=u_{12}\otimes u_{34}$。从 $x_2$ 回 $x_1$ 取一条直边，从 $x_4$ 经 $x_3$ 再回 $x_1$，末段与 $x_3$ 回 $x_1$ 的路径相同。因 $u_{34}$ 不变，共同末段在收缩中消失。故 $W_k(F_u)=\mathbb E W_1\overline{W_2}$，其中 $W_2$ 是第一只矩形沿 $e_2$ 平移 $D$ 的复迹。两个矩形彼此不相交。

设四源矩阵为 $\mathcal V_D=\mathcal V_{12}+\mathcal V_{34}+B_D$，$B_D$ 包含两组间的四个交叉项。由 (27)，$\|B_D\|\le C/D$。而且
$$
 \begin{split}
    B_D u&=c_D w,\qquad
         c_D=2G_3(D e_2)-G_3(D e_2+e_1)-G_3(D e_2-e_1),\\
    w&=\sum_a Q_1^a Q_3^a u,\qquad
    \langle u,w\rangle=0,\qquad \|w\|^2=C_\pi^2/g .
 \end{split}                                                         \tag{42}
$$
这是用 $Q_2^a u=-Q_1^a u$ 及 $Q_4^a u=-Q_3^a u$。单个生成元迹为零，$d_\pi^{-1}\operatorname{Tr}(Q^aQ^b)=C_\pi\delta_{ab}/g$，因该迹是不变双线性型。两组各自的 $Q_i^a u_{ij}$ 构成伴随表示，由对角转动下的变换律直接可见。所以
$$
        (\mathcal V_{12}+\mathcal V_{34}-2\lambda_1)w
                                      =G_1 C_{\rm ad}\,w .          \tag{43}
$$

乘积不变向量 $u$ 是未加交叉项时的唯一基态，其上隙有与 $D$ 无关的正下界。故 $D$ 充分大时 $\mathcal V_D$ 的最小特征值 $\lambda_D$ 单重，单位特征向量 $v$ 满足 $|\langle v,u\rangle|\ge1/2$。它在对角群下不变，因为 $\mathcal V_D$ 与对角群交换，且该一维空间和不变向量 $u$ 有非零重叠。记 $P=I-uu^*$，在 $u^\perp$ 上作 Schur 补得到
$$
  2\lambda_1-\lambda_D
    =c_D^2\big\langle w,
        [P(\mathcal V_D-\lambda_D)P]^{-1}_{u^\perp}w\big\rangle
    =c_D^2\left(\frac{C_\pi^2}{g\,G_1 C_{\rm ad}}+O(D^{-1})\right).  \tag{44}
$$
逆的误差估计由 $\|B_D\|\le C/D$、$|\lambda_D-2\lambda_1|\le\|B_D\|$ 及 (43) 得到。这里先保留 $B_Du$ 的精确系数至关重要。直接把三阶余项写成 $O(\|B_D\|^3)$ 会覆盖整个目标项。

还需要格林函数的二阶格差。由 §7.2 中同一径向截断，
$$
                  c_D=\frac{1}{4\pi D^3}+O(D^{-4}).                \tag{45}
$$
确实，将 Fourier 乘子 $2(1-\cos p_1)/(4\sum_\nu\sin^2(p_\nu/2))$ 减去 $\chi(p)p_1^2/|p|^2$，余项在零附近的 $j$ 阶导数为 $O(|p|^{2-j})$，截至四阶均可积。首项对应对 (27) 的径向主项作 $-\partial_1^2$。径向积分中去掉主项后的固定阶导数仍快速下降，可由 $\int_0^\infty\chi(t)\cos(rt)\,dt$ 及其各阶导数的快速下降直接核对。

**定理 7（两只单位宽的中性管）**　对所有充分大的 $D\le b/2$、$\beta\le k\le L$，有
$$
 \boxed{\quad
 \frac{\beta}{k}\log
     \frac{\mathbb E[W_1\overline{W_2}]}{|\mathbb E W_1|^2}
  =\frac{C_\pi^2}{16\pi^2 g\,C_{\rm ad}G_1}\frac1{D^6}
                  +O\!\left(D^{-7}+\beta^{-1/12}+\frac{\beta}{k}\right).
        \quad}                                                       \tag{46}
$$
将 (24) 分别用于 (41)、(44)，再用 (45) 即得。这先给 (A) 的较小适用范围，§§13–15 将误差压到开头所需的量级。本式允许 $k$ 达整个周期，在两侧端点仅重复读取同一空间路径时 (26) 仍然有效。单管的 $C_\pi/(6\beta)$ 和所有实际的单管修正都由比值扣除，估计中未对修正的相消另取精度收益。

## 13　只让两个偶极在远处留下误差

在 (46) 的估计中，若把四个端点各自看成孤立电荷，盒外一段长度 $b$ 以后的误差为 $O(1/b)$。实际参与 (42) 的基态在每组上都接近单态，因而能把误差降到 $O(b^{-3}\log\beta)$，还能在任意远的两只管上使用互相分开的辅助盒。以下保留 $b=\lfloor\beta^{1/12}\rfloor$。

### 13.1　两个格点电流的改进

考虑块内一对最近邻 $x,y$，到边界有至少 $c b$ 余量，常数 $c>0$ 固定。其无限电势 $\phi=G_3(\cdot-x)-G_3(\cdot-y)$ 满足
$$
        |\phi(z)|\le C(1+|z-x|)^{-2},\qquad
        |\nabla\phi(z)|\le C(1+|z-x|)^{-3}.                         \tag{47}
$$
第一式由 (27)，第二式如 (45) 的二阶格差。对不同坐标的一阶格差复合，乘子分子可含三次项。可将 $\pm p_i p_j$ 的二次项乘径向截断后除以 $|p|^2$，对余项作三次分部积分，三阶导数至多 $C|p|^{-2}$ 仍可积。

有限块 Neumann 最小流 $j_{xy}$ 及 Dirichlet 逆满足
$$
 \begin{aligned}
 \|j_{xy}-\nabla\phi\|^2&\le C b^{-3},
       &\sum_e|j_{xy}(e)|&\le C\log(2b),\\
 0\le\langle\delta_x-\delta_y,(G_3-G_\Lambda)
                                 (\delta_x-\delta_y)\rangle&\le C b^{-3}.
 \end{aligned}                                                       \tag{48}
$$
第一式重复 (36)，被截部分平方和至多 $C b^{-3}$，散度误差逐点至多 $C b^{-4}$，修正流的平方和至多 $Cb^2 b^3 b^{-8}$。在块内求绝对值和，用 (47) 与误差的 Cauchy 估计即得第二式。第三式用 Dirichlet 变分原理。对一般块内源项 $f$，
$$
 \langle f,(G_3-G_\Lambda)f\rangle
    =\inf_{u:\ u|_{\Lambda^c}=0}
                 \|\nabla(G_3 f-u)\|^2\ge0 .
$$
对当前偶极，把 $\phi$ 乘在块内从一到零、梯度至多 $C/b$ 的截断代入，(47) 即给上界。特别，对沿离边界至少 $c b$ 的路径相距 $D$ 步的两点，(48) 第一、三式的**平方根**及第二式右侧都至多再乘 $C D$。这是沿路写成 $D$ 个相邻偶极之和，使用最小流的线性和正二次型的三角不等式。

### 13.2　法向下界用到的最小特征值

仍设 $D$ 充分大且 $D\le b/2$。记 $\mathcal V_D$ 的基态为 $v$，选相位使 $\langle u,v\rangle\ge0$。由 §12 的 Schur 补和 (42)，
$$
                 \|v-u\|\le C|c_D|\le C D^{-3}.                     \tag{49}
$$
在 (31) 中设 $E=\mathcal V_D-\mathcal V_\Lambda$。由 (48) 的变分式，$0\le E\le C/b$，后一个粗界来自 §7.2。更精确地，
$$
                      \langle v,Ev\rangle\le C b^{-3}.             \tag{50}
$$
事实上每个颜色方向的源项是一个以 $V$ 为值的有限点集上的向量。利用总荷为零，可将它写为
$$
  (\delta_{x_2}-\delta_{x_1})Q_2^a v+
  (\delta_{x_4}-\delta_{x_3})Q_4^a v+
  (\delta_{x_3}-\delta_{x_1})(Q_3^a+Q_4^a)v .                       \tag{51}
$$
前两项均为最近邻偶极。最后一项长度 $D$，但向量系数由 (49) 至多为 $C D^{-3}$，因为它在 $u$ 上为零。按 (48) 分别计价得 (50)。对任意单位向量 $z=\alpha v+z^\perp$，
$$
 \langle z,Ez\rangle\le2\langle v,Ev\rangle+2\|E\|\|z^\perp\|^2,
 \qquad \langle z,\mathcal V_D z\rangle\ge\lambda_D+c\|z^\perp\|^2 .
$$
第二式用了 §12 中统一的基态分离。故 $\min\operatorname{spec}\mathcal V_\Lambda\ge\lambda_D-C b^{-3}$。单组同理，(51) 只留第一项。在 (30) 中 $b^3\delta\le C b^{-3}\log\beta$，(29) 的坏步仍可忽略。于是 (24) 左界中 $C/b$ 换为 $C b^{-3}\log\beta$。

### 13.3　切向试探态用公共路径

对 (51) 的三对点分别抽 Neumann 最小流表示的路径，第三条从 $x_3$ 走到 $x_1$。让 $x_3,x_4$ 到 $x_1$ 的路径**共用同一条**第三段，$x_4$ 先经 $x_3$。这仍是规范协变试探态。每条边总共出现的次数至多固定常数。在单位场处的梯度是 (51) 中各源项换成对应最小流后的向量和，外乘模一标量。把各流改成无限流，误差向量平方和由 (48)、(49) 至多为 $C b^{-3}$。它是无散度流，与全部无限梯度流正交。因此
$$
                       \|\nabla F(I)\|^2_{\rm HS}
                             = 2\lambda_D+O(b^{-3}).               \tag{52}
$$

跟踪非线性误差时，写 $v=u+(v-u)$。对 $u$，公共段逐路径精确消去，故总路径长度均值至多 $C\log(2b)$。对 $v-u$，均值至多 $CD\log(2b)$，但路径函数及其所有导数都有系数 $\|v-u\|\le CD^{-3}$。两组路径的最大长度均至多 $C b^3$。因此在 (34)、(39) 中按这两项分别取三角不等式后，带系数的有效一阶、二阶、$3/2$ 阶长度矩分别至多
$$
                  C\log(2b),\qquad C b^3\log(2b),\qquad
                         C b^{3/2}\log(2b).
$$
这里公共段消去只用于估计误差。试探态仍由单位向量 $v$ 定义，$\|F\|_\infty\le1$。从而 (35) 的 $d_F$ 至多 $C b^{-3}\log(2b)$，(39) 的右侧分别至多 $C b^{-5}\log(2b)$、$C b^{-7/2}\log(2b)$。由 (52) 得 (40) 中的 $C/b$ 换为 $C b^{-3}\log\beta$。单管用相同论证。§11 只用一个固定正重叠，故 (24) 右界也得到同样的替换。

## 14　任意横向距离的估计

记
$$
     J(D)=\frac{\beta}{k}\log
            \frac{\mathbb E[W_1\overline W_2]}{|\mathbb E W_1|^2},
    \qquad A_\pi=\frac{C_\pi^2}{16\pi^2 g\,C_{\rm ad}G_1}.
$$
对 $\beta\le k\le L$，$1\le D\le n/2$，有
$$
     \boxed{\quad
       J(D)\ge0,\qquad
       |J(D)-A_\pi D^{-6}|
              \le C\left((1+D)^{-7}
                      +\frac{\log\beta}{\beta^{1/4}}+\frac{\beta}{k}\right).
                 \quad}                                             \tag{53}
$$
在 $D$ 充分大且 $D\le b/2$ 时，绝对误差界已由 §§12–13 证明。为处理任意距离，沿两管分离方向改作时间，两矩形各在一张空间片上，乘法算子记作 $W$。按该方向的正转移本征基展开，
$$
 \mathbb E[W_1\overline W_2]=
    \frac{\sum_{i,j}|\langle i,Wj\rangle|^2\,t_i^{n-D}t_j^D}
         {\sum_i t_i^n}.
$$
保留对角项并用 Jensen 得不小于 $|\mathbb E W_1|^2$。因转移实，可取实本征基，故分子关于 $D\mapsto n-D$ 对称，又是正指数和，$J(D)$ 对 $1\le D\le n-1$ 凸。在前半周期非增。于是 $D>b/2$ 时，直接用 $0\le J(D)\le J(\lfloor b/2\rfloor)$ 得 (53)。另一证明是在 §8 只用包住各组的两个分开的小盒，Dirichlet 逆块对角，(48) 给出 $\min\operatorname{spec}\mathcal V_\Lambda\ge2\lambda_1-Cb^{-3}$。对剩下有限个小 $D$，用 $|W_1|,|W_2|\le1$ 和 (24) 的单管界即可。

凸性还给出一个没有距离无关余项的力界。对 $2\le D<n/2$ 由 $J(\lfloor D/2\rfloor)$ 和 $J(D)$ 之间的割线，
$$
   0\le J(D)-J(D+1)\le C\left(D^{-7}
               +\frac{\log\beta}{D\beta^{1/4}}+\frac{\beta}{D k}\right).
                                                                    \tag{54}
$$
## 15　长管端点的误差也是双管相互作用的一部分

令 $\tau=k/\beta$，$e_\beta=\beta^{-1/4}\log\beta$。可以把 (53) 中的 $1/\tau$ 改为 $D^{-6}/\tau$。确切结论是
$$
       |J(D)-A_\pi D^{-6}|\le
       C\big((1+D)^{-7}+e_\beta+D^{-6}/\tau\big),
        \qquad 1\le \tau\le L/\beta,\quad 1\le D\le n/2 .            \tag{55}
$$
这就给出开头的 (A)、(B)。从而 (54) 的右端也可换成 $C(D^{-7}+e_\beta/D)$。在 (A) 的范围内，改用 $(1\pm\varepsilon)D$ 的两条割线，再令 $\varepsilon\downarrow0$，得 $J(D)-J(D+1)\sim6A_\pi D^{-7}$。

**证明**　先限于 $D$ 充分大且 $D\le b/2$，兼取只放一组源的情形。记相应的最小值为 $\lambda$，基态为 $v$。令 $F_z^0$ 表示 §12 所选固定路径和对角不变向量 $z$ 定义的函数，$F_v$ 表示 §13.3 的试探态。取 $H_k$ 为不变向量空间上满足 $\langle z,H_k z\rangle=W_k(F_z^0)$ 的矩阵，$H_k\ge0$。固定路径对任意 $z$ 逐点保范。

由 §8、§13.2 的逐步乘法界，对 $p=1,2$ 都有
$$
    \left(\mathbb E\|K_0\cdots K_{k-1}\|^p\right)^{1/p}
                  \le e^{-\tau(\lambda-C e_\beta)}=:h_k .
$$
这里 $K_i=K(A_i,A_{i+1})$，二阶时只须把好步和非好步的范数界各取平方，(29) 不变。因此 $0\le M_k=H_k/h_k\le I$。同一估计与 Cauchy 给
$$
     |W_k(F_v^0)-W_k(F_v)|
         \le 2 h_k\|F_v^0-F_v\|_{L^2}\le C h_k e_\beta .           \tag{56}
$$
后一式用 §13.3 及固定路径的 (39)。单侧估计只需比较两个端点，$h_k$ 随管长保留在右侧。

由 (40) 的改进、(26) 与正谱 Jensen，
$$
        W_k(F_v)\ge (1-Ce_\beta)e^{-\tau(\lambda+C e_\beta)} .
$$
故 $\langle v,(I-M_k)v\rangle\le C(1+\tau)e_\beta$。对单管 $u=v$，双管 $\|u-v\|\le C D^{-3}$。把 $I-M_k$ 的正二次型用于和式可得
$$
             \langle u,(I-M_k)u\rangle
                 \le C\big((1+\tau)e_\beta+D^{-6}\big),             \tag{57}
$$
单管去掉 $D^{-6}$。在 $\tau e_\beta$ 足够小且 $D$ 充分大时，取对数并除以 $\tau$，误差至多 $C(e_\beta+D^{-6}/\tau)$。在剩余 $\tau e_\beta$ 有正下界时，(53) 已经够用。再按 §14 用凸性处理 $D>b/2$，便得 (55)。

## 16　有限 $\tau$ 的全体颜色单态

这一节将定理 1 和 §§7–10 接起来。不要求 (24) 的基态假设。端点和表示如 §7，假定对角群不变空间 $V_0\subset V$ 非零。对每个 $z\in V_0$，取 §10 的概率流试探态，记作 $F_z$。路径分布和 $z$ 无关，所以 $F_z$ 关于 $z$ 线性。记
$$
      K_{[0,j)}=K_0\cdots K_{j-1},\qquad K_{[0,0)}=I.
$$

**定理 8（矩阵指数）**　给定常数 $T_*>0$。对 $0\le k\le\min(T_*\beta,L)$ 及 $z\in V_0$，
$$
 \mathbb E\big\| K_{[0,k)}F_z(A_k)-F_{\exp(-k\mathcal V/\beta)z}(A_0)\big\|
                                  \le C_{T_*} b^{-1/2}\|z\|.        \tag{58}
$$
特别地，对 §7 中任意指定路径的 $F_z^0$，
$$
          W_k(F_z^0)=\langle z,\exp(-k\mathcal V/\beta)z\rangle
                                     +O_{T_*}(b^{-1/2}\|z\|^2).     \tag{59}
$$
这里无需假设 $z$ 本身是本征向量。下文证明时取 $\|z\|=1$。

### 16.1　一步耗散接近下界

设 $A,B$ 为一步的起末片，$K=K(A,B)$。用起片坐标树的规范 $g$ 令 $\widehat A=A^g$，写 $\mathcal V_A=D(g)^*\mathcal V D(g)$。由 (31)，在好步上有
$$
          I-KK^*\ \ge\ \frac2\beta\mathcal V_A-\frac C{\beta b}I.
                                                                    \tag{60}
$$
的确，(31) 在树规范下对任意输入都成立，故 $K^*(I+2\mathcal V_\Lambda/(\beta(1+Cb^3\delta)))K\le I$。对中间矩阵开平方，利用所得算子为压缩，可将 $KK^*$ 以上式中间矩阵的逆控制。再用 (23)、§7.2 及谱演算。

写 $F=F_z$，只计一个步时设
$$
     R(A,B)=F(A)-K F(B),\qquad P(A,B)=I-KK^* .
$$
因 $K(B,A)=K^*$ 且两端联合律对称，有恒等式
$$
  \mathbb E\|R(A,B)\|^2 + \mathbb E\langle F(A),P(A,B)F(A)\rangle
          =2\big(\mathbb E\|F(A)\|^2-W_1(F)\big).                  \tag{61}
$$
右侧由 (35)、(38)、(39) 至多
$2\langle z,\mathcal V z\rangle/\beta+C/(\beta b)$，因为这些估计对任意单位不变向量 $z$ 都成立。左侧第二项由 (60)、(39) 和 (29) 至少为相同的主项减 $C/(\beta b)$。设
$$
       M=\mathbf1_{\rm good}
          \left(P-\frac2\beta\mathcal V_A+\frac C{\beta b}I\right)\ge0 .
$$
于是
$$
       \mathbb E\|R\|^2+\mathbb E\langle F(A),M F(A)\rangle
                                                   \le C/(\beta b).
                                                                    \tag{62}
$$
另一方面，定理 1 及 (21) 的多端点扩展给 $\mathbb E\operatorname{Tr} P\le C/\beta$。这里即使各 $\pi_i$ 可约，也只需在总中心荷为零的张量积子空间使用本论证。具体地，把每个 $\pi_i$ 按其中心特征标分块，取总特征标为一的直和。$K,\mathcal V$ 保持该空间，所有 $F_z$ 均取值于其中，有限个端点的中心不一致概率用 (2) 直接求和。下式的迹和 (62) 中的 $M$ 均限于此处。因 $\mathbb E\operatorname{Tr}M\le C/\beta$，用
$\|M F\|^2\le\operatorname{Tr}M\langle F,MF\rangle$ 及 Cauchy 给
$$
       \mathbb E\left\|P F_z(A)-\frac2\beta F_{\mathcal V z}(A)\right\|
                                           \le C/(\beta\sqrt b).    \tag{63}
$$
在此还用了 (39) 分别作用于 $z$ 和 $\mathcal V z$，及坏步概率 (29)。$\mathcal V z$ 仍是不变向量。

### 16.2　反射奇的逐步误差不作绝对值相加

若只把 (62) 的平方根按 $k$ 个步相加，会丢掉所需的小量。用真实的一步法向链定义向量
$$
    Z(A,B,h)=R(A,B)-D(h)R(B,A),\qquad
    Z(B,A,h^{-1})=-D(h)^*Z(A,B,h).
$$
对第 $j$ 步简记 $Z_j$，令 $U_{[0,j)}=D(h_0)\cdots D(h_{j-1})$。对 $i<j$，
$$
       \mathbb E\langle U_{[0,i)}Z_i,U_{[0,j)}Z_j\rangle\le0.       \tag{64}
$$
确实，定义从标量到向量的核
$B_Z(A,B)=\int T_\circ(A,B^h)Z(A,B,h)\,dh$。
在第 $i$ 步的行插入为 $Z_i^*D(h_i)$，积分后恰为 $-B_Z^*$。第 $j$ 步的列插入给 $B_Z$，中间的步给 $T_D$。故 (64) 左边等于
$$
    -\operatorname{Tr}\big(B_Z^* T_D^{j-i-1} B_Z T^{L-j+i-1}\big)
                                                /\operatorname{Tr}T^L .
$$
由 (25) 所用的正性即得。于是 (62) 给
$$
        \mathbb E\Big\|\sum_{j<k} U_{[0,j)}Z_j\Big\|^2
                  \le\sum_{j<k}\mathbb E\|Z_j\|^2\le C k/(\beta b).
$$
给定全部空间链再取期望，各步法向链独立。因
$\mathbb E[Z(A,B,h)\mid\mathcal A]=2R(A,B)-P(A,B)F(A)$，
其中 $R$ 部分在求和后望远相消。结合 (63)，若写 $S_j z=K_{[0,j)}F_z(A_j)$，就有
$$
       S_k z= S_0 z-\frac1\beta\sum_{j<k} S_j\mathcal V z+E_k z,
      \qquad
         \mathbb E\|E_k z\|\le C\big(\sqrt{k/(\beta b)}+k/(\beta\sqrt b)\big).
                                                                    \tag{65}
$$
$V_0$ 维数固定，对其正交单位基求和也给 $E_k$ 算子范数的同阶期望界。将 (65) 减去 $S_0(I-\mathcal V/\beta)^k$ 的同一递推，取范数期望，离散 Gronwall 给 $k\le T_*\beta$ 时误差 $C_{T_*}/\sqrt b$。矩阵幂换成指数再付 $C_{T_*}/\beta$ 即得 (58)。由 (39) 换回任意所列固定路径，两个端点在 $L^2$ 上的成本至多 $C b^{5/2}/\sqrt\beta$，并可将起片树规范下的内积换回颜色内积。这证 (59)。

## 17　管长与 $\beta$ 同阶时的精确系数

保留 §12 的记号。假设 $D\to\infty$、$D^6 e_\beta\to0$，$\tau=k/\beta\ge1$。则
$$
     \boxed{\quad
       D^6 J(D)=A_\pi
           \left(1-\frac{1-e^{-\gamma\tau}}{\gamma\tau}\right)+o(1),
                    \qquad \gamma=C_{\rm ad}G_1 .\quad}             \tag{66}
$$
在 $\tau\to\infty$ 时由 (55) 已知，以下只须对每个有界区间 $1\le\tau\le T_*$ 证明。

在单管情形 (57) 已给 $W_k(F_u^0)=e^{-\tau\lambda_1}+O_{T_*}(e_\beta)$。在双管，写 $u=\alpha v+z$，$z\perp v$，$\|z\|\le CD^{-3}$。由 (56)–(57)，
$$
   \langle v,H_k v\rangle=e^{-\tau\lambda_D}+O_{T_*}(e_\beta),
       \qquad |\langle v,H_k z\rangle|\le C_{T_*}\sqrt{e_\beta}\|z\|.
$$
后一式用 $z\perp v$ 及 $I-M_k$ 的 Cauchy 不等式。只对 $z$ 的对角项用 (59)，得
$$
  W_k(F_u^0)=\langle u,e^{-\tau\mathcal V_D}u\rangle
       +O_{T_*}\!\left(e_\beta+\sqrt{e_\beta}D^{-3}
                                               +b^{-1/2}D^{-6}\right).
                                                                    \tag{67}
$$
这样用定理 8 可避免直接把全空间 $O(b^{-1/2})$ 误差加到两管差值上。

在 $u$ 与 $u^\perp$ 的分解下，$\mathcal V_D-2\lambda_1$ 的左上角为零，交叉块由 $c_Dw$ 给出，另一对角块记为 $B$。对交叉块作 Duhamel 展开，奇数次对角矩为零，得到
$$
 \begin{aligned}
  e^{2\lambda_1\tau}\langle u,e^{-\tau\mathcal V_D}u\rangle
      &=1+c_D^2\int_0^\tau(\tau-t)\langle w,e^{-tB}w\rangle\,dt
                                                    +O_{T_*}(c_D^4)\\
      &=1+c_D^2\|w\|^2
            \left(\frac{\tau}{\gamma}
                    -\frac{1-e^{-\gamma\tau}}{\gamma^2}\right)
                                                    +O_{T_*}(D^{-7}).
 \end{aligned}
$$
矩阵维数固定且范数有界，余项由指数级数直接控制。第二行用 (43) 和 $B$ 离未加交叉项时的对应块相差 $O(1/D)$。将 (45)、(67) 及单管估计代入，取对数再除以 $\tau$ 即证 (66)。因而伴随中间态的能差 $\gamma$ 既进入长管系数又控制它随管长接近极限的速度。

## 18　两个矩形和乐的联合律与互信息

令 $U,V\in G$ 为两只矩形的和乐本身，分别在各自角点取基点。其联合密度和同一边缘密度记为 $p(u,v),p_1(u)$，以概率 Haar 为参考。因两基点不同，规范不变性给分别共轭不变。故下述互信息也等于两共轭类的互信息。用 $e_\beta=\beta^{-1/4}\log\beta$ 及 §17 的 $\gamma$，记
$$
 \begin{aligned}
  h_\tau(u)&=\sum_{\pi\in\widehat G}d_\pi e^{-\tau C_\pi/6}\chi_\pi(u),
       &Y_\tau(u)&=-\Delta_G h_\tau(u),\\
  B(\tau)&=\frac{1}{16\pi^2 g}
                \left(\frac{\tau}{\gamma}
                    -\frac{1-e^{-\gamma\tau}}{\gamma^2}\right).
 \end{aligned}
$$
$\Delta_G$ 用 §1 度量，取非正号。$h_\tau$ 为时长 $\tau/6$ 的群热核。

### 18.1　先作可求和的一致控制

写 $w_\pi=\chi_\pi/d_\pi$，$m_\pi=\mathbb E w_\pi(U)$，则
$$
 c_{\pi\sigma}(D)=
    \mathbb E[w_\pi(U)\overline{w_\sigma(V)}]-m_\pi\overline{m_\sigma}
$$
给出一个半正定矩阵。确实在 §14 沿分离方向的展开中，任意线性组合都是同一张片上一个复乘法算子，保留对角和用 Jensen 仍适用。每个 $c_{\pi\pi}$ 随 $D\le n/2$ 非增。任一指标平凡时 $c_{\pi\sigma}=0$。

令 $r_\pi=1+C_\pi$。每个固定 $N$，对 $\tau\ge1$、充分大 $\beta$（下界可依赖 $N$）及所有非平凡表示，
$$
 \begin{split}
   |m_\pi|&\le C_N r_\pi^{-N}e^{-c\tau},\\
   0\le c_{\pi\pi}(D)&\le C_N r_\pi^{-N} e^{-c\tau}
                                        \big((1+D)^{-6}+e_\beta\big).
 \end{split}                                                         \tag{68}
$$
这里把 $C_\pi$ 一律用作 Casimir。给出表示一致性的细节，以免将固定表示渐近直接求和。

第一，条件于时间步内其余法向链，单点分部积分如 §6，给 $|m_\pi|$ 及 $|\mathbb E w_\pi(U)\overline{w_\pi(V)}|$ 上界 $(1+C_\pi/(6\beta))^{-k/2}$。因 $(1+x/\beta)^\beta$ 随 $\beta$ 非减，且最小非零 Casimir 严格为正，把指数分两半，得到第一式及没有最后小因子的第二式，任意固定多项式幂均可。这也处理 $D$ 或 $b$ 小于 $C r_\pi^A$ 的情形，只需预先多取 $6A+1$ 次幂，此处 $A$ 为下段选取的固定大常数。

第二，由单调性只需考虑 $D\le b/2$，截到 $\lfloor b/2\rfloor$ 时 $D^{-6}=O(e_\beta)$。在 $\min(D,b)\ge C r_\pi^A$ 下有某固定 $p$ 使
$$
 \begin{aligned}
   \mathbb E w_\pi(U)\overline{w_\pi(V)}
       &\le \exp[-\tau(2\lambda_1-C r_\pi^p(D^{-6}+e_\beta))],\\
   m_\pi &\ge (1-C r_\pi^p e_\beta)
                   \exp[-\tau(\lambda_1+C r_\pi^p e_\beta)]
             -C r_\pi^p e_\beta\exp[-\tau(\lambda_1-C r_\pi^p e_\beta)].
 \end{aligned}                                                       \tag{69}
$$
第一式用 §8、§13.2 及 (44)，第二式用单管的 (40)、§13.3、(56) 和正谱 Jensen。这里所有损失可取为 $r_\pi$ 的固定次幂，理由如下。

* 每个 $d\pi(X)$ 的算子范数至多 $\sqrt{C_\pi}|X|$。四端点下 (23) 及其盒内版本的范数至多 $C r_\pi$。未加交叉项的上隙至少为 $G_1$ 乘群最小正 Casimir 的一半，故 $D\ge C r_\pi$ 时足够把 $\|B_D\|\le C r_\pi/D$ 吸收。逆矩阵在所需正交补上有固定常数界，(49) 中向量误差至多 $C r_\pi D^{-3}$。于是 (44)、(48)–(51) 的矩阵误差都只有固定个因子 $r_\pi$。在 (31) 中从逆到指数只对 $O(r_\pi/\beta)$ 的数取对数，代价在指数内至多再付 $C r_\pi^2/\beta$。非好步按 (29) 求和，只添 $C r_\pi\varepsilon_\beta$。
* 单管的 (34)、(39) 对矩阵乘积至多作两次微分，其余因子酉，所作用的颜色向量为单位向量，常数至多 $C r_\pi$。在 (35) 解二次式和 (38)–(40) 中的平方、归一化及 (56) 的 Cauchy 仍只作固定次算术运算。所除的 $\mathbb E\|F\|^2$ 至少为 $1/2$。这一路不需要随表示变化的重叠下界，也不用 (59) 的矩阵指数误差。

于是可先取固定 $p$，再取 $A$ 充分大，使 (69) 中每个指数的衰减率至少 $c r_\pi$，因为 $\lambda_1=C_\pi/6$。用实指数的中值定理比较 (69) 和 $e^{-2\lambda_1\tau}$、$e^{-\lambda_1\tau}$，并用 $m_\pi\ge0$。所得 $c_{\pi\pi}$ 上界至多
$C(1+\tau)r_\pi^p e^{-c r_\pi\tau}(D^{-6}+e_\beta)$，由此得到 (68)。

由 $|c_{\pi\sigma}|\le\sqrt{c_{\pi\pi}c_{\sigma\sigma}}$ 及紧群拉普拉斯的 $\sum d_\pi^2(1+C_\pi)^{-N}<\infty$（充分大固定 $N$，也可用最高权维数公式），下式绝对一致收敛，
$$
 p(u,v)-p_1(u)p_1(v)
        =\sum_{\pi,\sigma} d_\pi d_\sigma c_{\pi\sigma}
                                 \overline{\chi_\pi(u)}\chi_\sigma(v).
$$
特征标完备性与分别共轭不变性证明此式确实表示原律。特别地
$$
       \|p-p_1\otimes p_1\|_\infty
                  \le C e^{-c\tau}\big((1+D)^{-6}+e_\beta\big).      \tag{70}
$$

### 18.2　非平凡的首项

在 $1\le\tau\le T_*$，对每个固定 $\pi$，由单管 (57) 有 $m_\pi=e^{-\tau C_\pi/6}+O_{\pi,T_*}(e_\beta)$。所以 $p_1-h_\tau\to0$ 一致，由 (68) 求和即可。紧连通群上正时间热核严格正，可由强最大值原理和积分为一看出。故 $p_1$ 在该范围有统一正下界。对更大的 $\tau$，(68) 的第一式又给 $\|p_1-1\|_\infty\le C e^{-c\tau}$。取 $T_*$ 充分大，两段合并有
$$
             I(U:V)\le C e^{-c\tau}
                           \big((1+D)^{-6}+e_\beta\big)^2             \tag{71}
$$
对所有 $\tau\ge1$ 成立。用到相对熵不超过 $\chi^2$ 散度。

仍在 $1\le\tau\le T_*$，令 $D\to\infty$ 且 $D^6e_\beta\to0$。对任意固定非平凡 $\pi,\sigma$，在 §12 和 §17 把第二组改用 $\bar\sigma,\sigma$。未扰动基态能量换成 $(C_\pi+C_\sigma)/6$，$\|w\|^2=C_\pi C_\sigma/g$，因为 (42) 中分别取两种归一迹。伴随态的能差仍为 $\gamma$。其余步骤只用固定的正分离和固定个数的电流，(67) 仍适用。故
$$
       D^6 c_{\pi\sigma}(D)=B(\tau)\,C_\pi C_\sigma
                             e^{-(C_\pi+C_\sigma)\tau/6}+o(1).
$$
在此 (68) 足以支配乘 $D^6$ 后的特征标级数，得到
$$
    D^6(p(u,v)-p_1(u)p_1(v))
                  =B(\tau)Y_\tau(u)Y_\tau(v)+o(1)
$$
一致成立，热核及其导数为实。因 $p_1$ 有统一正下界，可以对相对熵逐点 Taylor 展开，一次项积分为零，故
$$
 \boxed{\qquad
     D^{12}I(U:V)
      =\frac{B(\tau)^2}{2}
         \left(\int_G\frac{|Y_\tau(u)|^2}{h_\tau(u)}\,du\right)^2+o(1).
                \qquad}                                             \tag{72}
$$
每个固定正时长的系数严格为正，因为非平凡表示的热系数非零且 Casimir 为正。两角点的共轭方向条件于共轭类后为独立均匀的轨道变量，故移去这两份纯规范方向不改变 (71)、(72)。

## 19　连续分段读管时的信息率

取 $m$ 个长度为 $k$ 的正向步段，用到的时间步彼此不交，$mk\le L$，允许相邻段共用端片。在每个段上按 §12 读两只单位宽的矩形和乐，基点均取该管的起片近角点。记两列为 $\mathbf U,\mathbf V$。因所有基点互异，规范作用使各和乐分别共轭不变，故两列互信息等于共轭类列之间的互信息。下文对共轭类使用相对于 Haar 类分布的密度，等价于给读到的每个和乐再作独立均匀共轭。给定 $\mathcal A$ 后，**各段的成对读数条件独立**，同段内两侧可以任意相关。

### 19.1　给定切向链后的误差

单段给定 $\mathcal A$ 的共轭类对密度记作 $p_{\mathcal A}$，特征标矩记作
$$
       M_{\pi\sigma}=\mathbb E[w_\pi(U)\overline{w_\sigma(V)}\mid\mathcal A].
$$
令 $r=1+C_\pi+C_\sigma$。对任意固定 $N$ 有
$$
   \mathbb E|M_{\pi\sigma}-m_\pi\overline{m_\sigma}|^2
       \le C_N r^{-N} e^{-c\tau}\big((1+D)^{-12}+e_\beta\big).
                                                                    \tag{73}
$$
在一指标平凡时右侧可去掉 $(1+D)^{-12}$。证明如下。

两指标均平凡时左侧为零。否则在最大 Casimir 的一个端点使用 §6 的单点估计，$|M_{\pi\sigma}|$ 逐构型至多
$(1+\max(C_\pi,C_\sigma)/(6\beta))^{-k/2}$。如 (68)，对于 $D$ 或 $b$ 小于 $C r^A$ 时，取足够高阶的粗界即得 (73)，只需额外 $12A$ 阶。对单管只需分 $b$ 的大小。在下文 $C,p$ 固定，取 $A$ 充分大。

先设 $D\le b/2$ 且 $D,b\ge C r^A$。沿用 §15 的固定端点路径写 $E_i(z)=F_z^0(A_i)$，这是关于对角群不变向量 $z$ 的等距映射。记 $K=K_{[0,k)}$，
$$
         H(z,z')=\langle E_0(z),K E_k(z')\rangle .
$$
各段真正的条件矩是 $H(u,u)$，其中 $u$ 为两组不变单位向量的积。令 $v$ 为 (49) 的单位基态，允许第二组用另一表示。如同 (56)、(69)，对
$h=\exp[-\tau(\lambda_D-Cr^p e_\beta)]$ 有
$$
   \mathbb E\|K\|^2\le h^2,\qquad
      \mathbb E H(v,v)\ge h(1-Cr^p(1+\tau)e_\beta),\qquad
          h\le e^{-c r\tau}.                                      \tag{74}
$$
第二式由试探态 Jensen 的下界和 (56) 得出，比较指数时用 $1-e^{-x}\le x$。为核对表示依赖，§13.3 中公共段的额外系数由 (42) 给 $C r D^{-3}$，试探态各阶导数仍只含至多两次表示微分。该节使用的三条路径与表示无关。因此 (69) 所述固定幂的估计同样适用，增大 $p$ 后再取 $A$。不使用关于谱矩阵指数的表示一致近似。

从 (74) 有
$$
 \begin{aligned}
   \mathbb E\|K E_k(v)-h E_0(v)\|^2
             &\le2h(h-\mathbb E H(v,v)),\\
   \mathbb E\|K^* E_0(v)-h E_k(v)\|^2
             &\le2h(h-\mathbb E H(v,v)).
 \end{aligned}                                                       \tag{75}
$$
写 $u=\alpha v+z$，$z\perp v$，$\|z\|\le CrD^{-3}$。则 $H(u,u)-h$ 的基态项和两个交叉项由 (75) 控制，而 $H(z,z)-h\|z\|^2$ 的 $L^2$ 范数至多 $2h\|z\|^2$。故
$$
       \|H(u,u)-h\|_{L^2}
           \le C h r^p\big(\sqrt{(1+\tau)e_\beta}+D^{-6}\big)
$$
允许增加固定幂 $p$。特别这控制相应标准差。均值离 $m_\pi\overline{m_\sigma}$ 的差由 (68) 及其矩阵 Cauchy 控制，合并即得 (73)。若只取单管，$u=v$，不含 $D$ 相关的误差。

当 $D>b/2$ 时，可在两组端点四周各取边长约 $b/4$ 的互离小盒，每个单管到其盒边界的距离至少 $c b$。在 §8 的变分中取两个盒的直和，逆为块对角。由 (48)，(74) 第一式成立，其中把 $\lambda_D$ 换成 $\lambda_1(\pi)+\lambda_1(\sigma)$。第二式直接取 $v=u$。事实上在两个小盒内分别抽单管偶极路径，取张量积试探态，两盒的边互不相交，(38) 的主能量正好相加。长度矩、(34)、(39) 和固定端点替换仍用 §13.3 的单管界相加，$C r^p$ 已足以覆盖所有常数。由 (75) 得标准差界。这一步只要求固定端点函数为两条短边的张量积，两个小盒之间不必选任何公共路径。结合 (68) 便得远距离的 (73)。

### 19.2　对段数一致的结论

由逐构型的单点上界，各 $p_{\mathcal A}$ 的特征标反演绝对收敛。依 (73) 求和得
$$
   \mathbb E\|p_{\mathcal A}-p_1\otimes p_1\|_{L^2(du\,dv)}^2
                 \le C e^{-c\tau}\big((1+D)^{-12}+e_\beta\big).      \tag{76}
$$
同样，单管后验密度与 $p_1$ 间的均方误差至多 $C e^{-c\tau}e_\beta$。对全部共轭类列取参考律 $p_1^{\otimes m}\otimes p_1^{\otimes m}$。联合律到这个参考律的相对熵不小于两列互信息。相对熵的凸性与给定 $\mathcal A$ 后的段间独立，又使此相对熵至多为各段条件相对熵均值之和。用 $p_1$ 的一致正下界和 (76) 即证 (D)。

还有精确首项。在 $1\le\tau\le T_*$、$D\to\infty$ 且 $D^{12}e_\beta\to0$ 时，
$$
             \mathbb E\|p_{\mathcal A}-p\|_{L^2(du\,dv)}^2
                                                      =o(D^{-12}).  \tag{77}
$$
逐个固定 $\pi,\sigma$ 证明即可，(73) 支配乘 $D^{12}$ 后的级数。上述 $v$ 项和交叉项的均方波动为 $O_{\pi,\sigma,T_*}(e_\beta)=o(D^{-12})$。对 $H(z,z)$，若 $z\ne0$，先将它归一为单位向量。由 (58) 及 (39) 从路径态换回指定端点，可得
$$
    \mathbb E\left|H(z,z)-\langle z,e^{-\tau\mathcal V_D}z\rangle\right|
                                      \le C_{T_*}b^{-1/2}\|z\|^2 .
$$
绝对值内的差至多 $2\|z\|^2$，故均方误差至多 $C_{T_*} b^{-1/2}\|z\|^4=o(D^{-12})$。这里仅对固定表示使用 (58)，常数可依赖它们。这证明 (77)。

记一列随机变量的总相关为其联合律相对各边缘乘积律的熵。用 $\operatorname{TC}$ 表示，有恒等式
$$
 I(\mathbf U:\mathbf V)-m I(U:V)=
 \operatorname{TC}((U_j,V_j)_{j=1}^m)
       -\operatorname{TC}(\mathbf U)-\operatorname{TC}(\mathbf V).
$$
右边三项各自非负，且各至多为对应的条件单段律相对单段边缘律的熵均值乘 $m$，用同一凸性和条件独立性即可。此时 $p$ 亦有一致正下界，由 (70) 和 $p_1$ 的正下界得到。因此 (77) 和单管的 $O(e_\beta)$ 误差给出
$$
 \boxed{\qquad
    \frac{D^{12}}m I(\mathbf U:\mathbf V)=
       \frac{B(\tau)^2}{2}
          \left(\int_G\frac{|Y_\tau(u)|^2}{h_\tau(u)}\,du\right)^2+o(1).
             \qquad}                                                \tag{78}
$$
误差对 $m$ 一致，不要求两段间留空隙或先取无限管长。

### 适用尺度

取 $\beta=O(\log(1/a))$ 且趋于无穷的 Wilson 细化列，$a$ 是格距。可取 $ka$ 固定为正而 $D$ 随 $\beta$ 增长，例如 $D=\lfloor\beta^{1/30}\rfloor$，此时 (A) 给出非零的首项。几何宽度为 $a$，两管间距 $aD$ 仍趋于零。若直接取 $D\asymp 1/a$，(B) 仍把每裸格步的相互作用自由能压到 $o(1/\beta)$，而单管自由能为 $C_\pi/(6\beta)+o(1/\beta)$。但按物理长度计，(B) 的一个误差项为 $C(\log\beta)/(a\beta^{5/4})$，在该极限发散。(54) 中的差分也须同时换算长度与间距。

对 (D)，取 $k\asymp\beta$ 可保留非均匀边缘。在 $aD$ 固定为正时，按物理管长计的信息率上界仍含同阶的发散项。固定裸格距时，距离无关的 $e_\beta$ 又阻止直接得到随 $D$ 的指数率。由此尚不能使用[上轮 C 定理 2](../C-中心与屏蔽.md)，其检验对象在一个固定物理粗层上，需对足够多的局部读数有共同正率。本文没有控制固定物理宽度、宏观间距的中性管屏蔽。定理 1 虽对任意两点距离一致，但其条件均方模也不能填补这个断点。
