# Wilson 片乘子的离散谱矩与体积一致性

本轮推导。只需紧矩阵群的 Peter–Weyl 定理及下文的初等热核近似。结果控制一阶能量矩，不蕴含谱隙。以下常数允许依赖固定表示、局域函数及支撑形状。

## 1　结论

给定紧矩阵群 $G\subset U(m)$，$s(u)=1-\operatorname{ReTr}(u)/m$，Wilson 面权为 $e^{-\beta s}$，$\beta\ge1$。在周期空间片上以正向空间边为变量，取
$$
 C=\bigotimes_e C_e,\quad
 C_e(u,v)=Z_\beta^{-1}e^{-\beta s(u^{-1}v)},\quad
 M=\exp[-\tfrac{\beta}{2}\sum_{p\ {\rm spatial}}s(U_p)],\quad T=MCM.
$$
这里 $Z_\beta$ 是单边 Haar 积分。$P$ 是片规范群平均，$T$ 与 $P$ 交换。积分时间边给出的物理转移为 $PT$ 乘常数。$T$ 严格正核，Perron 根 $\lambda$ 对应归一向量 $\Omega$ 规范不变，$H=-\log(T/\lambda)$ 限于 $P$ 像。

设 $A_x$ 是实值、规范不变的固定局域矩阵元多项式的空间平移，$A=\sum f_x A_x$，$f_x$ 实。$n\ge2$ 表示时间长度。以 $\{i\}$ 表示物理能量本征基，$E_i$ 为对应本征值，$w_i=e^{-nE_i}/\sum_j e^{-nE_j}$。有
$$
0\le \sum_{i,j} w_i |A_{ij}|^2\sinh(E_j-E_i)
\le \frac{K_A}{\beta}\sum_x f_x^2. \tag{1}
$$
常数不依赖 $\beta,n$ 或空间周期。令 $n\to\infty$ 可得
$$
\langle A\Omega,\sinh(H)A\Omega\rangle\le (K_A/\beta)\sum_x f_x^2.
$$

## 2　有限边集的逆卷积估计

令 $R$ 为至多固定数量的边，$C_R$ 也视作 $G^R$ 上的中心卷积，$D$ 为固定有限表示乘子。要证
$$
\|C_R^{-1/2}[D,C_R]\|\le K\beta^{-1/2}. \tag{2}
$$
在单群或积群上令 $S=\sum_{e\in R}s_e$，$t=\beta^{-1}$。内积取使 $S(\exp X)=|X|^2/2+O(|X|^4)$ 的双不变内积。$u_t=e^{-S/t}/\int e^{-S/t}$，$d=\dim G^R$。紧性和忠实性给出远离单位元指数小、单位元附近 $r^j$ 矩为 $O(t^{j/2})$。因
$$
\Delta S=d+O(r^2),\qquad |\nabla S|^2=2S+O(r^4),
$$
对 $\Delta u_t$ 积分得 $\int S u_t=dt/2+O(t^2)$，代回得 $\|(\partial_t-\Delta/2)u_t\|_1\le K$。故不可约表示 $\sigma$ 上的卷积特征值满足
$$
|c_\sigma(t)-e^{-t\kappa_\sigma/2}|\le Kt, \tag{3}
$$
其中 $\kappa_\sigma$ 为正 Casimir 本征值。直接对 Fourier 常微分方程积分即可。有限群的非单位项同样指数小。

还需小特征值处的相对估计。令 $\Pi$ 为各边定义表示及其共轭的直和，$b=\dim\Pi$，$a=|R|\beta$，则
$$
c_\sigma=\frac1{\int e^{-\beta S}}\sum_{k\ge0} e^{-a}\frac{a^k}{k!}
\frac{[\Pi^{\otimes k}:\sigma]}{b^k\dim\sigma}.
$$
忠实自共轭表示的张量幂包含每个不可约表示，故全为正。若 $\tau\subset\sigma\otimes\Pi^{\otimes q}$，则 $\dim\tau\le b^q\dim\sigma$，且 $\tau$ 在 $k+q$ 项中重数至少为 $\sigma$ 在 $k$ 项中的重数。设 $p_{\sigma,k}$ 是上式第 $k$ 项，遂
$$
c_\tau\ge b^{-2q}\sum_k p_{\sigma,k}
 \frac{a^q k!}{(k+q)!},\qquad
\frac{c_\sigma^2}{c_\tau}\le
b^{2q}\sum_k p_{\sigma,k}\frac{(k+q)!}{a^q k!}
\le K c_\sigma +K e^{-c\beta}. \tag{4}
$$
末步在 $k\le3a$ 用常数界，其余用 Poisson 尾及归一化分母 $\gtrsim\beta^{-d/2}$。因此 $c_\sigma\le K'c_\tau+K'e^{-c\beta}$，例如由 $c_\sigma^2\le c_\tau(K c_\sigma+Ke^{-c\beta})$ 分两种大小直接推出。

乘子 $D$ 的非零块只连接上述邻接表示，$q$ 属固定有限集。每行列邻接数有统一界，因相邻维数之比在 $[b^{-q},b^q]$ 内。Casimir 平方根差有固定上界，因张量积微分为两项之和，在正交基上用 Hilbert 范数三角不等式即可。若 $c_\tau\le 2(K+1)t$，(4) 即给 $(c_\sigma-c_\tau)^2/c_\tau\le K't$。若更大，(3) 表明 $c_\tau$ 与对应高斯可比。函数 $v\mapsto e^{-tv^2/4}$ 导数一致为 $O(\sqrt t)$，故
$$
|c_\sigma-c_\tau|\le K'\sqrt t(\sqrt{c_\tau}+\sqrt t).
$$
逐块用行列和界即证 (2)，也证明闭算子定义域所需的有界延拓。

对任意实乘子 $D$ 定义二次型
$$
F_C(D)=CD C^{-1}D C-D C D
=[D,C]^*C^{-1}[D,C]+CD^2+D^2 C-2DCD .
$$
式 (2) 和末三项核 $(D(u)-D(v))^2C(u,v)$ 的 Schur 界给出 $\|F_{C_R}(D)\|\le K/\beta$。对于全片中不交支撑的 $D_1,D_2$，混合项精确为零，因 $CD_1 C^{-1}D_2 C=D_2 C D_1$，可先在有限 Fourier 和上逐因子计算。相交支撑用并集为 $R$，极化后混合项夹在 $\pm(K/\beta)I_R\otimes C_{R^c}$ 之间。

## 3　替换有限条时间边的代价

记 $B_R=M(I_R\otimes C_{R^c})M$。有
$$
\operatorname{Tr}(PT^{n-1} B_R)\le K_R\operatorname{Tr}(PT^n). \tag{5}
$$
在时间环上将 $P$ 放到另一时间步，写成规范变换的正积分。左侧对应指定时刻 $R$ 边上以点质量 $v=u$ 替换卷积。固定其余变量，右侧在这些边上写 $v=u\exp X$，限制 $|X|\le c/\sqrt\beta$。此处卷积质量一致有正下界，截断归一后 $X$ 均值为零。其他受影响的空间面和下一时间步面数量一致有界，其对数权的二阶导数为 $O(\beta)$，包括另一时间步可能带的规范变换。于是 Taylor 展开后由 Jensen 给出右侧至少为常数乘左侧。$n=2$ 仍有另一时间步。有限群直接取单位元。 

## 4　谱展开

记 $\mathcal Z=\operatorname{Tr}(P T^n)$。谱展开给
$$
2\mathcal Z\sum_{ij}w_i|A_{ij}|^2\sinh(E_j-E_i)
=\operatorname{Tr}\{P T^{n-1} M F_C(A) M\}.
$$
这里 $T A T^{-1} A T=M C A C^{-1} A C M$ 作为二次型恒等式成立，因 $M$ 与 $A$ 交换，$M$ 在每个固定体积有有界逆，(2) 保证 $C^{-1/2} A C$ 有界。$P$ 可在整式外处理。热迹收敛由连续正定核的有限迹和 (5) 保证。逐对 $i,j$ 对称化得非负，混合项只剩每个 $x$ 有界多个 $y$，用 (5) 和 $2|f_x f_y|\le f_x^2+f_y^2$ 即得 (1)。真空极限可对配对后的非负和用 Fatou。

## 5　信息和缺口

对 $k=2\pi l/n\ne0\bmod 2\pi$，时间协方差之 Fourier 和满足
$$
0\le\sum_{r=0}^{n-1}e^{ikr}\langle A(0)A(r)\rangle_c
=\sum_{ij} w_i |A_{ij}|^2
\frac{\sinh(E_j-E_i)}{\cosh(E_j-E_i)-\cos k}
\le\frac{K_A\sum f_x^2}{\beta(1-\cos k)} .
$$
中间等式由有限几何级数并配对。若已知间隙 $m>0$，真空易感性同理至多 $K_A\sum f_x^2/[\beta(\cosh m-1)]$。这给出非零模控制，却不能倒推 $m$。尤其热迹中 $E_i=E_j$ 的部分在 (1) 完全消失，恰可能影响纯度对扰动的响应。末层重整化的插入一般不再是固定有限表示乘子，不能将 $K_A$ 当成跨格距统一的物理常数。
