# 主控 IV　固定物理盒上全部低能态的粗场可见性

## 1　命题

沿用 [III](主控III-互信息与热谱.md) 的条件、方环和符号。固定物理周期 $L$，时间片 Haar 空间为 $\mathcal H_N$，正转移 $T^a$ 首值归一化，$T^L$ 的特征值是 $e^{-LE_i}$。令 $X,Y$ 为相隔 $t=L/2$ 的两张全片，$\pi(x)=K_L(x,x)/Z_L$。$C=C_{m,N}$ 是第三篇从 $X$ 出发沿同一联合律得到的第 $m$ 层带内读数。它可由 $X$ 两侧各宽 $w=w_{m,N}$ 的裸场及独立随机数产生，其中 $w$ 取整到格距，
$$
       \sup_{N>m}w_{m,N}\longrightarrow0,\qquad
       \sup_{N>m}I(X;Y\mid C)\longrightarrow0 .                       \tag{23}
$$
第一条用 III (14) 及反向读取缓冲，第二条用 III (17)。两式中 $m\to\infty$，每次固定 $m$ 后可任意细化裸格。近端带不是一张无厚度的空间粗片。

定义从片 Haar 空间到实际粗读数的压缩
$$
   O f=\mathbb E\!\left[\frac{f(X)}{\sqrt{\pi(X)}}\,\middle|\, C\right],
   \qquad O^*g(x)=\sqrt{\pi(x)}\,\mathbb E[g(C)\mid X=x].
$$
$O$ 为压缩，$O^*$ 的值是按**热边缘平方根**归一的响应。则
$$
 \boxed{\quad
    \lim_{m\to\infty}\ \sup_{N>m}
    \operatorname{Tr}\!\left[T^L(1-O^*O)\right]=0 .
 \quad}                                                               \tag{24}
$$
故对任意 $b<\infty$、$\epsilon>0$，有固定层 $m$ 及其带内配置的一个有限分箱 $\mathcal J$，使所有 $N>m$ 的空间
$$
    \mathcal F_N=\operatorname{span}\{\sqrt\pi\,\Pr(C\in J\mid X=\cdot)
                                      :J\in\mathcal J\}
$$
满足
$$
 \|(1-P_{\mathcal F_N})P_{[0,b]}(H_{\rm tr})\|^2\le\epsilon,\qquad
 f\perp\mathcal F_N\quad\Longrightarrow\quad
 \langle f,H_{\rm tr}f\rangle\ge b(1-\epsilon)\|f\|^2 .                \tag{25}
$$
可将 $\mathcal F_N$ 正交投影到物理规范不变空间，保持第一式及物理扇区上的第二式。转移算子的零特征值不对应有限能量，能量形式取在正转移支撑上。这里**不预设**某个截断哈密顿量的隙，也不需要真空在该盒占有绝大部分热权重。

## 2　厚带的影响

一个逻辑陷阱是用 $I(X;Y\mid C)$ 小直接推出 $Y$ 能分辨的 $X$ 函数可由 $C$ 读出。若 $C$ 还看到了 $Y$，这个结论显然可能失败。这里利用 $C$ 的物理时间厚度趋零和 III (21) 来处理。

写 $K_a$ 为 $T^a$ 的核，$Z=Z_L$，$\delta=1-Z_{L+w}/Z$，$0<w<L/8$。仅对格距倍数使用核逐点非负。令 $G$ 代表实函数 $|g|\le1$ 的乘法算子，写
$$
 u_x(y)=\frac{K_t(x,y)}{\sqrt{K_L(x,x)}},\qquad
 q_g(x)=\langle u_x,G u_x\rangle=\mathbb E[g(Y)\mid X=x].
$$
$u_x$ 非负且为单位向量。对任何带 $[-w,w]$ 内绝对值 $\le1$ 的实函数 $A$（可含独立随机数），证明
$$
          |\mathbb E[A(g(Y)-q_g(X))]|\le 12\delta^{1/4}.              \tag{26}
$$

令 $a,b$ 在本节表示带的两端构型，$B_A(a,b)$ 为带内含 $A$ 的路径积分核，故 $|B_A(a,b)|\le K_{2w}(a,b)$。归一化只除同宽首值。置 $D=T^{L/4-2w}$。Schatten 范数有
$$
 \|B_A D\|_4^4
   \le \operatorname{Tr}[(B_A^*B_A)^2D^4]\le Z .
$$
第一步为 $\operatorname{Tr}(R S R S)\le\operatorname{Tr}(R^2 S^2)$ 的 Hilbert–Schmidt Cauchy 不等式，$R=B_A^*B_A,S=D^2$。第二步用核逐点支配和 $D^4=T^{L-8w}$。不需 $L/4$ 是格距倍数。

设 $s=t-w$，则
$$
 \mathbb E[A g(Y)]=Z^{-1}\operatorname{Tr} B_A T^s G T^s .
$$
将两个 $s$ 先后延到 $t$，总误差至多 $2\delta^{1/4}$。事实上提出 $B_A D$ 后，剩余时间为 $a_1=L/4+w$、$a_2=L/2-w$，三因子的 Hölder 次数为 $4,L/a_1,L/a_2$，$G$ 和多出的 $T^w$ 用算子范数一。差异因子满足
$$
      \|T^{a_j}(1-T^w)\|_{L/a_j}^{L/a_j}
       \le \sum_i e^{-LE_i}(1-e^{-w E_i})=Z\delta .
$$
对 $A q_g(X)$ 和 $G=1$ 也能作同样替换。全程没有估计短于 $L$ 的热迹。

替换后，用 $r=\sqrt\pi$，两项之差是对带路径乘上两端 $r(a)r(b)$ 的有限测度 $\nu$ 积分
$$
           A\,[\,\langle u_b,G u_a\rangle
                  -\langle u_b,u_a\rangle\langle u_X,G u_X\rangle\,].
$$
该测度的 $(a,X,b)$ 边缘为 $r(a)K_w(a,X)K_w(X,b)r(b)$ 乘三份 Haar，总质量 $\|T^w r\|^2\le1$。置
$$
 v=T^w r,\qquad
 h(x)=\int K_w(x,a)r(a)\langle u_x,u_a\rangle\,da
      =\frac{K_{L+w}(x,x)}{Z r(x)} .
$$
$0\le h\le v$ 由非负核和单位向量，$\langle r,h\rangle=1-\delta$。故
$$
 \int(1-\langle u_X,u_a\rangle)\,d\nu
       =\|v\|^2-\langle h,v\rangle
       \le1-\|h\|^2\le2\delta .
$$
对 $b$ 端相同，故每端的 $\int\|u_a-u_X\|\,d\nu$ 至多 $2\sqrt{\delta}$。方括号的模至多两端差范数和的两倍。与两次延长的误差合并，得 (26)。

## 3　有限检验到所有低态

取 $A=(q_g(X)-\mathbb E[q_g(X)\mid C])/2$。在给定 $C$ 后使 $X,Y$ 独立的替代律下 $A g(Y)$ 积分为零，故由 Pinsker 与 (26)
$$
 \sup_{|g|\le1}\mathbb E\,\operatorname{Var}(q_g(X)\mid C)
     \le 24\delta^{1/4}+2\sqrt{2 I(X;Y\mid C)}.                      \tag{27}
$$
由 III (22) 和 (23)，右侧在 $N>m$ 一致趋零。上确界放在平均**外**，下面说明为何足够。

在实正交本征基 $\phi_i$ 中，
$$
 u_X=\sum_i\sqrt{p_i}\ \phi_i(X)\pi(X)^{-1/2}\,\phi_i,\qquad
           \mathbb E\|(1-P_k)u_X\|^2=\sum_{i>k}p_i ,
$$
其中 $P_k$ 为前 $k$ 维投影。由 III (21) 对每个 $\rho>0$ 可统一选 $k$ 使尾和 $\le\rho^2$。取该实单位球内半径 $\rho$ 的网 $v_1,\ldots,v_M$，数目仅依赖 $\rho,k$。将 $P_k u_X$ 换成最近网点 $v(X)$，则
$$
                  \mathbb E\|u_X^2-v(X)^2\|_1\le 4\rho .
$$
取 $X'$ 为给定 $C$ 后的独立同分布副本，令 $g_{ab}=\operatorname{sgn}(v_a^2-v_b^2)$。由三角不等式，先换两次平方密度，再用 $g_{ab}$ 读出网点间的全 $L^1$ 距离，再换回，得
$$
 \begin{split}
 \mathbb E\|u_X-u_{X'}\|^2
 &\le \mathbb E\|u_X^2-u_{X'}^2\|_1\\
 &\le 16\rho+\mathbb E\max_{a,b\le M}
               |q_{g_{ab}}(X)-q_{g_{ab}}(X')| .
 \end{split}
$$
首步使用 $u_X\ge0$。对固定 $\rho$，最后一项由 Cauchy 与 (27) 一致趋零，容许网点和检验随 $N$ 改变。再令 $\rho\to0$。左侧恰为 $2\operatorname{Tr}[T^L(1-O^*O)]/Z$。由 (20) 得 (24)。

## 4　有限分箱以及真正剩下的估计

固定 $m$ 后可先把 $C$ 换成 III §4 的细分箱号，(27) 只多用一个可任意小的条件互信息误差。网点数先由固定 $L,\rho$ 选好。故 (24) 的任意预定精度可由有限分箱达到。分箱算子 $O_J$ 满足 $O_J^* O_J\le P_{\mathcal F_N}$。由于 $P_{[0,b]}\le e^{Lb}T^L$，第一式 (25) 的左侧至多
$$
 \operatorname{Tr} P_{[0,b]}(1-P_{\mathcal F_N})
 \le e^{Lb}\operatorname{Tr} T^L(1-O_J^*O_J).
$$
令右端 $\le\epsilon$。取伴随即得对 $\mathcal F_N^\perp$ 中单位向量，低带权重至多 $\epsilon$，这给出第二式。

亦可用有限维矩阵读真正的低能级。以 $P$ 记上面的投影，若 $\operatorname{Tr}T^L(1-P)\le\zeta$，则
$$
 \|T^L-PT^L P\|_1\le 2\sqrt{Z_L\zeta}.
$$
把 $(1-P)T^L$ 分成两个半时长因子用 Hilbert–Schmidt 不等式，另一项同理。这里矩阵元含真实条件响应，有限维不表示已经算出小量。

**与隐藏慢模的关系。** 每个固定 $L$、固定能窗容许把足够细但已固定的一层当作完整读数。结论包含全部热态，未仅对某个局域标记成立。其代价是允许所选物理分辨率、分箱复杂度依赖 $L,b,\epsilon$。它不能保证在 $L$ 增大时仍可用同一个固定物理粗度，更不能保证只用几条平滑 Wilson 圈或最低动量就能做到。$\mathcal F_N$ 来自带有时间厚度的条件响应，归一使用 $\sqrt\pi$，不等同于零温基态乘空间片上的函数。若要由此推出质量隙，还需要在这些可见态内排除物理能量趋零的谱，并控制随盒长的损失。
