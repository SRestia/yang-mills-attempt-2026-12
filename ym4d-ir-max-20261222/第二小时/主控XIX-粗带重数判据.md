# 主控 XIX　只看真实粗带的重数判据与所需精度

[主控 XV §4](主控XV-热谱恢复速度.md) 曾为全部可能的谱对逐个预留误差，分辨率的对数要取到盒体积量级。以下只追踪必须实际承载信号的谱对。由反向条的任意固定高次矩，所需对数分辨率可以降到和盒长同阶。

## 1　近似热谱的稳定性

采用 [XVIII](主控XVIII-动量重数.md) 的物理输入及平移子群。设每个有限环另给一列带相同字符标记的概率权重 $q_i$，各字符块内递减配对，必要时补零。若
$$
      d_L^2=\sum_i|\sqrt{q_i}-\sqrt{p_i}|^2,\qquad
      \limsup_L\limsup_N L^{-1}\log d_L^2\le -u,                     \tag{55}
$$
则对 $q_i>0$ 定义
$$
 \widetilde n_{i,k}(I)
    =\#\{j:q_j>0,\ k_i-k_j=k,\
                     L^{-1}\log(q_i/q_j)\in I\}.
$$
$\widetilde{\mathbb P}$ 按 $q_i/M_h$ 抽样。若 $m_*<u/2$，则对 $I=(l,u)$，$0<l<u$，有
$$
 \boxed{\quad
   \inf_{K<\infty}\liminf_L\liminf_N
          \widetilde{\mathbb P}(\widetilde n_{i,k}(I)>K)>0 .
         \quad}                                                     \tag{56}
$$
本结论未把 $q_j$ 对每个终态都作相对误差控制。

**证明。** 取严格内窗 $I'=(l',u')\Subset I$，使 $m_*<u'/2$，以 $I'$ 做 XVIII 的全部选择，仍记正下界为 $c_R/2$。设坏集为 $q_i/p_i$ 不在 $[1/2,2]$ 内的指标，两者同时零者略去。则 $p(\mathrm{坏})+q(\mathrm{坏})\le C d_L^2$。好对上，能差误差至多 $2\log 2/L$，且 $p_i\le2q_i$。

对 XVIII §3 全部截断的核 $B'=B'_{ax}$，记
$$
 z_i=e^{2wE_i}\sum_j |B'_{ij}|^2,\qquad
 z_j^*=e^{2wE_j}\sum_i|B'_{ij}|^2.
$$
每个固定正整数 $r$，有 $\sum_i p_i z_i^r+\sum_j p_j (z_j^*)^r\le C_{r,R}$。这是 [XI §4](主控XI-差分矩.md) 的谱 Jensen，分别用于原条和反射条，以有界读数的上确界控制全部 $2r$ 个因子。只需 $L>2rw$。因此坏初态携带的截断条信号至多 $C_{r,R}p(\mathrm{坏})^{1-1/r}$。坏终态在 $I'$ 内携带的信号至多
$$
 \sum_{j\ \mathrm{坏}}\sum_{i:E_j-E_i\in I'}
                   p_i e^{2wE_i}|B'_{ij}|^2
     \le e^{Lu'}\sum_{j\ \mathrm{坏}}p_j z_j^*
     \le C_{r,R} e^{Lu'}p(\mathrm{坏})^{1-1/r}=o(1).                \tag{57}
$$
先取 $r$ 充分大使 $u'<u(1-1/r)$。此处用的是热权比，$e^{2wE_i}\le e^{2wE_j}$ 因能差为正。即使许多初态共用一个终态，反射条也只需支付一次它的列范数。

在好对上令 $\mathcal A=\{(i,k):i\text{ 好},\ \widetilde n_{i,k}(I)>K\}$。好对且不属于 $\mathcal A$ 的部分，用原核的秩估计，因每个好初态最多留下 $K M_h$ 个好终态。坏对与属于 $\mathcal A$ 的部分合并，一次性用 XVIII (53) 换成截断条的平方上界，后者按 (57) 和 XVIII (54) 估计。于是
$$
 \frac{c_R}{2}
   \le C_R\sqrt{K/P}+c_R/50
        +2C_R\sqrt{2\widetilde{\mathbb P}(\mathcal A)}+o(1).
$$
这里可沿达到待估下极限的子列取值。固定 $K$ 再取大 $P$，得 (56)。

## 2　应用到 Wilson 粗带

取 [XV §§1–3](主控XV-热谱恢复速度.md) 的两条对径整截面粗带。假设共同的平移协变以及该文使用的上轮粗历史和 [B2 定理 1](B-热迹比较.md) 输入。给定任意 $\eta>0$，取 $m=m(L)$ 使
$$
                \log D_m\ge(u+\eta)L ,
$$
例如日程上首次达到该阈值的层。选 $\gamma>0$ 足够小使 $(1-\gamma)(u+\eta)>u$，带半宽按 XV §3 取 $C_\gamma D_m^{-1+\gamma}$，裸层 $N>m$。设 $s_i$ 为两带联合密度逐点平方根的积分核奇异值，在每个字符内排序，取 $q_i=s_i^2$，总和一。由 XV (26) **第一式**及该文 §3，
$$
       d_L^2\le C_\gamma L^2 D_m^{-1+\gamma}
                           +C_\gamma L^4 e^{-c_\gamma D_m^{\gamma/2}} .
$$
这里 B2 的固定正时间界和单调性已给 $\log Z_{L/2}\le CL^3$。所以 (55) 成立。

**推论。** 若只用上述两带粗场的奇异值平方及字符，能在一个正窗使 $\widetilde n_{i,k}$ 沿物理子列依概率紧，则逐相 $\Delta\ge u/4$。也可以不用共同平移协变，去掉字符标记，按全序配对并以 $\widetilde n_i(I)/L^3$ 的紧性代替。证明将好初态保留的好终态总数界改成 $K L^3$，对例外初态直接用 $z_i$ 的二次矩即可。

(55) 对一般近似谱仅为充分精度。这里仍以随盒长指数增长的分辨率读取，未取得固定层上的这一重数判据。尤其没有从有限格紧性、固定盒谱离散性或高温热迹上界推出大盒上的紧性。
