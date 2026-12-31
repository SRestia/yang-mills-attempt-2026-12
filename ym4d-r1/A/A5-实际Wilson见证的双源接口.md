# 同一 Wilson 构造的带源局域化与时轴检验

本节核对 [A4](A4-单标记局域化与两源交换.md) (19)–(20) 的来源，并在**选日程时**加入 [A3](A3-局域边缘密度与覆盖控制.md) 所需的阈值。所有公开源文件都指 [11 月 4 日提交 c1bb5a5 的 lean/](https://github.com/yang-mills-group/OpenAI-YM-20261104/tree/c1bb5a5566b2bad9d593980d470439f815895317/lean)。下文把所列内部定理作为数学输入，未在本地重演形式化或将本节加入库。A1–A4 的真空接口在这版的 YM/RG/{History,PathActions,Masks,Activities,Block} 与 YM/Lattice/{Scale,Support} 中同名，已与十月版对照。采用实际群单连通且李代数单的情形，单连通只用于 A2。有限中心商另需填补论证。

## 1　同一构造、两锚点、同一观测核

[PublishedLattice](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/WilsonProof/PublishedLattice.lean#L11-L34) 的格点族正是 $C=E.\mathrm{paths.family}$，其中 $E$ 为 [WilsonGraphPaperCorrelations](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Integration/WilsonGraphPaperCorrelations.lean#L56-L87) 的 construction，类型见 [World](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/SignedWilsonExpansion/Public/World.lean#L43-L49)。本节前两节对**任意**这种 $E$ 成立。

设 $R=E.\mathrm{paths}$，是一个 Legato.Run。[Run.again](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/FullVolume/Cross.lean#L30-L76) 作用在原 $R$ 上给 $R.\mathrm{Ties}$。其中 scrim 的 [costs 与 back](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/MergeProof/Biscuit.lean#L29-L34) 正是带源的 Geyser 以及 $1\le r_m$。同时有 $C.\mathrm{Makes}$。此处没有重新调用另一个存在性构造。

固定原始级数 $d$，$m\ge C.\mathrm{ref}(d)$，$N>m$。令 $x_1,x_2$ 在 $m$ 格上的距离至少 $B_m^2$。沿格距比嵌入细格得 $o_j(i)$，$m\le j\le N$。按 [Paddle](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/MergeProof/Paddle.lean#L12-L25) 得 Migrating 和 Drake，单射给 Occupancy。标记环取 [Stock.census](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Overlay/Terminal.lean#L25-L30) 在二元集上的全部子集，正是 $z_1^2=z_2^2=0$ 的交换环。令 $A_i$ 为两个原始标签 $v_i$ 在 $o_N(i)$ 的 $C.O$，也允许作用一个有符号坐标变换及复共轭。取足够大的固定 $a>0$ 控制两个标签的 coeffSize。

用 [Glacier.occurs 的证明第 30–41 行](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/MergeProof/Glacier.lean#L30-L43)。它取真实轨道上的 Course 与 $\mathrm{Accent.birth}$，从实际未归一密度乘 $\prod(1+z_iA_i)$ 开始，按原核逐层推前得 $q_j$。可积性来自有限裸格连续性。每个标记的价格取 [Traps.stockpit、stocking](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/MergeProof/Traps.lean#L20-L27) 的
$$
 w=\mathrm{plumR}(C,d,a,m)>0 .
$$
这与 $p,N$ 及位置无关。所需 moneys 不等式见 stocking，Occupancy 与价格的合用可对照 YM/MergeProof/Balloon.lean 第 30–40 行。关键在取出 Glacier 证明中名为 $hS$ 的中间结论。由 [Badlands.Geyser.at](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/MergeProof/Badlands.lean#L31-L55) 在 $j=m$ 处直接得到 Served，而后续 vista 估总积分的结论会丢失局域信息。marines 给 $\mathrm{march}(w,\phi,m,m)=w$，$N>m$ 给 topPitch 正是 $\sigma_m=\mathrm{supportExponent}_m$。

## 2　逐项还原和定价

[Accent.lean 第 12–46 行](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/MergeProof/Accent.lean#L12-L46) 的 restore 展开即 A4 (19)。除去真空标量后指数部分为原作用、各 indexX 的单标记以及 H 的双标记。覆盖部分按 Box 即支持和清单合并，含真空的 bar、单标记 Ktone 和 K 的双标记。合并不影响相容覆盖，因同一非空支持至多用一次；合并前的绝对上界也可由三角不等式给合并后沿用。

- 双标记的 Carton.exp、flag 都要求 Borne，给 UsesFinal 和 Scoped，后者见 [Nil.lean](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Push/GRID_APPROXIMATION/Nil.lean#L47-L80)。Flow.permits 给非空清单及支持内全部旗恰等于清单。由 Towed、wordsPrice 和 [Hit](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Ac/Tree.lean#L12-L16)，固定 $x_1$，H 和 K 各自有 $\sum e^{\sigma_m s}\|w_{12}\|_\infty\le w^{-2}$。因为非零双标记支持必含 $x_1$，没有格点总数因子。
- 单标记用 [Source/Construction.lean](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Source/Construction.lean#L44-L72) 的 calibrated、normalized 及 [Source/Insertion.lean](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Source/Insertion.lean#L31-L110) 的 Based。记 $P_j=(C.\mathrm{factory}\ d\ N\ p).\mathrm{entries}\ j\ (\mathrm{terminal}^{-1}v_i)$，即 YM/Next/RANK/Insiders.lean 第 22 行的 parcel。由 normalized 及 back，
$$
 \|P_m.x\|_{\rm coeff}\le a\prod_{j=C.\mathrm{ref}(d)+1}^m\mathrm{columns}_j .
$$
  单标记为 $a_m^{-d}$ 倍的 exponentialEntry 和 forced profile 的平移或反射，见 Badlands 第 31–33 行及 YM/MergeProof/{Domino,Cashew}.lean 的 radiant、sunny、alto。Format 和 cap 的 remBound 对正则余项、强制项分别给以 $e^{\sigma_m s}$ 计价的绝对预算，后者还有 forcedAllowance 的平方根。正则余项只需在健康支撑上取零阶 supBounds。上述有限乘积控制预算。强制项受 forcing、carried、supported 限制，正则项受 origin 限制。剩下指数中的常数可挂在锚点，局部基的有限支撑可并入锚点，它们均按固定层的有限常数计价。

由此 A4 (19)–(20) 成立，$\sigma_*=\sigma_m$，$C_*$ 允许依赖 $m,d,a$ 和已固定的 $R$。这一步无需 $\sigma_m$ 大，也不需要带源微分穿越旗切面。

## 3　同时满足数值条件的日程选择

**整除。** 令 $D_j=a_j^{-1}$，由 [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Lattice/Scale.lean#L21-L129) 的 Gentle 与四整除，每个 $D_j$ 奇且 $\log D_{j+1}/\log D_j\to1$。此处用 F 组建议。A3 的 $D$ 取 $\lceil\log^2 H_m\rceil$，固定阶段的大常数都可改由提高 $H_m$ 门槛吸收。取最小 $k$ 使 $D_k\ge D^{12}$。$H_m=\bar\beta+\kappa_G\log D_m$，故对充分大 $m$ 有 $k\le m$，且 $D_k\le D^{13}$。取 $T=D_k$，则 $2T\mid L_p D_m$ 对所有 $p$ 成立，格长下界也自动满足。无需重新抽取周期。

**选择时提高门槛。** 对固定群与固定阶段表 $s$ 定义有限的 $F(s,j)$。要求 $H\ge F(s,j)$ 时对 $J_{m+1}=j$，A3–A4 所需的全部大 $H$ 条件满足。只需考虑 $J_m=j,j-1$ 两种，见 [History.Fits](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/RG/History.lean#L88-L115)。A4 的小参数 $\epsilon$ 和标记缩小系数 $\zeta$ 在定层后再取，不对 $F$ 追加依赖 $C_*$ 的要求。可另令 A3 (8) 中误差不超过 $H^{-1/11}$，失败概率不超过 $\exp(-P^{1/6})$，因每阶段先对所有充分大 $H$ 成立即可。因而所选运行的各充分深层使用同一数值精度。此处还没有要求 A4 的红外指数跨层统一。

下面是与十一月公开构造同步的存在性论证。任意这样的 $F$ 都可作已知实函数。照 [FundedOriginalVacuumPaths.lean 第 24–43 行](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Integration/FundedOriginalVacuumPaths.lean#L24-L43)，把其中 guard 一律换成 $F$。预测是 $F(M.p,\cdot)\le A.\mathrm{delay.betaEntry}$，购买只把 betaEntry 换成原值和 $F(\mathrm{ThroughLaunch.raise}\ s\ l,\cdot)$ 的逐点最大值，购买证明只用偏序。用同文件所配的 of_prepaid、from_guard 转入 WilsonFundedWindowMenu.AllPrices。取得的 $R$ 有 $R.\mathrm{alloy.B.valid.pays}$，由 [Price/Intent.lean 第 145–162 行](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Price/Intent.lean#L145-L162) 及 stage 得
$$
 F(R.\mathrm{metals.p}, J_{m+1})\le\hat\beta_m\qquad(m\ge0).
$$

实际的选择点可以近端定位，不需改动日程定理。下列每次传递保留同一个 $E$。

1. 用 [H7JointVisionWeakBookElection.original](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/WilsonProof/NativeSupport/PhysicalMatching/H7JointVisionWeakBookElection.lean#L27-L57) 代替其末尾的 atCosts。BB 取原 H7 预测和上述预测的 Together，按同段 joint 合并价格。因此同时得到 PaidP、原预算以及新门槛。
2. 在 [PreElectedPublication.original](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/WilsonProof/NativeSupport/ContinuumConstruction/PreElectedPublication.lean#L125-L140) 第 128 行用这三个结论。第 129 行定义的 $E$ 便带新门槛。其余行对这个 $E$ 直接给出 row 及全部 pick。
3. 同目录 [PreElectedMeasuredPublication](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/WilsonProof/NativeSupport/ContinuumConstruction/PreElectedMeasuredPublication.lean#L68-L84) 的 measuredOriginal 及 [StageTemplateTariff](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/WilsonProof/NativeSupport/ContinuumConstruction/StageTemplateTariff.lean#L166-L171) 的 originalPaper 都只是给传入的 $E$ 增加性质。
4. 固定原 perspective 与 nominated，用 [WilsonGraphPaperElectedShapeEstimates.paperOn](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Integration/WilsonGraphPaperElectedShapeEstimates.lean#L44-L63) 第 50 行接同一个 $E$，用 [WilsonGraphPaperPublishedCorrelation.original](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Integration/WilsonGraphPaperPublishedCorrelation.lean#L189-L218) 末尾的 onRun 得到 Paper 所要求的全部性质。故可在 WilsonGraphPaperCorrelations.construction 选取时选这个更强的存在见证，并沿用 funding 与 rowBefore 证明所需的全部前提。

这是**存在**具备额外数值门槛且保有原 Paper 证明所需性质的见证。并没有证明一个预先取定的非构造性 choose 满足该门槛，或两个独立选法的连续理论相同。下文从一开始作此选择，在后续提取中只接受同一 $E$ 的标签及矩。若不采用这项加强，则在 A3 数值条件成立的任意既定层仍可作同样推论。

## 4　只含一次带源局域密度的可检验判据

按 [E 组的接口](../E/接口.md)，取同一混合族原始四级向量 $v$ 映到 $T^E_{00}$，其时间反射伴随记作 $v^\dagger$。阶数 $d=4$。这一步用存在原像，暂不需知道 $v$ 在不同参考选择中的系数。若使用 [E 组固定模板](../E/固定模板.md) 的另一个判据，可把这对标签换成该文的应力差及其伴随。固定满足上文条件的一个 $m$。取正整数 $t$，$l=tD_m$，$R_t=\lfloor l/4\rfloor$，$M_t=\exp(\eta l)$，$\eta>0$ 足够小。取第 $m$ 层观测窗口 $W(R_t)$，对所给原始标签在窗口中心只算 A4 (24) 的**一个**导数并投影到模长 $\le M_t$ 闭盘，记为 $b_{t,v}$。这个量仍可依赖 $N,p$。令
$$
 Q_{N,p}(t)=
 \operatorname{Cov}_\mu\!\left(
 b_{t,v^\dagger}(0),
 b_{t,v}(l e_0)-b_{t,v}((l+D_m)e_0)
 \right).
$$
$t$ 足大且 $L_p>4(t+1)$，两个距离都满足 §1。$N>m$ 下用 A4 (23) 两次得
$$
 \big|Q_{N,p}(t)-[G_{N,p}(t)-G_{N,p}(t+1)]\big|
 \le C_m e^{-c_m l} ,                                                     \tag{31}
$$
其中 $G_{N,p}$ 是对应实际 Wilson 插入的协方差。整点沿嵌入对齐，$tD_N$ 正是裸格坐标；平移不变性消掉均值项。无相混用或接触项。

取规定的先网格后物理体积极限，后一极限沿该见证规定的子列 $p_j$。令
$$
 q(t)=\limsup_{j\to\infty}\limsup_{N\to\infty}|Q_{N,p_j}(t)|.
$$
由分离点极限、正谱表示及 (31)，
$$
 \left|q(t)-\int_{E>0}e^{-tE}(1-e^{-E})\,d\bar\nu(E)\right|
 \le C_m e^{-c_m D_m t}.                                                 \tag{32}
$$
这里 $\bar\nu$ 是混合族的相平均。无须粗场、条件均值或 $Q$ 本身有极限。故沿任一无穷整数列有 $q(t)\le e^{-b t+o(t)}$，便由 [主文能量密度判据](../能量密度与全谱.md) 得几乎每相物理谱隙 $\ge\tfrac12\min(b,c_mD_m)$。反过来，若几乎每相有共同的正谱隙下界，(32) 给 $q$ 指数衰减。

(32) 把高频推前中出现的混合源、强制项的有符号权和极端条件读数都消进了指数小误差。它要求的是同一粗概率中两个**有界**局部函数的协方差，界 $M_t$ 可以按任意充分小的指数增长。尚无该协方差的指数估计。A1–A3 是运行逆耦合的标定，不能把它们代入 (32) 右边取代应力源。
