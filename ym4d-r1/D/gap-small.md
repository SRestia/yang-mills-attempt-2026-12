# 缓慢增长空间环的中性间隙候选（证明未完成）

本节直接分析无限时长的 Wilson 转移，避免从积分谱密度的零极限推断最小本征值。目标是得到非阿贝尔规范群中同时包括中心电通量退简并和中性胶球尺度的严格小体积公式。物理思路见 [Lüscher 1983 的小体积方法](https://www.sciencedirect.com/science/article/pii/0550321383904364) 及 [Ziemann 的历史与弱耦合讨论](https://www-library.desy.de/preparch/desy/postpr/1986/desy86-109.pdf)。下面的离散时间及增长盒估计是本轮推导，未作首创判断，尚需独立验算。

## 1　结果与参数

$G$ 为任意紧连通单 Lie 群，$W$、内积、$d$ 如 [weakboxes.md](weakboxes.md)。空间为 $N^3$ 正周期立方格，$N\ge3$，点数 $V=N^3$，时间不限制。沿用 [proof.md §2](proof.md) 的转移 $T$，每个时间面卷积核已除以其 Haar 总积分。令
$$
 \gamma(p)=2\operatorname{arsinh}\Big(\sqrt{\sum_{i=1}^3 4\sin^2(p_i/2)}/2\Big),\quad
 \Lambda=\exp\big(-d\sum_{p\in(2\pi/N)\mathbb Z_N^3}\gamma(p)\big),\quad
 h=\beta^{-1/3}/N.
$$
考虑 $\mathfrak g^3$ 上的矩阵 Schrödinger 算子
$$
 \mathcal H=-\tfrac12\Delta+\mathcal V,\qquad
 \mathcal V(X)=\tfrac12\sum_{i<j}|[X_i,X_j]|^2.
$$
取同时伴随作用不变子空间中的本征值 $\mu_0<\mu_1\le\cdots$，含重数。对任意空间中心电通量标签 $\chi\in\widehat{Z(G)^3}$，$\lambda_j^\chi$ 表 $T$ 在该物理扇区按降序排列的本征值，从零计。

**待证小体积公式，不能引用为结果。** 存在 $\delta>0$，使 $\beta\to\infty$ 时，任意固定 $j$ 一致于 $3\le N\le\beta^\delta$，
$$
 \lambda_j^\chi/\Lambda=1-h\,\mu_j+o(h).                    \tag{1}
$$
若 (1) 成立，则中性子空间真实第一间隙满足
$$
 m_{\rm neut}=\frac{\mu_1-\mu_0+o(1)}{N\,\beta^{1/3}}.
$$
若中心非平凡，各非平凡电通量底与真空间的距离均为 $o(h)$，不要把全空间间隙误当中性间隙。无中心时 (1) 给出全物理空间的固定低能谱。

**统一记号。** $P$ 在各处代表不超过 $C(1+N)^C$ 的因子，可取大，指数只依赖群和表示，且只作有限次运算。以下先选 $0<\rho<1/100$ 小于 §4 近对易指数的四分之一，再取 $\eta=\rho/100$。最后选 $\delta$ 足够小，使每个出现的固定 $P\beta^{-\epsilon}$ 在 $\epsilon>0$ 有严格余量处都趋零。特别所有 $P$ 可取 $\le\beta^{\eta/10}$，并使 $V\log\beta=o(\beta^{\eta})$。绝对值至多 $e^{-c\beta^{2\eta}}$ 的核余项在乘 $\Lambda^{-1}\le e^{CV}$ 及 $e^{CV\log\beta}$ 后仍为 $o(h^k)$，任意固定 $k$。所有距离取双不变乘积度量，切空间用全边 $\ell^2$ 范数。

## 2　低频算子的紧性

写
$$
 K_h^{(c)}=e^{-ch\mathcal V/2}\,e^{h\Delta/2}\,e^{-ch\mathcal V/2},
 \qquad c\to1,\quad 1/2<c<2 .
$$
有不依赖 $h,c$ 的 $c_1>0$ 使对所有 $f$
$$
 \langle f,(1-K_h^{(c)}) f\rangle
 \ge c_1\int \min\{h|X|,1\}|f(X)|^2\,dX.                \tag{2}
$$
证明时固定不同的 $i,j$。先在 Fourier 空间丢掉 $j$ 以外的动能，算子增大。固定其余坐标后用核非负取 $|f|$，只保留 $|[X_i,X_j]|^2/2$ 的势。由于 Lie 代数中心为零，$\|\mathrm{ad} X_i\|\ge c_2 |X_i|$。沿 $X_j$ 的一个奇异方向得到一维 Gaussian 卷积（方差 $h$）两侧乘 $e^{-c h \sigma^2 x^2/4}$。算子范数为 $\exp(-\operatorname{arsinh}(\sqrt c h\sigma/2))$。这由代入正 Gaussian 本征函数、再用正核 Schur 估计立即可验。其余方向范数至多一。三种 $i$ 平均得 (2)。

若 $\|f_h\|\le1$ 且 $\langle f_h,(1-K_h^{(c)})f_h\rangle=O(h)$，(2) 给空间尾平方范数在 $R<1/h$ 外至多 $C/R$。精确分解
$$
 \int(1-e^{-ch\mathcal V})|f_h|^2+
 \int(1-e^{-h|p|^2/2})\,|\widehat{e^{-ch\mathcal V/2}f_h}(p)|^2
$$
表明 $e^{-ch\mathcal V/2}f_h-f_h=o_{L^2}(1)$，且有 Fourier 紧性。故 $h\downarrow0$ 时这样的向量列预紧。截断 $X,p$ 后下极限给 $\mathcal H$ 的闭二次型，光滑紧支撑上除以 $h$ 收敛到该型。用相同的振子下界，$\mathcal H$ 的型控制 $\int|X||f|^2$ 及梯度平方，故有紧预解式；正热核保证唯一正基态，它同时伴随不变。光滑紧支撑函数经群平均后在不变闭型中仍稠密。极小极大于是给
$$
 \min_{\dim W=j+1}\max_{f\in W,\ \|f\|=1}
    \langle f,(1-K_h^{(c)})f\rangle
       = h(\mu_j+o(1))                                      \tag{3}
$$
在不变空间成立。若暂不知极小值达到，左边写下确界即可；下界取近极小正交基，用预紧和型下极限，故无需假设离散步的谱。

## 3　任意场附近的局部范数

暂在全空间，不作规范投影。令 $U$ 是配置，$S(U)=\sum_{f\ \mathrm{空间}} W(U_f)$。转移为两侧乘 $e^{-\beta S/2}$ 的归一化热型卷积 $K$。其核实、非负、算子半正定。记 $r=\beta^{-3/10}$。先在任意半径 $Cr$ 的球估算限制的算子范数。若球中没有所有面距 $\le\beta^{-1/3}$ 的点，因 $\|K\|=1$，范数至多 $e^{-c\beta^{1/3}}$。否则以一个这样的小面点 $U_*$ 为中心，放大固定常数倍半径。用 $U_e=\exp(x_e)U_{*,e}$ 和乘测度平方根转换到 Lebesgue 空间。

* 卷积。在 $\|x-y\|\le\beta^{-1/2+\eta}$ 内，卷积核（两侧已含坐标测度平方根）至多为欧氏 Gaussian 卷积核
$$
 ( \beta/(2\pi))^{3dV/2}\exp(-\beta\|x-y\|^2/2)
$$
乘 $1+O(P(\beta^{-1}+r^2\beta^{2\eta}))$。单边积分常数为 $c_0(2\pi/\beta)^{d/2}(1+O(\beta^{-1}))$，由原点偶展开和 Gaussian 尾得出。核指数误差因正规坐标度量为 $I+O(r^2)$ 及 $W(\exp z)=|z|^2/2+O(|z|^4)$ 而有上述界。远处核的算子范数至多 $e^{-c\beta^{2\eta}}$，可直接用绝对核上界 $e^{CV\log\beta-c\beta^{2\eta}}$ 和有限体积。
* 磁项。设 $F$ 是在 $U_*$ 的空间面曲率对数向量，$C_*$ 为在该点的微分。球内
$$
 S(U)\ge (1-O(\beta^{-1/10}))\|F+C_*x\|^2/2-C\beta^{1/10}r^4.
$$
因为每个面光滑展开的余项总范数 $\le C\|x\|^2$，用平方差的 Young 不等式，且各面距均 $O(r)$。乘 $\beta$ 后附加误差仍 $O(\beta^{-1/10})$。
* 仿射 Gaussian。将积分域扩至全空间并平移消去 $F$ 在像内的分量，像外的常数只会减小核。由 §2 的振子范数，限制范数至多
$$
 \exp\!\left[-\sum_j\operatorname{arsinh}(\sigma_j(C_*)/2)
                   +O(P\beta^{-1/10})\right]+e^{-c\beta^{2\eta}}.    \tag{4}
$$
这里包含零奇异值，与自由方向卷积范数一相符。取绝对值只用于非负核上界，无需试探函数为正。

## 4　非中央平坦轨道被压低

沿空间坐标树固定规范。与 [weakboxes.md §4](weakboxes.md) 相同，任意小面点与某个平坦场的全边距离 $\le P\beta^{-\nu}$，某固定 $\nu>0$。只需把六个交换子改为三个，近对易距离定理作用于 $G^3$；规范变换保持范数。由矩阵奇异值的 Lipschitz 性，(4) 的和可换成平坦场的相应和，另付 $O(P\beta^{-\nu})$。平坦场可取三个根圈 $H_i$ 对易、仅绕边取 $H_i$ 的代表。在伴随角 $\theta(\alpha)$ 的 Fourier 模上，空间曲率微分有两个奇异值等于 $\sqrt{\lambda_{m,\theta}}$，剩下的为零，故和为
$$
 \sum_{\alpha=1}^d\sum_m
       \gamma((2\pi m+\theta(\alpha))/N).
$$
各角组与无角和的差非负且至少 $c|\theta|/N$。证明如下。函数
$g(\lambda)=2\operatorname{arsinh}(\sqrt\lambda/2)$
的导数为 $(\lambda(\lambda+4))^{-1/2}$。把两因子各写 Laplace 积分并卷积可得
$g(\lambda)=\int_0^\infty(1-e^{-t\lambda})\,d\nu_*(t)$，
其中密度非负，$t\ge1$ 时至少 $ct^{-3/2}$，因为卷积内可只取含指数 $e^{-4u}$ 的变量 $0\le u\le1/2$。换入热迹，差是无角热迹减扭曲热迹的积分，按绕数非负。当 $t\ge C N^2/|\theta|^2$，居中频率上界使后一热迹 $\le 1/2$，前者 $\ge1$，积分即给所需下界。

令 $\mathcal O$ 为所有中央根圈平坦场的规范轨道并。对平坦场，有 $\mathrm{dist}(U,\mathcal O)\le P\max_\alpha|\theta(\alpha)|$，因为 $\operatorname{Ad}$ 的核为有限中心，且其微分单射；把三个绕边值换成最近的中央值即可。于是若局部球的考察区域离 $\mathcal O$ 至少 $\beta^{-\rho}$，限制到此区域的算子范数至多
$$
 \Lambda(1-P^{-1}\beta^{-\rho}).                           \tag{5}
$$
这里 $\rho<\nu/4$，在 (4) 中所有 $P$ 损失均按 §1 缩小 $\delta$。有近对易元组不在共同极大环面也无妨。

**局部到整体。** 可在全配置空间取平方和为一的实局部化函数，支撑于上述 $Cr$ 球，且
$$
 \sum_j|\phi_j(U)-\phi_j(U')|^2\le P r^{-2}\,\mathrm{dist}(U,U')^2.
$$
具体地在单边群上用半径 $r/\sqrt{3V}$ 的极大分离网和归一化帐篷函数，再取张量积，微分平方范数相加，不损张量积个数。对任意对称核有精确余项
$$
 \langle f,Tf\rangle-\sum_j\langle\phi_j f,T\phi_j f\rangle
 =\tfrac12\iint \overline{f(U)}T(U,U')f(U')\sum_j|\phi_j(U)-\phi_j(U')|^2 .
$$
在距离 $\le\beta^{-1/2+\eta}$ 处以 $\langle|f|,T|f|\rangle\le\|T\|\|f\|^2$ 吸收，远处按 §3。误差因子为 $P\beta^{-2/5+2\eta}=o(h)$。先在全空间由 (4) 及热迹非负差得到 $\|T\|\le(1+o(1))\Lambda$，然后在支撑远离中央的向量上得到 (5)（可再缩小常数）。之后用距离 $\mathrm{dist}(U,\mathcal O_z)$ 的光滑截断作平方和分割，每个中央轨道 $\mathcal O_z$ 取内半径 $\beta^{-\rho}$、外半径 $2\beta^{-\rho}$，配一个外部函数。这些管彼此分离，因为绕圈 Lipschitz 常数至多 $\sqrt N$ 而不同中心元距离有正下界。各函数规范不变且由中心群互相置换，平方和导数界仍适用。内管之间因而只需逐管研究，局部化误差为 $o(h)\Lambda$。




## 5　缺口和停止点

§§2–4 是对候选公式的准备工作。缺少的是中央轨道管内的算子比较。形式上，根固定规范切片里将空间边场写成 $A_i+B_e$，$A_i$ 常数，$B$ 既无常数分量又正交于梯度。取 $A_i=h X_i$ 后，动能宽度为 $\sqrt h$，磁势的常数部分给 $h\mathcal V(X)$。其余部分的 Gaussian 基态给 $\Lambda$。但若把混合项逐项取绝对值，主误差含 $\beta\langle dB,[A,B]\rangle$，在 $B=O(\beta^{-1/2})$ 下与 $h$ 同阶；必须先对高频基态投影消去其线性项，再控制跨高频激发的二阶价格。切片上规范积分的 Jacobian、时间卷积降维与这个投影的误差须共同小于 $h$，仅有配分函数积分界不够。本稿未完成这部分，由此也没有推出 (1)。
