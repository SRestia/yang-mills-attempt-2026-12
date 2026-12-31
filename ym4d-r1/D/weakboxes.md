# 弱耦合缓增盒上的副本奇投影下界

这是一次固定盒检验，结论方向为排除过小的盒。没有排除物理尺度盒。这里独立取紧连通、Lie 代数非交换且单的 Lie 群 $G$、有限维忠实酉表示 $R$、Haar 概率和正 Wilson 权 $e^{-\beta W}$，$W=1-\operatorname{ReTr}(R)/\dim R$，度量取 $W$ 在单位元处的 Hessian。记 $d=\dim G$。$Z$ 为原始配分函数，$F=\log Z$，时间边为 $n$，其余三边略写为 $s$。

**命题。** 给定有限的长宽比上界，存在 $\delta>0,\beta_0<\infty$，使得 $\beta\ge\beta_0$、四边至少为 3、最长边 $L\le\beta^\delta$ 时，
$$
D=2F(n,s)-F(2n,s)\ge (d/5)\log\beta .
$$
因此交换奇投影占两副本全迹的比例 $(1-e^{-D})/2$ 趋向 $1/2$。这比“某个固定微观盒的种子条件失效”多出允许盒长增长及适用于所有这些群，包括无中心群。结果只使用有限格。不声称已查明优先权。

### 1　先把第一本征值换成长时长

定向边变量 $U_e$ 反向取逆，$U_f$ 为沿正方形边界的有序乘积，$Z=\int\prod_f e^{-\beta W(U_f)}\prod_e dU_e$，每面计一次。为说明正传递，在空间切片的 Haar 平方可积函数空间上用 $B$ 乘全部空间面权的平方根，用 $K$ 逐空间边卷积原始面权 $e^{-\beta W}$，不用另归一化。单边卷积半正定，因为指数展开为 $R\oplus\bar R$ 各张量幂角色的非负组合，每个角色核均为矩阵元的 Gram 核。时间边积分给切片规范群平均正交投影，后者与 $B,K$ 交换。故 $T=BKB$ 限于规范不变空间时 $Z(n,s)=\operatorname{Tr}T^n$。核连续且底空间紧，二次幂已为迹类，所用长度均至少为三。以物理传递矩阵的首本征值为 $\lambda_0$。因归一后本征值均在 $[0,1]$，有
$$
D\ge F(n,s)-n\log\lambda_0\ge F(n,s)-\tfrac18 F(8n,s).
$$
故只要对两环的配分函数分别给出下、上界，且所有体积项完全相同。下文统一用四边 $N_1,\dots,N_4\asymp L$、$V=\prod N_i$，允许放宽固定的长宽比常数八倍。$c,C$ 允许依赖群、表示、长宽比。

### 2　标量行列式估计

给出四条环路上的任意相位 $\theta_i\in[-\pi,\pi]$，设
$$
\lambda_{m,\theta}=\sum_i4\sin^2\!\left(\frac{2\pi m_i+\theta_i}{2N_i}\right),
\qquad D_\theta=\prod_{m\ne0}\lambda_{m,\theta},
$$
其中 $m_i$ 跑遍 $\mathbb Z/N_i$，即使 $\theta\ne0$ 也去掉 $m=0$。有同一常数 $\mathfrak f$ 使
$$
\log D_\theta=V\mathfrak f+2\log L+O(1),\qquad
\mathfrak f=\int_{[-\pi,\pi]^4}\!\log\!\left(\sum_i4\sin^2(p_i/2)\right)\frac{d^4p}{(2\pi)^4}.
\tag{1}
$$
以下为免出现小特征值不一致，直接证明。$p_t(y)$ 为无限格上每一邻方向跳率为 1 的连续时间简单随机游走核，$H_\theta(t)=\sum_m e^{-t\lambda_{m,\theta}}$。按绕数展开
$$
|H_\theta(t)-V p_t(0)|\le V\sum_{k\ne0}p_t(k_1N_1,\dots,k_4N_4).
$$
$t\le1$ 时八阶矩至多 $Ct$，故上界 $CVt/L^8$。$1\le t\le L^2$ 时 $p_t(0)\le Ct^{-2}$ 由 Fourier 积分可见，八阶矩至多 $Ct^4$ 由 Poisson 生成函数展开可见。半时卷积中至少一段位移 $\ge|y|/2$，故 $p_t(y)\le Ct^2/|y|^8$，上界 $Ct^2/L^4$。$t\ge L^2$ 时去掉 $m=0$ 的热迹至多 $C e^{-ct/L^2}$，因居中频率有 $\lambda_{m,\theta}\ge c|m|^2/L^2$。由
$$
\log D_\theta-V\mathfrak f
=\int_0^\infty
\big[V p_t(0)-H_\theta(t)+e^{-t\lambda_{0,\theta}}-e^{-t}\big]\,\frac{dt}{t}
$$
得 (1)。确实 $[1,L^2]$ 上 $e^{-t\lambda_{0,\theta}}$ 积分贡献 $2\log L+O(1)$，其余误差可积且一致。此步骤和二维 F3G 两时长消体相的行列式处理同源，按全部四方向的绕数直接控制。

### 3　树规和切空间体积

取一棵不含绕边的坐标树。根到每点依次沿四个正方向走至代表元，代表元坐标取 $0,\ldots,N_i-1$。固定树边为单位元后其余 $3V+1$ 条边仍以 Haar 概率乘积积分。这是沿树从根递次换元并积掉相应规范变量的结果。任意一组对易元组 $H=(H_i)\in G^4$ 给平坦背景 $U^H$，只在沿 $i$ 绕边取 $H_i$。以下用 $U_e=\exp(x_e)U^H_e$，树边变量恒为零。$B$ 记这个树规向量空间，在全边空间 $E=\mathfrak g^{4V}$ 中视作坐标子空间，维数 $M=(3V+1)d$。

本节 $D,C$ 在算子位置分别表示协变差分和线性化曲率，区别于第 1 节纯度的负对数 $D$ 及估计中的泛常数 $C$。记 $D$ 为背景协变差分，$D_r$ 为其定义域限制到根值为零的点场，$C$ 为对数面曲率的线性化。具体地，以 $L_i f(x)=\operatorname{Ad}(U^H_{x,i})f(x+e_i)$，则 $(Du)_i=(1-L_i)u$，$(Cx)_{ij}=(1-L_j)x_i-(1-L_i)x_j$。平坦性使 $L_i$ 交换，$CD=0$。令 $S=(\operatorname{im}D_r)^\perp$，$P:B\to S$ 为正交投影，$\dim S=M$。有
$$
dx=J_H\,dy,\qquad y=Px,\qquad
J_H=\sqrt{\det(D_r^*D_r)},\qquad \|P^{-1}\|\le C V .
\tag{2}
$$
确实 $D_r$ 在树边坐标上的方块按树序是行列式模 1 的三角矩阵。将 $D_r$ 的列接上 $B$ 的坐标基求行列式，绝对值一方面为 1，另一方面为 $J_H|\det P|$。解 $x=y+D_r u$ 使树边分量消失时，$u$ 由树路径求和，故逆范数界成立。

在复化 Lie 代数上一同对角化四个 $\operatorname{Ad}H_i$，各有共同标号 $\alpha=1,\ldots,d$ 和相位组 $\theta(\alpha)$。无需假定 $H_i$ 本身位于公共极大环面。设 $\mathcal D_H=\prod_\alpha D_{\theta(\alpha)}$。在每组扭曲 Fourier 模下，差分的符号为四维向量 $\xi$，满足 $|\xi|^2=\lambda_{m,\theta(\alpha)}$。$C$ 的符号为 $\xi\wedge$，故 $C^*C$ 在每个非零频率向量上给三重 $\lambda_{m,\theta}$ 和一重零。取出每个 $\alpha$ 的 $m\ne0$ 部分，得到 $p=3(V-1)d$ 个正本征值，乘积 $\mathcal D_H^3$，最小值至少 $c/L^2$。对应正谱在 $S$ 内，由实对称对角化可取维数 $p$ 的实子空间 $S_>$，即使频率有并列也只需按重数选取。$S_<$ 为剩下 $4d$ 维。$H=1$ 时 $S_<$ 即为 $C|_S$ 的核。

有
$$
J_H\le C\mathcal D_H^{1/2},\qquad
J_1=V^{-d/2}\mathcal D_1^{1/2}.
\tag{3}
$$
第一式对 $D^*D$ 限制根值为零后按极小极大，行列式至多为最大的 $(V-1)d$ 个本征值之积；与去掉每个相位组的 $m=0$ 相比，至多换回 $d$ 个 $O(L^{-2})$ 本征值，换去的各至少 $cL^{-2}$。第二式是普通标量 Laplacian 的余子式等于非零特征值之积除以 $V$，再取 $d$ 份。

### 4　小曲率盒的统一上界

取 $r=\beta^{-a}$，其中 $0<a<1/100$ 稍后进一步缩小。若任一面的离单位元距离超过 $\beta^{-1/3}$，整块对配分函数贡献至多 $\exp(-c\beta^{1/3})$，因为 $W(g)\ge c\,d(1,g)^2$。否则，每一非绕边在树规中离单位元至多 $CL^2\beta^{-1/3}$，沿 $i$ 绕边离基点的第 $i$ 整圈平行移动 $h_i$ 至多同一数量级，且任意 $[h_i,h_j]$ 离单位元也至多此量。验证时将树路径和该边组成的路径与标准按坐标排序路径比较，至多交换 $CL^2$ 对相邻异向步，每次只损一个共轭面距，绕时同样按坐标排序，整圈交换至多需 $CL^2$ 次。

对紧实解析流形 $G^4$ 上的近对易四元组，用 [经典 Łojasiewicz 距离不等式及其适用范围](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/improved-effective-lojasiewicz-inequality-and-applications/022BF859F5714FDA8050F6DC1992E48B) 得到离某个对易四元组的距离 $\le C(L^2\beta^{-1/3})^\nu$，其中 $\nu>0$ 只依赖群与表示。所用函数是六个交换子上 $W$ 的和，零集正是对易元组，有限坐标覆盖给统一指数。可先取 $a<\nu/8$，再令 $\delta$ 充分小。于是全部上述树规场落入至多 $Cr^{-4d}$ 个平坦背景坐标盒 $\max_e|x_e|\le Cr$，用 $G^4$ 中对易元组集的极大分离网即可。

记 $c_0$ 为概率 Haar 测度在原点正交指数坐标的密度。盒内测度至多
$$
c_0^{3V+1} e^{CVr^2} J_H\,dy.
$$
令 $\Phi(x)$ 为对数面曲率向量，$\Phi(0)=0$，对盒内所有 $x$ 有 $\|D\Phi(x)-C\|\le Cr$，因每一面只含四边且每边所邻面数有界。特别
$$
\sum_f W(U_f)\ge (1-Cr)\|\Phi(x)\|^2/2.
$$
固定 $y_<\in S_<$，将 $y_>$ 换成
$$
z=\operatorname{proj}_{CS_>}\Phi(P^{-1}(y_>+y_<)).
$$
导数与 $C|_{S_>}$ 之差至多 $CVr$，因 $CP^{-1}y=Cy$。再左乘 $(C|_{S_>})^{-1}$ 后与恒等的差至多 $CLVr$。每个切片凸，故若 $CLVr<1/2$ 则单射，逆雅可比至多 $\mathcal D_H^{-3/2}\exp(CpLVr)$。要求 $L^9r=o(1)$ 即可把指数界住。积分 $z$ 扩展到整平面，$y_<$ 只需用 $\|y_<\|\le C\sqrt V r$，由 (1)–(3) 得
$$
 Z\le C c_0^{3V+1}(2\pi/\beta)^{p/2}
 e^{-dV\mathfrak f} L^C \beta^{4da}.
\tag{4}
$$
已将坏场贡献并入，因为 $V\log\beta=o(\beta^{1/3})$。这里高频代换用的是实际的面曲率，故没有乘 $\beta V r^3$ 的 Taylor 余项。

### 5　平凡背景的低模体积下界

取 $H=1$，在 $S$ 中取
$$
\|Cy_>\|\le2\sqrt{p/\beta},\qquad
\|y_<\|\le\beta^{-1/4}L^{-12}.
$$
由 (2) 和高频最小本征值界，
$$
\|x\|\le C(L^7\beta^{-1/2}+L^{-8}\beta^{-1/4}).
$$
取 $\delta<1/100$，可吸收第一项。因为 $C$ 杀掉 $S_<$ 以及 $D_r$ 的像，$\|\Phi(x)-Cy_>\|\le C\|x\|^2$，从而
$$
\beta\sum_f W(U_f)\le\tfrac\beta2\|Cy_>\|^2+C .
$$
的确误差至多 $C\beta(\|Cy_>\|\|x\|^2+\|x\|^4)$，还用了 $W(\exp u)=|u|^2/2+O(|u|^4)$。Haar 雅可比相对原点的下界为 $e^{-C\|x\|^2}$。高频 Gaussian 积分经截断仍至少保留四分之三，由平方范数的一阶矩可见；剩余 $4d$ 维球的体积为 $c\beta^{-d} L^{-48d}$。结合 (1)–(3) 得
$$
 Z\ge c c_0^{3V+1}(2\pi/\beta)^{p/2}
 e^{-dV\mathfrak f} L^{-C}\beta^{-d}.
\tag{5}
$$

### 6　消去体相

本节回到第 1 节的纯度记号。式 (4)、(5) 中，令
$$
b(\beta)=3\log c_0+\tfrac{3d}{2}\log(2\pi/\beta)-d\mathfrak f .
$$
则
$$
\tfrac d2\log\beta-C(1+\log L)
\le F-Vb(\beta)\le
(\tfrac{3d}{2}+4da)\log\beta+C(1+\log L).
$$
代入第 1 节，其下界的对数系数为 $d(1/2-3/16-a/2)>0.30d$。最后缩小 $\delta>0$ 以吸收 $\log L$ 并取 $\beta$ 充分大，得到命题。

**范围。** 这没有给出目标方向的正隙，亦没有否定固定物理尺度检验。连续极限通常考察的是远大于 $\beta^\delta$ 的微观盒。本证在那一范围不能保证所有面同时小，树规代价和高频换元雅可比也不再受控。将高频积分逐尺度替换为足够强的重整化群结果仍需新的输入。
