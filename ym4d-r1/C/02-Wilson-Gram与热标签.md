# Wilson 转移的 Gram 压缩、单侧带与热标签

承接 A2-30 [CDE免压力 §1](https://github.com/SRestia/o3-lattice-mass) 的路径 Gram 等距压缩。与二维热环的区别是四维 Wilson 行间没有能把全部次数化成正交粒子数扇区的整体相位。这里用正算符之和、迹凸性及实路径权，得到保持全谱判据可用性的**相对精度**。热标签采用紧群表示，非二维配对气体的 Bethe 标签。所得估计对任意有限格距、任意体积成立。

## 1　规范投影和全行核

$G$ 为紧连通简单李群，$R:G\to O(d)$ 为忠实正交表示，复酉矩阵群可取实化。记 $f(g)=d^{-1}\operatorname{tr}R(g)$，一个 Wilson 面权为 $e^{x f(g)}$，$x>0$。空间层的边集为 $E$，变量 $U\in G^E$，$d\mu(U)=M(U)^2dU$，其中 $M^2$ 为全部空间面权的乘积，$dU$ 为概率 Haar 乘积。相邻层的时间边积分正是独立顶点规范平均 $P$。因此在 $L^2(\mu)$ 中可用
$$
 \Gamma_x(U,V)=\exp\Big(x\sum_{e\in E} f(U_e V_e^{-1})\Big),\qquad T=P\Gamma_x P .
$$
$P$ 与 $\Gamma_x$ 对易。$P$ 的必要性来自时间圈末缝上的规范平均，不可把非规范迹当成物理配分函数。$\Gamma_x$ 为连续严格正的核，且由下述 Gram 展开半正定、迹类。最大本征向量可取严格正，必为规范不变，故 $\|T\|=\|\Gamma_x\|$。也可直接把模最大的非负本征向量作 $P$ 平均，该平均非零。从而在同一时间层归一化中 $Z_n^{\rm raw}=\operatorname{Tr}T^n$，其中 $n$ 为微观步数。

令 $u_e(U)=R(U_e)/\sqrt d$，以矩阵空间实内积计其范数为一。边次数 $\mathbf d\ge0$ 的 Gram 特征为
$$
 v_{\mathbf d}(U)=
 \bigotimes_{e\in E}\sqrt{x^{d_e}/d_e!}\ u_e(U)^{\otimes d_e}.
$$
其直和 $v_x$ 的模平方为 $e^{x|E|}$。若 $T_{\mathbf d}$ 为相应 Gram 算符经 $P$ 压缩，则 $T=\sum T_{\mathbf d}$ 为正项迹范数收敛。通常有 $T_{\mathbf d}T_{\mathbf d'}\ne0$，例如常数函数在平凡次数与二次中的重叠。不能逐个次数求谱顶再取最大。

## 2　单侧带

令 $z_e\ge1$。以每边参数 $x(z_e-1)$ 作同一特征直和并归一成单位向量 $w_z(U)$。乘法等距嵌入 $V_z h=h(U)w_z(U)$ 满足
$$
 e^{-x\sum(z_e-1)}\Gamma_{xz}
 =V_z^*(\Gamma_x\otimes I)V_z .
$$
因此对任意边集合 $S$，记 $\mathcal R(S,D)=\sum_{\sum_{e\in S}d_e\ge D} T_{\mathbf d}$，则
$$
 \|\mathcal R(S,D)\|/\|T\|
 \le \exp[-I(D;x|S|)],\quad
 I(D;\nu)=D\log(D/\nu)-D+\nu,\qquad D\ge\nu . \tag{1}
$$
确实，$z^D\mathcal R\le P\Gamma_{xz}P$，取 $z=D/(x|S|)$ 于 $S$ 上。这个方法不改变空间势和横截面几何，不需要邻近耦合的压力资料。

更强地，对任意整数 $n\ge1$，
$$
 \frac{\operatorname{Tr}(\mathcal R(S,D)T^{n-1})}{\operatorname{Tr}T^n}
 \le \exp[-I(D;x|S|)]. \tag{2}
$$
分子各次数项均非负。按同一方法换成 $P\Gamma_{xz}P$ 后，只在有真实正权的一个时间缝上改动 $S$ 中的面，每面 $f\le1$，故该配分比至多 $e^{x|S|(z-1)}$。这不是对所有时间层独立同时固定标签的正性主张。

对任意丢弃的标签正和 $R_0$，保留 $T_0=T-R_0\ge0$，有
$$
 0\le\operatorname{Tr}T^n-\operatorname{Tr}T_0^n
 \le n\operatorname{Tr}(R_0T^{n-1}). \tag{3}
$$
这是凸函数 $\operatorname{Tr}A^n$ 在 $T$ 处的切线界，也可沿 $T_0+vR_0$ 微分两次，各二阶迹为两个半正定因子之积的迹。由 (2) 联合界，逐边保留 $d_e<D$，两时长 $n,2n$ 的相对迹误差均 $\le2n|E|e^{-I(D;x)}$。这一步绕过同时固定全部时间层后可能出现的符号。

## 3　热标签

在无权 Haar 空间展开每个时间面类函数 $k(g)=e^{xf(g)}$。由张量幂特征分解，
$$
 k(g)=\sum_\pi c_\pi\chi_\pi(g),\qquad
 c_\pi=\sum_{m\ge0}\frac{x^m}{m!d^m}\operatorname{mult}(\pi,R_{\mathbb C}^{\otimes m})\ge0 .
$$
故按边表示 $\boldsymbol\pi$ 展开同样是正算符和，含每个标签的时间卷积率 $c_\pi/\dim\pi$，两侧空间权以 $M$ 乘法表示。规范投影只保留各点不变张量。次数和表示还可视为联合标签。

固定极大环的李代数基 $Y_1,\ldots,Y_r$，令 $\|dR(Y_j)\|\le1$。用权在这些坐标中的最大绝对分量 $h_\pi$ 作尺度，即 $d\pi(Y_j)$ 的本征值为 $i\omega_j$，$h_\pi=\max_{\omega,j}|\omega_j|$。在一条边把 $k$ 换为沿 $\pm i uY_j$ 复平移并共轭平均，再对 $j$ 平均。可以仅对矩阵指数作此操作，无须选全局复化群。按 Schur 引理，各 $\pi$ 的乘子为
$$
 b_\pi(u)=\frac{\sum_{j,\omega}\cosh(u\omega_j)}
                    {r\dim\pi}\ \ge\ \frac{e^{u h_\pi}}{2r\dim\pi}
$$
（权计重数）。逐个张量幂求和绝对收敛，由矩阵指数范数 $\le e^u$ 及阶乘分母保证。对实 $S=dR(Y_j)$ 斜对称，
$\Re e^{iuS}=\cos(uS)$ 为实对称矩阵，$\|\cos(uS)-I\|\le\cosh u-1$。因此复平移后的面权模长至多原面权乘 $e^{x(\cosh u-1)}$，压缩后的核逐点受对应倍数的正核支配。沿用 (2) 的单缝证明，若 $R_h$ 为指定边 $h_\pi\ge h$ 的弃项，则
$$
 \frac{\operatorname{Tr}(R_h T^{n-1})}{\operatorname{Tr}T^n},
 \quad \frac{\|R_h\|}{\|T\|}
 \ \le\
 2r\, e^{x(\cosh u-1)}
 \sup_{h_\pi\ge h}(\dim\pi)e^{-u h_\pi}. \tag{4}
$$
范数版在正核支配后用 $|A\psi|\le B|\psi|$。Weyl 维数公式给 $\dim\pi\le C_G(1+h_\pi)^p$，$p$ 为正根数。选 $u=\operatorname{arsinh}(h/x)$，若 $u(1+h)\ge p$，(4) 右端至多
$$
 C'_G (1+h)^p
 \exp\{-h\operatorname{arsinh}(h/x)+\sqrt{x^2+h^2}-x\}.
$$
这个界从 $h\ll x$ 的高斯区延至超线性大偏差区。对每条边联合后再用 (3) 即可。正交实化和 Cartan 方向的对称复平移避免了非阿贝尔矩阵元的逐项符号问题。


**免维数的版本。** 实际上可取 $Y_1,\ldots,Y_r$ 为某一不变内积下的正交归一基，扩大内积保证 $\|dR(Y_j)\|\le1$。记正 Casimir 为 $C_2(\pi)$，$D_G=\dim G$。因 $-\operatorname{Tr}d\pi(X)d\pi(Y)$ 是不变对称型，简单性给出
$$
 \frac{\sum_{j,\omega}\omega_j^2}{r\dim\pi}
 =\frac{C_2(\pi)}{D_G}.
$$
函数 $s\mapsto\cosh(u\sqrt{s})$ 在 $s\ge0$ 凸，故 $b_\pi(u)\ge\cosh(u\sqrt{C_2(\pi)/D_G})$。直接用 $H_\pi=\sqrt{C_2(\pi)/D_G}$ 替换 $h_\pi$，得到
$$
 \frac{\operatorname{Tr}(R_{H\ge h} T^{n-1})}{\operatorname{Tr}T^n},
 \quad \frac{\|R_{H\ge h}\|}{\|T\|}
 \le 2 e^{-J(h;x)},\qquad
 J(h;x)=h\operatorname{arsinh}(h/x)-\sqrt{x^2+h^2}+x. \tag{5}
$$
无多项式损失且不要求 $u(1+h)\ge p$。一条缝上任意多条边可独立倾斜，得到联合尾 $\prod_{e\in S}2 e^{-J(h_e;x)}$。另用次数倾斜 $z_e\ge1$ 时联合代价为
$\exp(\sum_e x(z_e\cosh u_e-1))$，可扣回每条边 $d_e\log z_e+\log\cosh(u_e H_{\pi_e})$ 的收益。此均为上尾，不含真空与激发支之间的分离。

## 4　精度、有限矩阵和局限

取 $h$ 满足 $4n|E|e^{-J(h;x)}\le\varepsilon<1/2$，保留所有 $H_{\pi_e}<h$，其余标签按 (3) 舍去。可取
$$
 h=O(\sqrt{x\log(4n|E|/\varepsilon)}+\log(4n|E|/\varepsilon)),
$$
由 $J''(h;x)=1/\sqrt{x^2+h^2}$ 即得。次数带亦可单独或共同施加。保留后的正谱由有限矩阵
$$
 K=D_{\rm el}^{1/2}\,\Pi P M^2 P\Pi\,D_{\rm el}^{1/2}
$$
给出，$\Pi$ 为 Haar 空间中的表示截断，$D_{\rm el}$ 为时间卷积本征值之积。这里用 $AA^*,A^*A$ 的非零谱相同。若还截次数，$c_\pi$ 用相应的有限和。空间权 $M^2$ 亦可逐面作一致相对误差 $\delta$ 的正多项式近似，则上述矩阵被 $(1\pm\delta)^{N_s}K$ 夹住，$N_s$ 为一层的空间面数。可先把 $e^{xf}$ 写成 $e^{-x}e^{x(1+f)}$ 后按泊松上尾截断，$1+f\ge0$。令 $2nN_s\delta=O(\varepsilon)$，两时长的迹对数误差均 $O(\varepsilon)$。所有矩阵元最终可化为张量幂的 Haar 不变投影积分。

因此 [短环判据](01-短环多项式判据.md) 中的 $D_t$ 只需在该有限矩阵上证到 $O(\log L)$。这和有限维可算性相距很远。即使逐边只留两个表示，规范不变空间也可以含指数多种不相交小圈激发。只用带宽和维数给出的对数迹界可达 $O(|E|\log(2+h))$，$|E|=3(L/a)^3$。上述正核估计未使这些态的相对真空代价相加；它们也不是关于大体积第二本征值的证明。
