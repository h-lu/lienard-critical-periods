# 两个接触点合并时的临界曲线

本节给出 [SEXTIC.md](SEXTIC.md) 合并引理的定量补充。它只用该文第 2–6 节和 [PROOF.md](PROOF.md) 的解析部分，不需要四次计算机辅助定理。先定折点中点为 $1$，任意正中点可以用常数尺度变换化到这一形式。

## 1. 结论

**定理 D。** 在 (1) 中取
$$
 P(u)=h^2-(u-1)^2,\qquad e=\eta h^5,\qquad h,\eta>0.
$$
存在 $h_0,\eta_0>0$ 及唯一的实解析曲线 $h=h_*(\eta)$，使 $0<h<h_0,\ 0<\eta<\eta_0$ 时有下表的**整环域**计数。

| 条件 | 临界周期 |
|---|---|
| $h<h_*(\eta)$ | 无 |
| $h=h_*(\eta)$ | 一个二重，$T'$ 在其两侧为正 |
| $h>h_*(\eta)$ | 两个简单，依次为极大、极小 |

该曲线满足
$$
 \boxed{\displaystyle
 h_*(\eta)\sim
 \frac{8c_A^4}{3\,a'(-\rho)^2 a(-y_m)^2}
             \exp\!\left(-\frac{16}{15\eta}\right).}                  \tag{D1}
$$
这里 $a(s)=A_0(-s)$，即 $a''=s a$ 在正无穷衰减且 $a(0)=1$ 的解，$-\rho$ 是其最大零点，$-y_m$ 是其导数的最大零点，
$$
 c_A=\lim_{s\to+\infty}s^{1/4}\exp(2s^{3/2}/3)\,a(s).
$$
下文证明该极限存在且为正，因此 (D1) 无需引用 Airy 函数表。常数不依赖 $a$ 的归一化。如果以正无穷处系数 $1/(2\sqrt\pi)$ 归一化为 $\operatorname{Ai}$，则前因子为
$[6\pi^2\operatorname{Ai}'(-\rho)^2\operatorname{Ai}(-y_m)^2]^{-1}$。

此处固定 $\eta$ 变化 $h$，物理小参数 $e$ 同时按所写关系变化。换回原题的 $e=1$，相应多项式是
$$
 G(x)=\frac{(h^2-1)u+u^2-u^3/3}{\sqrt{\eta h^5}},\qquad u=x^2/2 .
$$
特别是在两个正折点始终存在的情况下，数目也会改变。

## 2. 变分的传递常数

沿用 (S2)–(S4)，$d=1,\ \gamma=\eta^{1/3}$，固定 $c=1/2$。先专取 $x=1$，即内层参数 $\lambda=0$。令 $t=1-r$，$b=b_1$，$Y$ 仍是转向变分。它们独立于 $h$，只在最后截取处用到 $h$。将二次强迫延伸至一切 $t>0$，有
$$
 b_t=\eta/b-p(t),\qquad p(t)=2t-t^2,\quad
 Y_t=-\eta Y/b^2,\quad b(0)=0,\quad Y\sim\sqrt{\eta/(2t)} .
$$
记 $Y_\infty=\lim_{t\to\infty}Y(t)>0$。由 (S4) 的尾部估计，
$Y_*(0)/Y_\infty=1+O(\eta h^5)$。本节证明
$$
 \frac{Y_\infty}{\gamma}\exp\!\left(\frac{16}{15\eta}\right)
 \longrightarrow C_B=\frac{4c_A^4 Q'(0)}{a'(-\rho)^2}.              \tag{D2}
$$
其中 $Q$ 为 (S10) 后定义的系数，不是周期弱展开中的二次型。

所用的精确恒等式是
$$
 (\log (Y b^2))_t=\frac{b_t^2-p(t)^2}{\eta},\qquad
 \int_0^2p(t)^2\,dt=\frac{16}{15}.                                    \tag{D3}
$$
若仅估计 $b\sim\eta/p$，则不能据此读出前因子。以下估计剩余的平方积分。

### 2.1 中间段

记 $\ell(t)=\min(t,2-t)$。在 $J\gamma\le t\le 2-J\gamma$，$J$ 足够大，$\eta$ 足够小，有绝对常数使
$$
 b\asymp\eta/\ell,\qquad |b_t|\le C\eta/\ell^2,\qquad
 \int_{J\gamma}^{2-J\gamma} b_t^2/\eta\le C J^{-3}.                    \tag{D4}
$$
证明如下。在 $[t-\ell/2,t]$ 上，$p$ 与 $\ell$ 同阶。下屏障由强迫 $-C\ell$ 的比较解给出，其从零到 $\eta/(2C\ell)$ 所需时间至多 $C'\eta/\ell^2\ll\ell$。上界在 $t\le1$ 时由 $b(t/2)\le\sqrt{\eta t}$ 及在 $b>C\eta/\ell$ 时以至少 $c_1\ell$ 的速度下降得到。$t\ge1$ 时从 $1$ 起用递增上屏障 $C\eta/(2-t)$。在 $[t-\ell/2,t]$ 上应用刚得的估计时可将 $J$ 换成 $J/2$。由
$(b_t)_t=-(\eta/b^2)b_t-p_t$，初值项至多 $C\ell\exp(-c_2\ell^3/\eta)$，强迫项至多 $C\eta/\ell^2$。这给出第二式，平方积分即得第三式。

### 2.2 两端极限

在起端用 $t=\gamma v,\ b=\gamma^2 U_\gamma(v),\ Y=\gamma Z_\gamma(v)$。在固定正紧区间连同一阶导数，
$$
 U_\gamma\to U,\quad Z_\gamma\to Z,\qquad
 U'=1/U-2v,\quad U(0)=0,\qquad Z'=-Z/U^2,\quad Z\sim(2v)^{-1/2}.
$$
这是 (19) 及连续依赖。末端用 $t=2+\gamma s,\ b=\gamma^2 V_\gamma(s)$。其方程为 $V_\gamma'=1/V_\gamma+2s+\gamma s^2$。在任意实紧区间有 $C^1$ 极限 $V>0$，由
$$
 V'=1/V+2s,\qquad V(s)\asymp 1/|s|\quad(s\to-\infty)
$$
唯一确定。确实，(D4) 在每个固定负大点给出正紧初值范围，向右用正下屏障及速度上界取对角子列。两条极限解的差满足 $w'=-w/(V_1 V_2)$，故从负无穷传来时差为零。由 (D4) 的导数界及这两个方程，
$$
 U(v)=\frac1{2v}+O(v^{-4}),\qquad
 V(-v)=\frac1{2v}+O(v^{-4})\qquad(v\to+\infty).                     \tag{D5}
$$
在 $s\ge0$ 有 $V_\gamma(s)\ge V_\gamma(0)+s^2$，故末端传递比的极限为
$$
 \lim_{\eta\downarrow0} \frac{Y_\infty}{Y(2-J\gamma)}
       =\exp\left(-\int_{-J}^\infty \frac{ds}{V(s)^2}\right).          \tag{D6}
$$

### 2.3 两个 Airy 解的归一化

设 $y=s^2-V(s)$。有 $y'=-1/V<0$，反函数满足 $ds/dy=y-s^2$。这是 $s=a'(y)/a(y)$。为证该识别，首先在 $y\to+\infty$ 时，$s\to-\infty$，由 (D5)
$$
 s=-\sqrt y-\frac1{4y}+O(y^{-5/2}).
$$
将 $s$ 积分再取指数得到方程 $a''=ya$ 的衰减解，且上述余项可积，故 $0<c_A<\infty$。与 (S10) 的衰减解仅差正常数，因二者及导数在正无穷都趋零，Wronskian 为零。向另一端 $s\to+\infty$ 时 $y$ 有有限极限，且 $a'/a\to+\infty$，故必达首个零点 $-\rho$。于是
$$
 Z_o(s)=\frac{1}{V(s)a(y)^2},\qquad
 (\log Z_o)'=-1/V^2,\qquad
 Z_o(+\infty)=1/a'(-\rho)^2 .                                        \tag{D7}
$$
最后一式由 $V a^2=a'^2-ya^2$ 给出。

起端用 (S10) 的 $\psi=B_0+Q(0)A_0$。在 $v>0$，该处的放大水平坐标是 $-v$，高度为 $-v^2-U(v)$，故
$$
 Z(v)=\frac{Q'(0)}{U(v)\psi(-v^2-U(v))^2}.
$$
由于 $(B_0/A_0)'=-1/A_0^2$，由 $a$ 的前述渐近和一次洛必达法则，
$$
 \psi(-x)\sim (2c_A)^{-1} x^{-1/4}\exp(2x^{3/2}/3)
                 \qquad(x\to+\infty).
$$
代入 (D5)，得到恰好相消的常数指数
$$
 \begin{split}
 Z(J)U(J)^2 &\sim 2c_A^2 Q'(0)\exp(-4J^3/3-1),\\
 Z_o(-J)V(-J)^2 &\sim (2c_A^2)^{-1}\exp(4J^3/3-1).
 \end{split}                                                         \tag{D8}
$$
第一式的指数来自 $J^2+U(J)$，第二式来自 $J^2-V(-J)$，两处的偏移都必须保留。

现在在 $[J\gamma,2-J\gamma]$ 积分 (D3)。其余两端的 $p^2/\eta$ 积分之和在固定 $J$ 时趋于 $8J^3/3$。因 (D4)、(D6)–(D7)，式 (D2) 左边与
$$
 \frac{Z(J)U(J)^2}{Z_o(-J)V(-J)^2}\,
                  Z_o(+\infty)\exp(8J^3/3)
$$
之比在 $\eta\to0$ 时的下极限至少为 $1$，上极限至多为 $\exp(C/J^3)$。再使 $J\to\infty$，由 (D8) 证得 (D2)。

## 3. 唯一临界曲线及全环域计数

先说明 (S11) 里的 $\tau$ 确实取遍 $(-\infty,\rho)$。当 $\lambda=-k<0$，在 (S10) 中用 $s=y+k^2,\ W=-v-k$，得 $W'=2kW+W^2+s,\ W(0)=0$。故 $W(1)\ge1/2$（若解尚存在），最迟到 $s=3$ 发散，$\tau\to-\infty$。当 $\lambda\to+\infty$，$0<A_0'(-\lambda^2)-\lambda A_0(-\lambda^2)\le A_0'(-\lambda^2)\to0$，故 $Q'(\lambda)\to\infty$，$Q\to+\infty$，$\tau\to\rho$。结合 $\tau'>0$，存在唯一 $\lambda_m$ 满足 $\tau(\lambda_m)=y_m$。

设 $\Phi$ 如 (S11) 后所定义。把 (S3) 的符号在每个固定 $\lambda$ 紧区间上写成
$$
 \operatorname{sgn}\big(1-h\exp(16/(15\eta))\,W_{h,\eta}(\lambda)\big),
 \quad W_{h,\eta}=\frac{\gamma\exp(-16/(15\eta))}{Y_*(0)}\,\Phi .
$$
由 (S9)、(S11)、(D2)，当 $(h,\eta)\to(0,0)$ 时有
$$
 W_{h,\eta}\ \longrightarrow\
 W_0(\lambda)=\frac{3a'(-\rho)^2}{8c_A^4}\,a(-\tau(\lambda))^2
                          \qquad\text{于 }C^2_{\rm loc}.             \tag{D9}
$$
这里 $w(1)=1/2,K(1)=1$。$W_0$ 在 $\lambda_m$ 有非退化唯一极大，左侧严格上升，右侧严格下降。

还需控制参数导数。固定 $\eta,\lambda$，有
$$
 h\,\partial_h W_{h,\eta}(\lambda)=o(1)                              \tag{D10}
$$
在上述紧区间上一致。可直接对
$W_{h,\eta}=e^{-16/(15\eta)}N/(K_*Y_*(\lambda))$
求导，以下给出细节。

* 缩放后的两支及其转向变分与 $h$ 无关，截点 $r_c=-1/(2h)$ 满足 $h\,\partial_h r_c=-r_c$。由 $b_1\asymp |r_c|^3$ 及变分方程，$|h\,\partial_h\log Y_*|\le C\eta |r_c|^{-5}$。$h^3 b_1(r_c)$ 的对数尺度导数有界。由 (S1) 的正余量，内段求导时 $b$ 离零，$P$ 与 $h\partial_h P$ 有界且 $h\partial_h e=5e$，故由 (9) 有 $h\partial_h K_*=O(e)$。
* 在 (S3) 中先合并 $r<0$ 上的 $Y-Y_*$。负尾的截点项仅余 $X(r_c)$，为指数小。$Y_*$ 的导数乘积分长度至多 $C Y_*\eta |r_c|^{-4}$。$h\partial_h w_h=O(h|r|)$。在固定大有界段内，(S8) 给出两支变分积分为 $O(\gamma)$。在 $r<-S_0$ 用 (S4)，即使多乘 $|r|$ 也可积，$Y_*$ 本身为 $O(\gamma\exp(-16/(15\eta)))$。最后 $X(r_c)L_a/h$ 的对数尺度导数仍指数小于任何所需幂。确实 $a(c)\asymp e$，(9) 中对参数的导数至多损失 $1/e$ 的固定幂，因速度线性化向左为收缩且速度有 $C e$ 下界，截点处的缩放导数亦只有多项式损失。故 $h\partial_h N=o(\gamma)$。

由 (S9) 的严格正极限，这些估计给出 (D10)。

取 $\lambda_m$ 的一个小闭邻域 $J_m$，其上 $W_0''<0$，两端一阶导数异号。由 (D9)，对所有充分小的正 $h,\eta$，$W_{h,\eta}$ 在其中有唯一非退化极大，记其值为 $M(h,\eta)$。正参数下各函数实解析，隐函数定理给出 $M$ 的解析性。由 (D9)–(D10)，
$$
 M\to W_0(\lambda_m)>0,\qquad h M_h=o(1).
$$
所以 $hM$ 在小矩形内严格随 $h$ 增加。取两个正数 $c_-<1/W_0(\lambda_m)<c_+$，在 $h=c_\pm\exp(-16/(15\eta))$ 处，$hM$ 分居 $\exp(-16/(15\eta))$ 两边。因此存在唯一解析解 $h_*(\eta)$，且有 (D1)。

最后核对没有逃出该邻域的附加极值。在 $(h,\eta)\to(0,0)$ 的任意序列上，$z$ 远离 $1$ 的零点由 (6)、无穷远估计和严格纪录判别排除，因为极限剖面严格递减。$z\to1$ 时，若 $\lambda$ 无界，依 [SEXTIC.md](SEXTIC.md) 第 2、4、5 节，向负无穷的只能简单向下，向正无穷的只能简单向上。若 $\lambda$ 有界且在 $J_m$ 外，同样方向由 (D9) 给出。通过子列反证，这些方向对一个固定小矩形内的全部参数成立。$J_m$ 内按极大点分开也有同样方向。结合全环域两端正号，极大处判别式的正、零、负分别给出零个、一个二重、两个简单零点。定理得证。

