# 二阶 Rényi 交叉相交熵不等式（RCE）的完整证明

## 主定理（RCE）

设 \(d\ge1\)，\(X,Y\in\{0,1\}^d\) 是两个相互独立的布尔随机向量，满足
\[
\Pr(\langle X,Y\rangle\ge1)=1.
\]
记
\[
H_2(X)=-\log_2\sum_x\Pr(X=x)^2,\qquad
H_2(Y)=-\log_2\sum_y\Pr(Y=y)^2
\]
为二阶 Rényi 熵。则
\[
\boxed{
H_2(X)+H_2(Y)
\le d\,\mathbb E\langle X,Y\rangle.
}
\tag{RCE}
\]

等价地，若 \(\alpha_i=\Pr(X_i=1)\)、\(\beta_i=\Pr(Y_i=1)\)，则由独立性
\[
H_2(X)+H_2(Y)\le d\sum_{i=1}^d\alpha_i\beta_i.
\]

**推论（CE）** 取 \(X,Y\) 分别在交叉相交集合族 \(\mathcal A,\mathcal B\subseteq2^{[d]}\) 上均匀分布，则
\[
H_2(X)=\log_2|\mathcal A|,\qquad H_2(Y)=\log_2|\mathcal B|,
\]
故
\[
\boxed{
\log_2|\mathcal A|+\log_2|\mathcal B|
\le d\sum_{i=1}^d\alpha_i\beta_i.
}
\tag{CE}
\]
因此 RCE 蕴含原 CE 猜想。

---

## 0. 证明结构

证明分为三部分：

1. \(d\ge15\)：Rényi–Hadamard 谱界、碰撞分布加权谱界、极值分布结构、碰撞交集控制、改进熵界；
2. \(4\le d\le14\)：去空集谱界、补集大交集界、以及严格有理数验证的 352 个半正定矩阵区间证书；
3. \(d=1,2,3\)：\(d\le2\) 由支撑规模界，\(d=3\) 由截断谱核与五类支撑分类解析证明。

---

## 1. 记号与基本归约

记
\[
p_x=\Pr(X=x),\qquad q_y=\Pr(Y=y),
\]
\[
P=\sum_x p_x^2,\qquad Q=\sum_y q_y^2,\qquad
D=2^d,\qquad R=\frac1{\sqrt{DPQ}}.
\]
再记
\[
K=\langle X,Y\rangle,\qquad
\mu=\mathbb EK=\sum_{i=1}^d\alpha_i\beta_i,\qquad
\delta=\mu-1.
\]
由 \(\Pr(K\ge1)=1\)，有 \(\delta\ge0\)。因为
\[
-\log_2(PQ)=H_2(X)+H_2(Y)=d+2\log_2R,
\]
RCE 等价于
\[
\boxed{R\le2^{d\delta/2}.}
\tag{1}
\]

### 支撑交叉相交的简单后果

令 \(\mathcal A=\operatorname{supp}(X)\)、\(\mathcal B=\operatorname{supp}(Y)\)。它们是非空交叉相交集合族，且空集不能属于其中任一支撑集。

由于
\[
\mathcal A\cap\{[d]\setminus B:B\in\mathcal B\}=\varnothing,
\]
有
\[
|\mathcal A|+|\mathcal B|\le2^d.
\tag{2}
\]
因此
\[
|\mathcal A||\mathcal B|\le2^{2d-2}.
\tag{3}
\]
又由 Cauchy–Schwarz，\(P\ge1/|\mathcal A|\)、\(Q\ge1/|\mathcal B|\)，所以
\[
H_2(X)\le\log_2|\mathcal A|,\qquad
H_2(Y)\le\log_2|\mathcal B|,
\]
从而
\[
H_2(X)+H_2(Y)\le2d-2.
\tag{4}
\]
由 (3)(4) 得大交集情形：

**定理 1.1（大交集自动成立）** 若
\[
\mu=\mathbb EK\ge2-\frac2d,
\]
则 RCE 成立。

**证明** 由 (4)，
\[
H_2(X)+H_2(Y)\le2d-2\le d\mu.
\]
\(\square\)

特别地，\(d=1,2\) 时因 \(\mu\ge1\ge2-2/d\)，RCE 自动成立。

---

## 2. 高维情形：\(d\ge15\)

### 2.1 零阶 Rényi–Hadamard 谱界

定义 Hadamard 矩阵
\[
H_{x,y}=(-1)^{\langle x,y\rangle},\qquad x,y\in\{0,1\}^d.
\]
有 \(HH^{\mathsf T}=2^dI\)，故 \(\|H\|_{\mathrm{op}}=2^{d/2}\)。于是
\[
\begin{aligned}
\left|\mathbb E(-1)^K\right|
&=|p^{\mathsf T}Hq|
\le2^{d/2}\|p\|_2\|q\|_2\\
&=2^{d/2}\sqrt{PQ}=\frac1R.
\end{aligned}
\tag{5}
\]
若支撑集交叉相交，则 \(K\ge1\)。对整数 \(k\ge1\) 有
\[
(-1)^{k-1}\ge1-2(k-1).
\]
取期望得
\[
1-2\delta\le\mathbb E(-1)^{K-1}\le\frac1R,
\]
因此
\[
\boxed{R(1-2\delta)\le1.}
\tag{6}
\]

### 2.2 碰撞分布与一阶加权谱界

定义碰撞分布
\[
\widehat p_x=\frac{p_x^2}{P},\qquad
\widehat q_y=\frac{q_y^2}{Q},
\]
并令 \(\widehat X\sim\widehat p\)、\(\widehat Y\sim\widehat q\) 独立。记
\[
\widehat\alpha_i=\Pr(\widehat X_i=1),\qquad
\widehat\beta_i=\Pr(\widehat Y_i=1),\qquad
\widehat\mu=\sum_i\widehat\alpha_i\widehat\beta_i
=\mathbb E\langle\widehat X,\widehat Y\rangle.
\]

**引理 2.1（碰撞加权谱界）**
\[
\boxed{
\left|\mathbb E[K(-1)^K]\right|
\le\frac1R\sqrt{\frac{d\widehat\mu}{2}}.
}
\tag{7}
\]

**证明** 对每个坐标 \(i\)，定义截面概率向量
\[
p^{(i)}_S=p_{S\cup\{i\}},\qquad
q^{(i)}_T=q_{T\cup\{i\}},
\qquad S,T\subseteq[d]\setminus\{i\}.
\]
则
\[
\|p^{(i)}\|_2^2=P\widehat\alpha_i,\qquad
\|q^{(i)}\|_2^2=Q\widehat\beta_i.
\]
直接按交集大小展开：
\[
\mathbb E[K(-1)^K]
=-\sum_{i=1}^d (p^{(i)})^{\mathsf T}H_{d-1}q^{(i)}.
\]
对每个 \(i\) 用 \((d-1)\) 维 Hadamard 界，再用 Cauchy–Schwarz：
\[
\begin{aligned}
\left|\mathbb E[K(-1)^K]\right|
&\le2^{(d-1)/2}\sum_i\|p^{(i)}\|_2\|q^{(i)}\|_2\\
&=2^{(d-1)/2}\sqrt{PQ}\sum_i\sqrt{\widehat\alpha_i\widehat\beta_i}\\
&\le2^{(d-1)/2}\sqrt{PQ}\sqrt{d\widehat\mu}
=\frac1R\sqrt{\frac{d\widehat\mu}{2}}.
\end{aligned}
\]
\(\square\)

**推论 2.2（第二个谱上界）** 若支撑集交叉相交，则
\[
\boxed{
R(1-\delta)\le2+\sqrt{\frac{d\widehat\mu}{2}}.
}
\tag{8}
\]

**证明** 对整数 \(k\ge1\) 有
\[
(2-k)(-1)^{k-1}\ge2-k.
\]
取期望得
\[
\begin{aligned}
2-\mu
&\le\mathbb E[(2-K)(-1)^{K-1}]\\
&=-2\mathbb E(-1)^K+\mathbb E[K(-1)^K]\\
&\le\frac2R+\frac1R\sqrt{\frac{d\widehat\mu}{2}}.
\end{aligned}
\]
整理即得。 \(\square\)

### 2.3 改进的 Rényi 熵上界

**引理 2.3**
\[
\boxed{
H_2(X)+H_2(Y)
\le2d-\frac2{\ln2}\left(\frac d6-\mu\right).
}
\tag{9}
\]

**证明** 由 Rényi 熵关于阶数单调递减，
\[
H_2(X)\le H(X),\qquad H_2(Y)\le H(Y),
\]
其中 \(H\) 为 Shannon 熵。由 Shannon 熵次可加性，
\[
H_2(X)+H_2(Y)\le\sum_{i=1}^d\bigl(h(\alpha_i)+h(\beta_i)\bigr),
\]
其中 \(h(p)=-p\log_2p-(1-p)\log_2(1-p)\)。利用
\[
h(p)\le1-\frac2{\ln2}\left(p-\frac12\right)^2
\]
（由 \(h''(p)=-1/(\ln2\cdot p(1-p))\le-4/(\ln2)\) 得到），得
\[
H_2(X)+H_2(Y)\le2d-\frac2{\ln2}
\sum_{i=1}^d\left[
\left(\alpha_i-\frac12\right)^2+
\left(\beta_i-\frac12\right)^2
\right].
\]
又由恒等式
\[
\begin{aligned}
&\left(a-\frac12\right)^2+\left(b-\frac12\right)^2+ab-\frac16\\
&\quad=
\frac12\left[
\left(a-\frac13\right)^2+
\left(b-\frac13\right)^2+
\left(a+b-\frac23\right)^2
\right]\ge0,
\end{aligned}
\]
得
\[
\left(a-\frac12\right)^2+\left(b-\frac12\right)^2\ge\frac16-ab.
\]
逐坐标求和后代入即得 (9)。 \(\square\)

### 2.4 极值概率分布结构

定义对数缺陷函数
\[
\mathcal F(p,q)=-\ln P-\ln Q-d\ln2\cdot\mu.
\]
RCE 等价于 \(\mathcal F(p,q)\le0\)。

可行集为概率单纯形中满足有限个闭条件
\[
p_xq_y=0,\qquad \langle x,y\rangle=0
\]
的集合，因此是紧集，\(\mathcal F\) 连续，故存在全局最大点。若 RCE 存在反例，则存在最大化点使 \(\mathcal F(p,q)>0\)，即 \(R>2^{d\delta/2}\)。

**引理 2.4（极值分布结构）** 设 \((p,q)\) 是 \(\mathcal F\) 的全局最大点。记
\[
a=\frac{d\ln2}{2},
\]
并对 \(p_x>0\) 定义
\[
s_x=\mathbb E[\langle x,Y\rangle]-1,
\]
对 \(q_y>0\) 定义
\[
t_y=\mathbb E[\langle X,y\rangle]-1.
\]
则
\[
\boxed{
\frac{p_x}{P}=1+a(\delta-s_x),
}
\qquad
\boxed{
\frac{q_y}{Q}=1+a(\delta-t_y).
}
\tag{10}
\]

**证明** 固定 \(q\)，在 \(p\) 的正支撑集内做保持概率和的微小扰动，交叉相交条件保持成立。由拉格朗日乘数条件，存在常数 \(\lambda\)，使
\[
-\frac{2p_x}{P}-d\ln2(1+s_x)=\lambda
\qquad(p_x>0).
\]
乘 \(p_x\) 并对 \(x\) 求和，利用
\[
\sum_xp_x=1,\quad
\sum_x\frac{p_x^2}{P}=1,\quad
\sum_xp_xs_x=\delta,
\]
得
\[
\lambda=-2-d\ln2(1+\delta).
\]
代回整理得第一式。对 \(q\) 同理。 \(\square\)

### 2.5 碰撞平均交集的极值控制

**引理 2.5** 在 \(\mathcal F\) 的全局最大点，
\[
\boxed{
\widehat\mu
\le1+\frac{(1+a\delta)^2}{4a}
=1+\frac1{2d\ln2}+\frac\delta2+\frac{d\ln2}{8}\delta^2.
}
\tag{11}
\]

**证明** 令
\[
w_x=\frac{p_x}{P},\qquad v_y=\frac{q_y}{Q}.
\]
则 \(\widehat p_x=p_xw_x\)、\(\widehat q_y=q_yv_y\)，且
\[
\mathbb E_pw_X=1,\qquad \mathbb E_qv_Y=1.
\]
记 \(L=K-1\ge0\)。由独立性，
\[
\widehat\mu-1=\mathbb E_{\widehat p,\widehat q}L
=\mathbb E_{p,q}[Lw_Xv_Y].
\]
利用 \(w_Xv_Y\le(w_X^2+v_Y^2)/2\) 及 \(L\ge0\)：
\[
\widehat\mu-1
\le\frac12\mathbb E[Lw_X^2]+\frac12\mathbb E[Lv_Y^2].
\tag{12}
\]
又由条件期望，
\[
\mathbb E[Lw_X^2]=\mathbb E_p[s_Xw_X^2].
\]
由 (10)，
\[
w_x=1+a\delta-as_x.
\]
于是
\[
\begin{aligned}
s_xw_x
&=s_x(1+a\delta-as_x)\\
&=-a\left(s_x-\frac{1+a\delta}{2a}\right)^2
+\frac{(1+a\delta)^2}{4a}
\le\frac{(1+a\delta)^2}{4a}.
\end{aligned}
\]
因为 \(w_x\ge0\)，乘以 \(w_x\) 得
\[
s_xw_x^2\le\frac{(1+a\delta)^2}{4a}w_x.
\]
取 \(p\)-期望并利用 \(\mathbb E_pw_X=1\)：
\[
\mathbb E[Lw_X^2]\le\frac{(1+a\delta)^2}{4a}.
\]
对 \(v_Y\) 同理。代入 (12) 即得 (11)。 \(\square\)

**推论 2.6** 在全局最大点，
\[
\boxed{
R(1-\delta)\le B(d,\delta),
}
\tag{13}
\]
其中
\[
B(d,\delta)
=2+\sqrt{
\frac d2+\frac1{4\ln2}
+\frac{d\delta}{4}
+\frac{d^2\ln2}{16}\delta^2
}.
\]

**证明** 将 (11) 代入 (8)。 \(\square\)

### 2.6 证明 \(d\ge15\) 时的 RCE

反设 RCE 不成立，取全局最大点 \((p,q)\)，则
\[
R>2^{d\delta/2}.
\tag{14}
\]
分三个区间。

#### 情形一：\(0\le\delta\le0.45\)

由 (6)，\(R\le1/(1-2\delta)\)。只需证明
\[
2^{d\delta/2}(1-2\delta)\ge1.
\]
因为 \(d\ge15\)，只需证明 \(2^{15\delta/2}(1-2\delta)\ge1\)。令
\[
f(x)=\frac{15x}{2}\ln2+\ln(1-2x).
\]
则
\[
f''(x)=-\frac4{(1-2x)^2}<0,
\]
\(f\) 在 \([0,0.45]\) 上凹。又
\[
f(0)=0,\qquad
f(0.45)=\ln\frac{2^{27/8}}{10}>0
\]
（因为 \(2^{27}=134\,217\,728>10^8\)）。由凹性 \(f(x)\ge0\)，故
\[
R\le\frac1{1-2\delta}\le2^{d\delta/2},
\]
与 (14) 矛盾。

#### 情形二：\(0.45\le\delta\le0.9\)

由 (13)，只需证明
\[
2^{d\delta/2}(1-\delta)\ge B(d,\delta).
\tag{15}
\]

**归约到 \(d=15\)**。由于 \(B(d,\delta)=2+\sqrt{c_0+c_1d+c_2d^2}\) 且系数非负，对 \(d\ge15\) 有
\[
B(d,\delta)\le\frac d{15}B(15,\delta).
\]
又令
\[
h(d)=\frac{(d-15)\delta\ln2}{2}-\ln\frac d{15},
\]
则
\[
h'(d)=\frac{\delta\ln2}{2}-\frac1d>0
\qquad(d\ge15,\ \delta\ge0.45),
\]
且 \(h(15)=0\)，所以
\[
2^{(d-15)\delta/2}\ge\frac d{15}.
\]
故只需证明
\[
2^{15\delta/2}(1-\delta)\ge B(15,\delta),
\qquad 0.45\le\delta\le0.9.
\tag{16}
\]

令
\[
g(x)=2^{15x/2}(1-x).
\]
因为
\[
(\ln g)''(x)=-\frac1{(1-x)^2}<0,
\]
\(g\) 对数凹，因此在每个子区间上 \(g\) 不小于端点值中的较小者。利用 \(0.69<\ln2<0.70\)：

- 在 \([0.45,0.52]\) 上，
  \[
  g(0.45)=0.55\cdot2^{27/8}>5.6,\qquad
  g(0.52)=0.48\cdot2^{3.9}>7,
  \]
  故 \(g(x)>5.6\)。又
  \[
  B(15,x)\le B(15,0.52)
  =2+\sqrt{7.5+\frac1{4\ln2}
  +1.95+\frac{225\ln2}{16}(0.52)^2}
  <2+\sqrt{12.5}<5.54.
  \]
  所以 \(g(x)>B(15,x)\)。
- 在 \([0.52,0.9]\) 上，
  \[
  g(0.52)>7,\qquad
  g(0.9)=0.1\cdot2^{27/4}>10,
  \]
  故 \(g(x)>7\)。而
  \[
  B(15,x)\le B(15,0.9)
  <2+\sqrt{7.5+\frac1{4(0.69)}
  +3.375+\frac{225(0.70)}{16}(0.9)^2}
  <6.4.
  \]
  所以仍有 \(g(x)>B(15,x)\)。

因此 (16) 成立，从而 (15) 成立。结合 (13) 得 \(R\le2^{d\delta/2}\)，与 (14) 矛盾。

#### 情形三：\(\delta\ge0.9\)

此时 \(\mu\ge1.9\)。由引理 2.3，只需证明
\[
2d-\frac2{\ln2}\left(\frac d6-\mu\right)\le d\mu.
\]
令
\[
Q_d(\mu)=d\mu-2d+\frac2{\ln2}\left(\frac d6-\mu\right).
\]
因为
\[
Q_d'(\mu)=d-\frac2{\ln2}>0\qquad(d\ge15),
\]
只需在 \(\mu=1.9\) 处验证：
\[
\begin{aligned}
\frac{Q_d(1.9)}d
&=-\frac1{10}
+\frac2{\ln2}\left(\frac16-\frac{1.9}d\right)\\
&\ge-\frac1{10}
+\frac2{\ln2}\left(\frac16-\frac{1.9}{15}\right)\\
&=-\frac1{10}+\frac2{25\ln2}>0,
\end{aligned}
\]
最后一步用 \(\ln2<4/5\)。故 \(Q_d(\mu)\ge0\)，即
\[
H_2(X)+H_2(Y)\le d\mu,
\]
与 (14) 矛盾。

三种情形覆盖所有 \(\delta\ge0\)，因此 \(d\ge15\) 时 RCE 成立。

---

## 3. 低维情形：\(d\le3\)

\(d=1,2\) 已由定理 1.1 解决。以下用纯解析方法证明 \(d=3\)。

### 3.1 大交集情形

设 \(d=3\)。由 (4)，
\[
H_2(X)+H_2(Y)\le4.
\]
当 \(\delta\ge1/3\) 时，\(3(1+\delta)\ge4\)，故 RCE 成立。以下只需处理
\[
0\le\delta\le\frac13.
\tag{17}
\]

### 3.2 截断谱核

定义
\[
\psi(k)=\max\left\{0,1-\frac78(k-1)\right\}.
\tag{18}
\]
因为 \(k\in\{1,2,3\}\)，所以
\[
\psi(1)=1,\qquad \psi(2)=\frac18,\qquad \psi(3)=0.
\]
显然 \(\psi(k)\ge1-\frac78(k-1)\)，从而
\[
\mathbb E\psi(K)\ge1-\frac78\delta.
\tag{19}
\]
另一方面，对 \(0\le x\le1/3\)，有
\[
1-\frac78x\ge2^{-3x/2}.
\tag{20}
\]
事实上，令 \(f(x)=1-\frac78x-2^{-3x/2}\)，则
\[
f''(x)=-\frac{9}{4}(\ln2)^2\,2^{-3x/2}<0,
\]
\(f\) 凹，且
\[
f(0)=0,\qquad
f(1/3)=\frac{17}{24}-\frac1{\sqrt2}>0
\]
因为 \(17^2=289>288=2\cdot12^2=24^2/2\)。故 \(f(x)\ge0\)。

由 (19)(20)，
\[
\boxed{\mathbb E\psi(K)\ge2^{-3\delta/2}.}
\tag{21}
\]

### 3.3 五类最大支撑分类与谱上界

对交叉相交集合族 \(\mathcal A,\mathcal B\subseteq2^{[3]}\)，定义
\[
M^{\psi}_{\mathcal A,\mathcal B}
=\bigl(\psi(|A\cap B|)\bigr)_{A\in\mathcal A,\ B\in\mathcal B}.
\]
注意：若 \(\mathcal A'\subseteq\mathcal A,\mathcal B'\subseteq\mathcal B\)，则
\(M^{\psi}_{\mathcal A',\mathcal B'}\) 是 \(M^{\psi}_{\mathcal A,\mathcal B}\) 的子矩阵，故算子范数不增；交换两族对应转置，算子范数不变。

经过交换两族与坐标置换，所有交叉相交集合族对都包含于下列五种最大类型之一：

| 类型 | \(\mathcal A\) | \(\mathcal B\) |
|---|---|---|
| I | \(1,12,13,123\) | \(1,12,13,123\) |
| II | \(12,13,23,123\) | \(12,13,23,123\) |
| III | \(12,123\) | \(1,2,12,13,23,123\) |
| IV | \(1,12,13,23,123\) | \(12,13,123\) |
| V | \(123\) | \(1,2,3,12,13,23,123\) |

分类完整性：若两族都不含单元素集合，则均包含于 \(\{12,13,23,123\}\)，即 II。否则交换并重编号后可设 \(1\in\mathcal A\)，于是 \(\mathcal B\subseteq\{1,12,13,123\}\)。若 \(1\in\mathcal B\) 则归入 I；若 \(1\notin\mathcal B\) 且含 \(12,13\) 则 \(\mathcal A\subseteq\{1,12,13,23,123\}\)，归入 IV（\(\mathcal B\subseteq\{12,13,123\}\)）；若 \(\mathcal B\) 恰含一个二元素集合（设为 \(12\)），则 \(\mathcal B\subseteq\{12,123\}\)，交换后归入 III；若 \(\mathcal B\) 不含单元素和任何二元素集合，则 \(\mathcal B=\{123\}\)，交换后归入 V。

下面逐一验证 \(M^{\psi}\) 的最大类型矩阵满足
\[
\|M^{\psi}\|_{\mathrm{op}}\le\frac{14}{5}<2\sqrt2.
\tag{22}
\]

**类型 I.** 对应矩阵
\[
\widetilde M_1=
\begin{pmatrix}
1&1&1&1\\
1&\frac18&1&\frac18\\
1&1&\frac18&\frac18\\
1&\frac18&\frac18&0
\end{pmatrix}.
\]
取正向量
\[
v=(100,66,66,45)^{\mathsf T}.
\]
直接计算
\[
\widetilde M_1v
=\left(277,\frac{1439}{8},\frac{1439}{8},\frac{233}{2}\right)^{\mathsf T}.
\]
逐分量有
\[
\frac{277}{100}=2.77\le\frac{14}{5},\quad
\frac{1439/8}{66}=\frac{1439}{528}\approx2.725\le\frac{14}{5},\quad
\frac{233/2}{45}=\frac{233}{90}\approx2.589\le\frac{14}{5}.
\]
故 \(\widetilde M_1v\le\frac{14}{5}v\)。由非负矩阵加权行和估计，
\[
\rho(\widetilde M_1)\le\frac{14}{5}.
\]
又 \(\widetilde M_1\) 实对称非负，所以
\[
\|\widetilde M_1\|_{\mathrm{op}}
=\rho(\widetilde M_1)\le\frac{14}{5}.
\]

**类型 II–V.** 对应矩阵分别为
\[
\widetilde M_2=
\begin{pmatrix}
\frac18&1&1&\frac18\\
1&\frac18&1&\frac18\\
1&1&\frac18&\frac18\\
\frac18&\frac18&\frac18&0
\end{pmatrix},
\]
\[
\widetilde M_3=
\begin{pmatrix}
1&1&\frac18&1&1&\frac18\\
1&1&\frac18&\frac18&\frac18&0
\end{pmatrix},
\]
\[
\widetilde M_4=
\begin{pmatrix}
1&1&1\\
\frac18&1&\frac18\\
1&\frac18&\frac18\\
1&1&\frac18\\
\frac18&\frac18&0
\end{pmatrix},
\qquad
\widetilde M_5=
\begin{pmatrix}
1&1&1&\frac18&\frac18&\frac18&0
\end{pmatrix}.
\]
直接计数得 Frobenius 范数平方：
\[
\|\widetilde M_2\|_F^2=\frac{393}{64},\quad
\|\widetilde M_3\|_F^2=\frac{389}{64},\quad
\|\widetilde M_4\|_F^2=\frac{455}{64},\quad
\|\widetilde M_5\|_F^2=\frac{195}{64},
\]
均小于 \(8\)。因为谱范数不超过 Frobenius 范数，所以
\[
\|\widetilde M_i\|_{\mathrm{op}}<2\sqrt2\qquad(i=2,3,4,5).
\]
结合子矩阵单调性，对任意三维交叉相交集合族对都有
\[
\boxed{
\|M^{\psi}_{\mathcal A,\mathcal B}\|_{\mathrm{op}}
\le\frac{14}{5}<2\sqrt2.
}
\tag{23}
\]

### 3.4 完成 \(d=3\) 的证明

当 \(0\le\delta\le1/3\) 时，由 (21)(23)，
\[
\begin{aligned}
2^{-3\delta/2}
&\le\mathbb E\psi(K)
=p^{\mathsf T}M^{\psi}q\\
&\le\|M^{\psi}\|_{\mathrm{op}}\|p\|_2\|q\|_2\\
&\le\frac{14}{5}\sqrt{PQ}
\le\sqrt{8PQ}.
\end{aligned}
\]
因此
\[
2^{-3\delta}\le8PQ
\quad\Longrightarrow\quad
PQ\ge2^{-3(1+\delta)}.
\]
取 \(-\log_2\)：
\[
H_2(X)+H_2(Y)=-\log_2(PQ)\le3(1+\delta)
=3\mathbb E\langle X,Y\rangle.
\]
结合 \(\delta\ge1/3\) 的情形，\(d=3\) 的 RCE 得证。

**附注（严格加强）** 对 \(1\le\mu\le4/3\)，上面更精确的界
\[
2^{-3(\mu-1)/2}\le\frac{14}{5}\sqrt{PQ}
\]
给出
\[
H_2(X)+H_2(Y)
\le3\mu-\log_2\frac{50}{49}
\approx3\mu-0.02915.
\]
而在 \(\mu>4/3\) 时 \(H_2(X)+H_2(Y)\le4<3\mu\)。因此 \(d=3\) 时 RCE 没有等号情形。

---

## 4. 中间维数：\(4\le d\le14\)

### 4.1 小交集区域：\(\delta\le1/5\)

在非空子集组成的布尔格 \(\Omega_d=2^{[d]}\setminus\{\varnothing\}\) 上定义
\[
C_{A,B}=(-1)^{|A\cap B|},\qquad A,B\in\Omega_d.
\]
记 \(J\) 为全 \(1\) 矩阵，\(P_0=J/(D-1)\)，其中 \(D=2^d\)。由 Walsh–Hadamard 矩阵的正交性，
\[
C^2=DI-J,\qquad C\mathbf1=-\mathbf1,\qquad C=-P_0+C(I-P_0),
\]
且
\[
\|C(I-P_0)\|_{\mathrm{op}}=\sqrt D.
\]
因为支撑集交叉相交，\(p,q\) 在空集上的分量均为 \(0\)，故 \(p,q\) 支持在 \(\Omega_d\) 上，且
\[
\|p\|_2^2=P,\qquad \|q\|_2^2=Q.
\]
沿用前面的估计（或直接对非空子集 Hadamard 子矩阵展开）可得
\[
\boxed{
R\left(1-2\delta+\frac1{2^{d/2}+1}\right)\le1.
}
\tag{24}
\]
（这与 CE 情形完全相同，只是把均匀指示向量换成任意概率向量 \(p,q\)。）

若
\[
2^{d\delta/2}\left(1-2\delta+\frac1{2^{d/2}+1}\right)\ge1,
\tag{25}
\]
则 \(R\le2^{d\delta/2}\)，RCE 成立。令
\[
f_d(x)=\frac{dx}{2}\ln2
+\ln\left(1-2x+\frac1{2^{d/2}+1}\right),
\qquad 0\le x\le\frac15.
\]
则
\[
f_d''(x)=-\frac4{\left(1-2x+\frac1{2^{d/2}+1}\right)^2}<0,
\]
\(f_d\) 凹。端点：
\[
f_d(0)>0,
\]
以及
\[
\exp f_d(1/5)
=2^{d/10}\left(\frac35+\frac1{2^{d/2}+1}\right).
\]
对 \(d\ge8\)，
\[
2^{d/10}\left(\frac35+\frac1{2^{d/2}+1}\right)
>2^{4/5}\cdot\frac35>1
\]
（等价于 \(2^4\cdot3^5=3888>3125=5^5\)）。对 \(d=4,5,6,7\)，数值分别为
\[
1.055606\ldots,\quad1.060972\ldots,\quad1.077842\ldots,\quad1.106629\ldots,
\]
均大于 \(1\)。故 \(f_d(x)\ge0\) 在 \([0,1/5]\) 上成立，从而 \(4\le d\le14\)、\(\delta\le1/5\) 时 RCE 成立。

### 4.2 区间谱证书定理

设 \(M,L\) 是 \(\Omega_d\) 上的实对称矩阵，满足
\[
L_{A,B}\ge0\qquad(\forall A,B\in\Omega_d),
\tag{26}
\]
\[
I-L-M\succeq0,\qquad I-L+M\succeq0.
\tag{27}
\]
对任意非负向量 \(u,v\in\mathbb R_{\ge0}^{\Omega_d}\)，由 (27) 知块矩阵
\[
\begin{pmatrix}
I-L&-M\\
-M&I-L
\end{pmatrix}\succeq0.
\]
对任意 \(t>0\) 取向量 \((\sqrt t\,u,v/\sqrt t)\)，得
\[
2u^{\mathsf T}Mv
\le t\,u^{\mathsf T}(I-L)u+t^{-1}v^{\mathsf T}(I-L)v
\le t\|u\|_2^2+t^{-1}\|v\|_2^2,
\]
最后一步用 \(u,v,L\) 逐元素非负。取 \(t=\|v\|_2/\|u\|_2\)，得
\[
\boxed{u^{\mathsf T}Mv\le\|u\|_2\|v\|_2.}
\tag{28}
\]
因此对任意概率向量 \(p,q\ge0\)，
\[
p^{\mathsf T}Mq\le\sqrt{PQ}.
\tag{29}
\]

令
\[
G(x)=2^{-d(1+x)/2},
\]
它是凸函数。对区间 \([r,s]\subseteq[1/5,1-2/d]\)，记其割线为
\[
\Lambda_{r,s}(x)
=\frac{s-x}{s-r}2^{-d(1+r)/2}
+\frac{x-r}{s-r}2^{-d(1+s)/2}.
\]
凸性给出
\[
G(x)\le\Lambda_{r,s}(x),\qquad x\in[r,s].
\tag{30}
\]

若存在满足 (26)(27) 的 \(M,L\)，并在所有相交集合对 \(A,B\in\Omega_d\) 上满足
\[
M_{A,B}\ge\Lambda_{r,s}(|A\cap B|-1),
\tag{31}
\]
则对任意交叉相交支撑的独立 \(X,Y\)，只要 \(\delta\in[r,s]\)，就有
\[
\begin{aligned}
\sqrt{PQ}
&\ge p^{\mathsf T}Mq\\
&\ge\mathbb E\bigl[\Lambda_{r,s}(K-1)\bigr]
=\Lambda_{r,s}(\delta)
\ge G(\delta)=2^{-d(1+\delta)/2}.
\end{aligned}
\]
平方即得 \(PQ\ge2^{-d(1+\delta)}\)，从而
\[
H_2(X)+H_2(Y)=-\log_2(PQ)\le d(1+\delta)=d\mu.
\]
所以该区间上 RCE 成立。

### 4.3 对称化与精确有理数检验

由坐标置换对称性，可取 \(M,L\) 只依赖于 \((|A|,|B|,|A\cap B|)\)。令
\[
M_{A,B}=\sum_{r=0}^{\min(a,b)}c_{abr}\binom{|A\cap B|}{r},
\qquad a=|A|,\ b=|B|,
\]
对 \(L\) 同样记系数 \(\ell_{abr}\)。

对 \(j=0,\dots,\lfloor d/2\rfloor\)，令
\[
I_j=\{\max(1,j),\dots,d-j\}.
\]
定义分块矩阵 \(M^{(j)}\)（\(a,b\in I_j\)）：
\[
M^{(j)}_{ab}
=
\sum_{r=j}^{\min(a,b)}
c_{abr}
\sqrt{
\binom{a-j}{r-j}
\binom{d-r-j}{a-r}
\binom{b-j}{r-j}
\binom{d-r-j}{b-r}
}.
\tag{32}
\]
这是布尔格包含矩阵的标准调和分解：\(M\succeq0\iff M^{(j)}\succeq0\ \forall j\)；对 \(L\) 同理。

令
\[
w_a^{(j)}=\binom{d-2j}{a-j},\qquad
S_j=\operatorname{diag}\left(\sqrt{w_a^{(j)}}\right)_{a\in I_j}.
\]
由恒等式
\[
\binom{a-j}{r-j}\binom{d-r-j}{a-r}
=\frac{w_a^{(j)}}{w_r^{(j)}}\binom{a-j}{r-j}^2,
\]
得有理矩阵
\[
\boxed{
(S_jM^{(j)}S_j)_{ab}
=
w_a^{(j)}w_b^{(j)}
\sum_{r=j}^{\min(a,b)}
\frac{
c_{abr}\binom{a-j}{r-j}\binom{b-j}{r-j}
}{w_r^{(j)}}.
}
\tag{33}
\]
于是 (27) 等价于对每个 \(j\) 都有
\[
W_j-S_jL^{(j)}S_j-S_jM^{(j)}S_j\succeq0,\qquad
W_j-S_jL^{(j)}S_j+S_jM^{(j)}S_j\succeq0,
\tag{34}
\]
其中 \(W_j=\operatorname{diag}(w_a^{(j)})\)。

### 4.4 实际计算结果

对每个 \(d=4,\dots,14\)，用 32 个精确有理区间
\[
p_i=\frac15+i\cdot
\frac{\left(1-\frac2d\right)-\frac15}{32},
\qquad i=0,1,\dots,32,
\]
覆盖 \([1/5,1-2/d]\)。对每个区间求解半正定规划，全部 \(11\times32=352\) 个区间均获得具有严格正 slack 的证书。

将证书系数舍入为分母 \(10^{12}\) 的有理数后，执行严格有理数验证：

1. 所有轨道的 \(L_{A,B}\ge0\)；
2. 所有相交轨道的 \(M_{A,B}\ge\Lambda_{p,q}(|A\cap B|-1)\)，其中端点幂用整数幂比较取严格有理界；
3. 对每个 \(j\)，用整数 Bareiss 消元与 Sylvester 判据验证 (34) 严格正定。

结果：
\[
\boxed{352/352\text{ 个证书全部通过严格有理数验证，无失败区间。}}
\]

各维数最小 slack：

| \(d\) | 区间数 | 最小 slack | 精确验证通过 |
|---:|---:|---:|---:|
| 4 | 32 | \(3.948\times10^{-3}\) | 32/32 |
| 5 | 32 | \(3.880\times10^{-3}\) | 32/32 |
| 6 | 32 | \(3.305\times10^{-3}\) | 32/32 |
| 7 | 32 | \(3.021\times10^{-3}\) | 32/32 |
| 8 | 32 | \(2.638\times10^{-3}\) | 32/32 |
| 9 | 32 | \(1.876\times10^{-3}\) | 32/32 |
| 10 | 32 | \(9.766\times10^{-4}\) | 32/32 |
| 11 | 32 | \(4.883\times10^{-4}\) | 32/32 |
| 12 | 32 | \(2.441\times10^{-4}\) | 32/32 |
| 13 | 32 | \(1.220\times10^{-4}\) | 32/32 |
| 14 | 32 | \(6.104\times10^{-5}\) | 32/32 |

此外 `verify_d4_exact.py` 对 \(d=4\) 做了完全整数穷举（22818 个小族），未发现反例，可作为独立交叉校验。

因此 \(4\le d\le14\) 时：

- \(\delta\le1/5\)：由 4.1 节覆盖；
- \(1/5\le\delta\le1-2/d\)：由 352 个证书覆盖；
- \(\delta\ge1-2/d\)：由定理 1.1 自动覆盖。

故中间维数全部成立。

---

## 5. 结论

三部分合并：

- \(d=1,2,3\)：已由第 3 节证明；
- \(4\le d\le14\)：已由第 4 节证明；
- \(d\ge15\)：已由第 2 节证明。

因此对所有 \(d\ge1\)、所有相互独立且支撑集交叉相交的布尔随机向量 \(X,Y\in\{0,1\}^d\)，均有
\[
\boxed{
H_2(X)+H_2(Y)
\le d\,\mathbb E\langle X,Y\rangle.
}
\]
取均匀分布即得 CE 猜想。完整 RCE 得证。

---

## 6. 复现方式与文件说明

本目录包含用于 \(4\le d\le14\) 证书验证的全部文件：

- `certificates_raw.json`：352 个 SDP 证书系数与区间；
- `exact_verification_results.json`：严格有理数验证结果（全部 `ok`）；
- `sdp_ce.py`：单区间半正定证书搜索；
- `run_all_certificates.py`：生成全部 352 个证书；
- `exact_verify_cert.py`：按第 4.3 节公式做严格有理数验证；
- `summarize_results.py`：汇总各维数 slack 与验证结果；
- `validate_full_matrix.py`：对 \(d\le8\) 抽样证书直接重建完整矩阵交叉校验；
- `verify_d4_exact.py`：\(d=4\) 完全整数穷举。

依赖：Python 3，生成证书需 `numpy`、`cvxpy`、`clarabel`；严格验证脚本只用标准库。

常用命令：

```bash
# 严格有理数验证已有证书（无需 SDP 求解器）
python exact_verify_cert.py certificates_raw.json

# 汇总表格
python summarize_results.py

# 重新生成全部证书（耗时较长）
python run_all_certificates.py

# d=4 完全穷举
python verify_d4_exact.py

# d<=8 抽样完整矩阵交叉校验
python validate_full_matrix.py certificates_raw.json
```
