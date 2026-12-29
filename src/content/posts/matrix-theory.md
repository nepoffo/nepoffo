---

title: 矩阵理论笔记
published: 2026-12-29
description: 从基与坐标、正交投影讲到线性映射和矩阵分解，再用谱半径与矩阵函数分析级数收敛和常微分方程组。
image: ""
tags: [矩阵理论, 线性代数]
category: 学习笔记
draft: false
lang: ""
---

## 一、线性空间引论

### 1.1 线性空间

#### 从向量空间到线性空间

空间是一种带有特定结构的集合。先从熟悉的 $n$ 维实向量出发。

设 $V$ 是 $\mathbb R^n$ 的非空子集。如果 $V$ 对通常的向量加法和实数数乘都封闭，那么 $V$ 就是一个实向量空间。这里的**封闭**，是说运算的结果仍在 $V$ 中。

把这个例子推广一下，就得到一般的线性空间。

| 从熟悉的情形出发       | 推广到一般情形                                               |
| ---------------------- | ------------------------------------------------------------ |
| 实数 $\mathbb R$       | 数域 $F$                                                     |
| $n$ 维实向量的非空集合 | 非空集合 $V$，例如齐次线性方程组的解集、矩阵集合、函数集合等 |
| 通常的向量加法和数乘   | 在 $V$ 上定义满足相应运算律的加法和数乘                      |

#### 数域（Field）

设 $F$ 是一个包含 $0$ 和 $1$ 的数集。如果 $F$ 中任意两数的和、差、积、商（除数不为 $0$）仍在 $F$ 中，即 $F$ 对四则运算封闭，就称 $F$ 为**数域**。

- 有理数集 $\mathbb Q$、实数集 $\mathbb R$、复数集 $\mathbb C$ 都是数域。
- 自然数集 $\mathbb N$、整数集 $\mathbb Z$ 都不是数域。例如 $1-2\notin\mathbb N$，$1/2\notin\mathbb Z$。

#### 加群

在非空集合 $V$ 上定义加法。对任意 $\alpha,\beta\in V$，都唯一确定一个和 $\alpha+\beta\in V$。如果加法还满足下面四条，就称 $(V,+)$ 为一个**加群**。

1. **交换律**　$\alpha+\beta=\beta+\alpha$。
2. **结合律**　$(\alpha+\beta)+\gamma=\alpha+(\beta+\gamma)$。
3. **存在零元素**　存在 $\theta\in V$，使任意 $\alpha\in V$ 都满足 $\alpha+\theta=\alpha$。
4. **存在负元素**　对任意 $\alpha\in V$，存在 $-\alpha\in V$，使 $\alpha+(-\alpha)=\theta$。

#### 线性空间的定义

设 $(V,+)$ 是一个加群，$F$ 是一个数域。对任意 $\lambda\in F$ 和 $\alpha\in V$，数乘运算唯一确定一个元素 $\lambda\alpha\in V$。

如果对任意 $\lambda,\mu\in F$ 和 $\alpha,\beta\in V$，下列四条都成立，就称 $V$ 为**数域 $F$ 上的线性空间**，记作 $(V,+,\cdot)$。

$$
\begin{aligned}
\lambda(\alpha+\beta)&=\lambda\alpha+\lambda\beta,\\
(\lambda+\mu)\alpha&=\lambda\alpha+\mu\alpha,\\
\lambda(\mu\alpha)&=(\lambda\mu)\alpha,\\
1\alpha&=\alpha.
\end{aligned}
$$

> 注意第二条里有两种加法。左边的 $\lambda+\mu$ 是我们熟悉的数的加法，右边的 $\lambda\alpha+\mu\alpha$ 是 $V$ 中的向量加法。

$V$ 中的元素称为**向量**，$F$ 中的元素称为**标量**。当 $F=\mathbb R$ 时，$V$ 是实线性空间。当 $F=\mathbb C$ 时，$V$ 是复线性空间。

#### 常见的线性空间

**1. 向量空间**　$\mathbb R^n$，其中 $n\ge 1$。

**2. 矩阵空间**　全体 $m\times n$ 复矩阵构成复线性空间

$$
\mathbb C^{m\times n}
=\left\{(a_{ij})_{m\times n}\mid a_{ij}\in\mathbb C\right\}.
$$

类似地，全体 $m\times n$ 实矩阵构成实线性空间 $\mathbb R^{m\times n}$。

**3. 多项式空间**　用 $P_n(F)$ 表示次数不超过 $n$ 的一元 $F$ 系数多项式连同零多项式构成的空间。在复数域上，

$$
P_n(\mathbb C)=\left\{\sum_{i=0}^{n}a_i x^i\ \middle|\ a_i\in\mathbb C\right\}.
$$

**4. 函数空间**　在闭区间 $[a,b]$（$a<b$）上考虑下列五个实值函数集合。

| 集合  | 包含的函数     |
| ----- | -------------- |
| $S_1$ | 全体多项式函数 |
| $S_2$ | 全体可微函数   |
| $S_3$ | 全体连续函数   |
| $S_4$ | 全体可积函数   |
| $S_5$ | 全体函数       |

它们都是 $\mathbb R$ 上的线性空间，且有

$$
S_1\subsetneq S_2\subsetneq S_3\subsetneq S_4\subsetneq S_5.
$$

**5. 离散时间信号空间**　全体双边实信号序列构成一个实线性空间。每个向量都是一整条序列，

$$
(x_k)_{k\in\mathbb Z},\qquad x_k\in\mathbb R,\quad k=0,\pm1,\pm2,\ldots
$$

#### 线性空间的性质

1. 零向量 $\theta$ 唯一。
2. 每个向量 $\alpha$ 的负向量 $-\alpha$ 唯一。
3. 对任意 $k\in F$ 和 $\alpha\in V$，有 $0\alpha=\theta$，$(-1)\alpha=-\alpha$，$k\theta=\theta$。
4. 若 $k\alpha=\theta$，则 $k=0$ 或 $\alpha=\theta$。

**加法和数乘统称为线性运算。** 若 $\alpha_1,\ldots,\alpha_n\in V$，$k_1,\ldots,k_n\in F$，且

$$
\alpha=k_1\alpha_1+\cdots+k_n\alpha_n,
$$

就称 $\alpha$ 是向量组 $\alpha_1,\ldots,\alpha_n$ 的一个**线性组合**，也说 $\alpha$ 可由这组向量**线性表示**。

### 1.2 线性子空间

#### 定义与平凡子空间

设 $V$ 是数域 $F$ 上的线性空间，$W$ 是 $V$ 的非空子集。若沿用 $V$ 的加法和数乘，$W$ 也构成 $F$ 上的线性空间，就称 $W$ 是 $V$ 的**线性子空间**。

只含零向量的集合 $\{\theta\}$ 是**零子空间**，也记作 $\{0\}$。$V$ 本身也是 $V$ 的子空间。$\{\theta\}$ 和 $V$ 称为 $V$ 的**平凡子空间**。

#### 子空间判定定理

设 $\varnothing\ne W\subseteq V$，以下三个命题等价。

1. $W$ 是 $V$ 的子空间。
2. $W$ 同时对数乘和加法封闭。
   - 任取 $k\in F$ 和 $\alpha\in W$，有 $k\alpha\in W$。
   - 任取 $\alpha,\beta\in W$，有 $\alpha+\beta\in W$。
3. $W$ 对线性组合封闭。任取 $k,\ell\in F$ 和 $\alpha,\beta\in W$，都有 $k\alpha+\ell\beta\in W$。

> **先检查零向量。** 若 $\theta\notin W$，则 $W$ 不可能是子空间。若 $\theta\in W$，还需检查封闭性。

#### 和空间与交空间

设 $W_1,W_2$ 都是 $V$ 的子空间。

**交空间**由同时属于两个子空间的向量组成。

$$
W_1\cap W_2
=\{\alpha\mid \alpha\in W_1,\ \alpha\in W_2\}.
$$

**和空间**由分别从两个子空间各取一个向量相加得到的所有结果组成。

$$
W_1+W_2
=\{\alpha_1+\alpha_2\mid \alpha_1\in W_1,\ \alpha_2\in W_2\}.
$$

$W_1\cap W_2$ 和 $W_1+W_2$ 都是 $V$ 的子空间。

> **并集不一定是子空间。** 例如在 $\mathbb R^2$ 中，$(1,0)$ 与 $(0,1)$ 都属于两条坐标轴的并集，但它们的和 $(1,1)$ 不在其中。一般地，两个子空间的并集是子空间，当且仅当其中一个包含另一个。

#### 直和与直和分解

若和空间 $W_1+W_2$ 中每个向量 $\alpha$ 都**唯一**地表示为 $\alpha=\alpha_1+\alpha_2$（$\alpha_1\in W_1,\ \alpha_2\in W_2$），则称 $W_1+W_2$ 为**直和**，记作 $W_1\oplus W_2$。

以下四个条件等价。

1. $W_1+W_2$ 是直和（任意向量表法唯一）。
2. 零向量 $\theta$ 的表法唯一（$\alpha_1+\alpha_2=\theta\implies \alpha_1=\alpha_2=\theta$）。
3. $W_1\cap W_2=\{\theta\}$。
4. $\dim(W_1+W_2)=\dim W_1+\dim W_2$（有限维情形）。

**经典例（对称与反对称矩阵直和分解）**　全体 $n$ 阶实矩阵可唯一分解为实对称矩阵与实反对称矩阵之和，即 $\mathbb R^{n\times n}=W_{\text{对称}}\oplus W_{\text{反对称}}$，分解公式为

$$
A=\frac{1}{2}(A+A^T)+\frac{1}{2}(A-A^T).
$$

#### 矩阵的零空间、列空间与向量组张成的子空间

设 $A\in\mathbb C^{m\times n}$。

**1. 零空间（核空间）**　齐次线性方程组 $Ax=0$ 的解集称为 $A$ 的零空间。

$$
N(A)=\{x\in\mathbb C^n\mid Ax=0\}.
$$

**2. 列空间**　所有能写成 $Ax$ 的向量构成 $A$ 的列空间。

$$
\begin{aligned}
R(A)&=\{Ax\mid x\in\mathbb C^n\}\\
&=\{y\in\mathbb C^m\mid \exists\,x\in\mathbb C^n,\ y=Ax\}.
\end{aligned}
$$

将 $A$ 按列写成 $A=[\alpha_1,\ldots,\alpha_n]$，取 $x=[k_1,\ldots,k_n]^T$，就有 $Ax=k_1\alpha_1+\cdots+k_n\alpha_n$。因此

$$
R(A)=\{k_1\alpha_1+\cdots+k_n\alpha_n\mid k_1,\ldots,k_n\in\mathbb C\}.
$$

> 判断 $y$ 是否属于列空间，只要看方程组 $Ax=y$ **有没有解**。注意 $N(A)$ 中的向量有 $n$ 个分量，$R(A)$ 中的向量有 $m$ 个分量。设 $r=\operatorname{rank}(A)$，则 $\dim R(A)=r$，$\dim N(A)=n-r$（切勿误记为 $m-r$）。

**3. 张成的子空间**　更一般地，设 $\alpha_1,\ldots,\alpha_n$ 是 $F$ 上的线性空间 $V$ 中的一组向量。它们的所有线性组合构成的集合

$$
\begin{aligned}
W&=\{k_1\alpha_1+\cdots+k_n\alpha_n\mid k_i\in F,\ i=1,\ldots,n\}\\
&=\operatorname{span}(\alpha_1,\ldots,\alpha_n)
\end{aligned}
$$

称为这组向量**张成的子空间**。矩阵的列空间正是它的列向量组张成的子空间。

### 1.3 基与坐标

#### 线性相关与线性无关

对向量组 $\alpha_1,\ldots,\alpha_n$，考察方程

$$
k_1\alpha_1+\cdots+k_n\alpha_n=\theta,\qquad k_1,\ldots,k_n\in F.
$$

如果只有零解，这组向量就**线性无关**。如果有一组不全为零的系数使等式成立，这组向量就**线性相关**。

- 单个零向量线性相关，单个非零向量线性无关。
- 线性无关向量组的任意子组都线性无关。
- 线性相关向量组的任意扩充组都线性相关。

> **整体无关，部分无关。部分相关，整体相关。**

**例　数域对线性相关性的影响**

在向量空间 $\mathbb C$ 中，向量 $i$ 和 $1$ 是否线性相关？先看系数能从哪个数域里取。

$$
k_1\cdot i+k_2\cdot 1=0.
$$

- 在复数域 $\mathbb C$ 上，取 $k_1=-1$，$k_2=i$ 就得到一组非平凡解，所以 $i$ 和 $1$ **线性相关**。
- 在实数域 $\mathbb R$ 上，$k_1,k_2$ 都是实数。分别比较虚部和实部，得到 $k_1=k_2=0$，所以 $i$ 和 $1$ **线性无关**。

#### Casorati 行列式

**例　证明三个离散信号线性无关**

$$
x_k=(-1)^k,\qquad y_k=2^k,\qquad z_k=3^k.
$$

假设对所有 $k\in\mathbb Z$ 都有

$$
\ell_1 x_k+\ell_2 y_k+\ell_3 z_k=0.
$$

既然每个时刻都要成立，就挑 $k=0,1,2$ 三个时刻，把方程联立起来。

$$
\begin{bmatrix}
1&1&1\\
-1&2&3\\
1&4&9
\end{bmatrix}
\begin{bmatrix}
\ell_1\\ \ell_2\\ \ell_3
\end{bmatrix}
=\begin{bmatrix}0\\0\\0\end{bmatrix}.
$$

这个 Casorati 行列式刚好是范德蒙德行列式。

$$
\begin{vmatrix}
1&1&1\\
-1&2&3\\
1&4&9
\end{vmatrix}
=(2+1)(3+1)(3-2)=12\ne 0.
$$

所以 $\ell_1=\ell_2=\ell_3=0$，三个离散信号线性无关。

> **取特殊值构造行列式。** 只要选出的几个时刻已经迫使系数全为零，就够了。如果这一次算出的行列式为零，还不能直接断定原来的信号线性相关。

#### 唯一表示定理

如果 $\alpha_1,\ldots,\alpha_n$ 原本线性无关，加入一个向量 $\beta$ 后变得线性相关，那么 $\beta$ 一定可以由 $\alpha_1,\ldots,\alpha_n$ 线性表示，且**表示方法唯一**。

为什么能解出 $\beta$？在非平凡关系

$$
k_1\alpha_1+\cdots+k_n\alpha_n+c\beta=\theta
$$

中，$c$ 必定非零，否则原来的向量组就线性相关了。将 $\beta$ 移到一边，除以它的系数即可。若有两种表示，两式相减，再由原向量组线性无关，就知道对应的系数一定相等。

#### 极大线性无关组和秩

从给定的向量组中选出一个子组，如果它满足下面两条，就叫作原向量组的**极大线性无关组**。

1. 选出的子组线性无关。
2. 从原向量组剩下的向量中再添任意一个，都会变得线性相关。

极大线性无关组中向量的个数称为原向量组的**秩**（rank）。

**例　求下列向量组在复数域上的极大线性无关组**

$$
\alpha_1=\begin{bmatrix}1\\-1\end{bmatrix},\qquad
\alpha_2=\begin{bmatrix}i\\1\end{bmatrix},\qquad
\alpha_3=\begin{bmatrix}i-1\\0\end{bmatrix}.
$$

注意到

$$
\alpha_3=i(\alpha_1+\alpha_2),
$$

所以三个向量线性相关。再看任取两个向量的情形，

$$
\begin{aligned}
\det[\alpha_1,\alpha_2]&=1+i,\\
\det[\alpha_1,\alpha_3]&=i-1,\\
\det[\alpha_2,\alpha_3]&=1-i.
\end{aligned}
$$

三个行列式都不为零，因此下面三组都是极大线性无关组。

$$
\{\alpha_1,\alpha_2\},\quad
\{\alpha_1,\alpha_3\},\quad
\{\alpha_2,\alpha_3\}.
$$

> **极大线性无关组可以不唯一，但秩唯一。** 这里的秩为 $r=2$。

#### 基和坐标

设 $V$ 是数域 $F$ 上的线性空间。若 $V$ 中的向量组 $\alpha_1,\ldots,\alpha_n$ 满足以下两个条件，就称它是 $V$ 的一个**基底**，也称一组**基**。

1. $\alpha_1,\ldots,\alpha_n$ 线性无关。
2. $V$ 中任意向量都能由 $\alpha_1,\ldots,\alpha_n$ 线性表示，即它们张成 $V$。

设 $X=[x_1,\ldots,x_n]$ 是 $V$ 的一组有序基。对任意 $x\in V$，都有唯一的表示

$$
x=\sum_{i=1}^{n}\alpha_i x_i
=[x_1,\ldots,x_n]
\begin{bmatrix}
\alpha_1\\ \vdots\\ \alpha_n
\end{bmatrix}.
$$

这里的 $\alpha_i$ 是标量。有序数组

$$
[x]_X=[\alpha_1,\ldots,\alpha_n]^T\in F^n
$$

称为 $x$ 在基 $X$ 下的**坐标**。

> **书写习惯**　基向量组写在左边，坐标列向量写在右边，即 $x=X[x]_X$。向量和有序基一旦确定，坐标就唯一确定。换一组基，同一个向量的坐标通常也会变。

#### 过渡矩阵（变换矩阵）与坐标变换

设 $X=[x_1,\ldots,x_n]$ 和 $Y=[y_1,\ldots,y_n]$ 是 $V$ 的两组有序基。把每个新基向量 $y_i$ 用原来的基 $X$ 表示，

$$
\begin{aligned}
y_i&=a_{1i}x_1+\cdots+a_{ni}x_n\\
&=[x_1,\ldots,x_n]
\begin{bmatrix}a_{1i}\\ \vdots\\ a_{ni}\end{bmatrix}.
\end{aligned}
$$

把这些坐标列依次拼起来，得到

$$
\begin{aligned}
A&=\bigl[ [y_1]_X,\ldots,[y_n]_X \bigr]=(a_{ij})\in F^{n\times n},\\
[y_1,\ldots,y_n]&=[x_1,\ldots,x_n]A.
\end{aligned}
$$

按这里的约定，$A$ 是**由基 $X$ 到基 $Y$ 的过渡矩阵**。

1. $A$ 可逆。
2. 由基 $Y$ 到基 $X$ 的过渡矩阵为 $A^{-1}$。
3. 同一个向量在两组基下的坐标满足 $\alpha=A\beta$，即 $\beta=A^{-1}\alpha$。

**第三条的推导**　对任意 $x\in V$，设

$$
x=\sum_{i=1}^n\alpha_i x_i=\sum_{i=1}^n\beta_i y_i,
$$

记 $\alpha=[x]_X$，$\beta=[x]_Y$。把 $Y=XA$ 代入，得到

$$
X\alpha=Y\beta=XA\beta.
$$

两边都是用基 $X$ 表示同一个向量。由坐标的唯一性，

$$
\begin{bmatrix}\alpha_1\\ \vdots\\ \alpha_n\end{bmatrix}
=A\begin{bmatrix}\beta_1\\ \vdots\\ \beta_n\end{bmatrix},
\qquad
\begin{bmatrix}\beta_1\\ \vdots\\ \beta_n\end{bmatrix}
=A^{-1}\begin{bmatrix}\alpha_1\\ \vdots\\ \alpha_n\end{bmatrix}.
$$

> **别把方向记反。** 从旧基换到新基，基向量组右乘 $A$。同一个向量从旧坐标换到新坐标，坐标列左乘 $A^{-1}$。

#### 维数、基扩充定理与维数定理

**维数**　在线性空间 $V$ 中，如果线性无关向量组所含向量的个数有最大值，就称这个最大值为 $V$ 的维数，记作 $\dim V$。它也等于 $V$ 的任意一组基所含的向量个数。

可以把维数理解成自由度。选定一组基之后，要报出几个标量，才能唯一确定空间中的一个向量？

- $\dim V<\infty$ 时，$V$ 是有限维空间。
- 若能找到任意多个线性无关的向量，就称 $V$ 为无限维空间，记作 $\dim V=\infty$。

下文除函数空间等特别说明的情形外，均讨论有限维空间。

**常见线性空间的维数**

| 线性空间                | 数域 $F$                  | 维数                | 说明                                                                                  |
| ----------------------- | ------------------------- | ------------------- | ------------------------------------------------------------------------------------- |
| $\mathbb C$             | $\mathbb C$ / $\mathbb R$ | $1$ / $2$           | 复数域基为 $\{1\}$，实数域基为 $\{1,i\}$                                              |
| $P_n(F)$                | 系数域 $F$                | $n+1$               | 一组基为 $1,x,\ldots,x^n$                                                             |
| $\mathbb C^{m\times n}$ | $\mathbb C$ / $\mathbb R$ | $mn$ / $2mn$        | 实数域上每个复元素占 $2$ 个自由度（如 $\dim_{\mathbb R}\mathbb C^{10\times 10}=200$） |
| $n$ 阶实对称矩阵        | $\mathbb R$               | $\dfrac{n(n+1)}{2}$ | 主对角线 $n$ 个 $+$ 上三角 $\dfrac{n(n-1)}{2}$ 个                                     |
| $n$ 阶实反对称矩阵      | $\mathbb R$               | $\dfrac{n(n-1)}{2}$ | 主对角线恒为 $0$，仅由上三角决定                                                      |

**基扩充定理**　设 $\dim V=n$。

1. $V$ 中任意 $n$ 个线性无关的向量都构成 $V$ 的一组基。
2. 任意线性无关向量组 $x_1,\ldots,x_m$（$1\le m\le n$）都可以扩充为 $V$ 的一组基。

**维数定理**　设 $W_1,W_2$ 是有限维线性空间 $V$ 的两个子空间，则

$$
\boxed{\dim(W_1+W_2)=\dim W_1+\dim W_2-\dim(W_1\cap W_2)}.
$$

**用矩阵求和空间与交空间**

已知 $W_1$ 和 $W_2$ 的生成向量组，要求和空间、交空间的维数时，可以这样做。

1. 在同一组基下，把两组向量的坐标分别按列排成 $A=[\alpha_1,\ldots,\alpha_p]$ 和 $B=[\beta_1,\ldots,\beta_q]$。分别求秩，得到 $\dim W_1$ 和 $\dim W_2$。
2. 拼成大矩阵 $[A\ B]$，做初等行变换，求出 $r=\operatorname{rank}[A\ B]=\dim(W_1+W_2)$（主元列对应的原向量即为 $W_1+W_2$ 的一组基）。
3. 套用维数定理，得到 $\dim(W_1\cap W_2)=\dim W_1+\dim W_2-r$。
4. 要求交空间的基，先解 $Ak=B\ell$，即求 $[A\ {-B}]$ 的零空间的一组基。将每个解向量的前 $p$ 个分量 $k$ 代入 $Ak$，就得到交空间的一个生成组。若 $A,B$ 的列分别是两个子空间的基，这些像向量直接构成一组基。若原生成组有冗余，还要去掉零向量并取极大线性无关组。

若要证明和是**直和**，可以直接用下面的等价关系。

$$
\begin{aligned}
&\dim(W_1+W_2)=\dim W_1+\dim W_2\\
\iff{}&\dim(W_1\cap W_2)=0\\
\iff{}&W_1\cap W_2=\{\theta\}\\
\iff{}&W_1+W_2=W_1\oplus W_2.
\end{aligned}
$$

#### 维数定理的证明

**第一步，先取交空间的基，再分别扩充。**

设

$$
\dim W_1=m_1,\qquad \dim W_2=m_2,\qquad \dim(W_1\cap W_2)=n.
$$

取 $x_1,\ldots,x_n$ 为 $W_1\cap W_2$ 的一组基。利用基扩充定理，分别得到 $W_1$ 和 $W_2$ 的基，

$$
\begin{aligned}
\mathcal B_1&=(x_1,\ldots,x_n,\ y_1,\ldots,y_{m_1-n}),\\
\mathcal B_2&=(x_1,\ldots,x_n,\ z_1,\ldots,z_{m_2-n}).
\end{aligned}
$$

**第二步，把公共部分只写一次。**

将两组基合并，得到向量组

$$
\mathcal B=(x_1,\ldots,x_n,\ y_1,\ldots,y_{m_1-n},\ z_1,\ldots,z_{m_2-n}).
$$

$W_1+W_2$ 中的每个向量都能写成 $w_1+w_2$，其中 $w_1\in W_1$，$w_2\in W_2$。分别用 $\mathcal B_1,\mathcal B_2$ 展开，再合并 $x_i$ 的系数，就有

$$
W_1+W_2=\operatorname{span}(\mathcal B).
$$

**第三步，证明合并后的向量组线性无关。**

设

$$
\sum_{i=1}^{n} k_i x_i
+\sum_{j=1}^{m_1-n} p_j y_j
+\sum_{\ell=1}^{m_2-n} q_\ell z_\ell
=\theta.
$$

把含 $z_\ell$ 的项移到右边，

$$
\underbrace{\sum_{i=1}^{n} k_i x_i+\sum_{j=1}^{m_1-n} p_j y_j}_{\in W_1}
=\underbrace{-\sum_{\ell=1}^{m_2-n} q_\ell z_\ell}_{\in W_2}.
$$

等号两边是同一个向量。它既属于 $W_1$，又属于 $W_2$，所以能用交空间的基 $x_1,\ldots,x_n$ 表示。于是存在 $c_1,\ldots,c_n\in F$，使得

$$
-\sum_{\ell=1}^{m_2-n} q_\ell z_\ell
=\sum_{i=1}^{n}c_i x_i.
$$

由于 $x_1,\ldots,x_n,z_1,\ldots,z_{m_2-n}$ 是 $W_2$ 的一组基，线性无关，所以所有 $q_\ell$ 和 $c_i$ 都为零。代回原式，

$$
\sum_{i=1}^{n} k_i x_i+\sum_{j=1}^{m_1-n}p_j y_j=\theta.
$$

再利用 $W_1$ 的基 $\mathcal B_1$ 线性无关，得到所有 $k_i$ 和 $p_j$ 也都为零。故 $\mathcal B$ 线性无关。

**第四步，数基向量的个数。**

$\mathcal B$ 既张成 $W_1+W_2$，又线性无关，所以它是 $W_1+W_2$ 的一组基。于是

$$
\begin{aligned}
\dim(W_1+W_2)
&=n+(m_1-n)+(m_2-n)\\
&=m_1+m_2-n\\
&=\dim W_1+\dim W_2-\dim(W_1\cap W_2).
\end{aligned}
$$

> 当交空间只有零向量时，取空集 $\varnothing$ 为它的基，维数为 $0$。此时证明中的公共部分留空即可。

### 1.4 内积空间

#### 内积的定义

设 $F=\mathbb R$ 或 $\mathbb C$，$V$ 是 $F$ 上的线性空间。对任意两个向量 $\alpha,\beta\in V$，定义一个数 $(\alpha,\beta)\in F$。若对任意 $x,y,z\in V$ 和 $k\in F$ 都满足以下四条，就称 $(x,y)$ 为 $x$ 与 $y$ 的**内积**，称 $V$ 为**内积空间**。

| 性质       | 表达式                                  |
| ---------- | --------------------------------------- |
| 共轭对称性 | $(x,y)=\overline{(y,x)}$                |
| 可加性     | $(x+y,z)=(x,z)+(y,z)$                   |
| 齐次性     | $(kx,y)=k(x,y)$                         |
| 正定性     | $(x,x)\ge 0$，且 $(x,x)=0\iff x=\theta$ |

有限维实内积空间称为**欧几里得空间**，简称**欧氏空间**。有限维复内积空间称为**酉空间**。

**几个容易忽略的地方**

1. 内积空间的维数就是它作为线性空间的维数。把原来的内积限制在线性子空间上，这个子空间仍是内积空间。
2. 这里约定内积对**第一个变量线性**，对**第二个变量共轭线性**。从第二个位置提出复数时，别漏掉共轭。
3. 零向量与任意向量的内积都等于数 $0$，即 $(\theta,x)=(x,\theta)=0$。

第二条可以直接由共轭对称性推出。

$$
\begin{aligned}
(x,ky)
&=\overline{(ky,x)}
=\overline{k(y,x)}\\
&=\overline{k}\,\overline{(y,x)}
=\overline{k}(x,y).
\end{aligned}
$$

#### 实向量和复向量的标准内积

取列向量 $x=[x_1,\ldots,x_n]^T$，$y=[y_1,\ldots,y_n]^T$。

**在 $\mathbb R^n$ 上**，标准内积为

$$
(x,y)=y^T x=x_1y_1+\cdots+x_ny_n.
$$

它满足内积的四条性质，$\mathbb R^n$ 在这个内积下是欧氏空间。

**在 $\mathbb C^n$ 上**，标准内积为

$$
(x,y)=y^H x=x_1\overline{y_1}+\cdots+x_n\overline{y_n}.
$$

其中 $y^H=\overline y^{\,T}=[\overline{y_1},\ldots,\overline{y_n}]$ 表示 $y$ 的**共轭转置**。$\mathbb C^n$ 在这个内积下是酉空间。

#### 复向量空间上的一般二次型内积

取 $A\in\mathbb C^{n\times n}$，对 $x,y\in\mathbb C^n$ 定义

$$
(x,y)=y^H A x.
$$

矩阵 $A$ 需要满足什么条件，这个式子才能定义内积？

**先看共轭对称性。** 左右两边分别为

$$
\begin{aligned}
(x,y)&=y^H A x,\\
\overline{(y,x)}&=\overline{x^H A y}=(x^H A y)^H=y^H A^H x.
\end{aligned}
$$

两式对一切 $x,y$ 都相等，等价于 $A=A^H$。

**可加性和齐次性**直接由矩阵乘法得到。

$$
\begin{aligned}
y^H A(x+z)&=y^H A x+y^H A z,\\
y^H A(kx)&=k\,y^H A x.
\end{aligned}
$$

**最后看正定性。** 对任意 $x\in\mathbb C^n$，要有

$$
x^H A x\ge 0,\qquad x^H A x=0\iff x=0.
$$

所以，$y^H A x$ 定义内积的充要条件是 **$A$ 为正定 Hermite 矩阵**。

#### Hermite 矩阵与正定矩阵

设 $A=(a_{ij})\in\mathbb C^{n\times n}$。

- 若 $A^H=A$，则称 $A$ 为 **Hermite 矩阵**（厄米矩阵）。
- 若 $A^H=-A$，则称 $A$ 为**反 Hermite 矩阵**。

> **Hermite 矩阵的对角元一定是实数。** 因为 $a_{ij}=\overline{a_{ji}}$，令 $i=j$ 就有 $a_{ii}=\overline{a_{ii}}$。

**例　验证一个矩阵是 Hermite 矩阵**

$$
A=\begin{bmatrix}1&i\\-i&2\end{bmatrix}.
$$

先转置，再取共轭，

$$
A^T=\begin{bmatrix}1&-i\\i&2\end{bmatrix},\qquad
A^H=\overline{A^T}=\begin{bmatrix}1&i\\-i&2\end{bmatrix}=A.
$$

**复二次型与正定性**　设 $A$ 是 Hermite 矩阵，$x=[x_1,\ldots,x_n]^T\in\mathbb C^n$ 是未定元向量。定义复二次型

$$
f(x)=x^H A x,
$$

称 $A$ 为 $f(x)$ 的矩阵。由于 $\overline{f(x)}=x^H A^H x=f(x)$，$f(x)$ 取实数值。

| 对 $f(x)$ 的要求          | 二次型       | 矩阵       |
| ------------------------- | ------------ | ---------- |
| 对一切 $x\ne 0$，$f(x)>0$ | 正定二次型   | 正定矩阵   |
| 对一切 $x$，$f(x)\ge 0$   | 半正定二次型 | 半正定矩阵 |
| 对一切 $x\ne 0$，$f(x)<0$ | 负定二次型   | 负定矩阵   |
| 对一切 $x$，$f(x)\le 0$   | 半负定二次型 | 半负定矩阵 |

> **验证完 $A=A^H$，还得单独判断正定性。** 现在可以按定义展开 $x^H A x$，再配方检查等号成立的条件。后面还可以用特征值判断。

#### 例　用配方判断复二次型的正定性

设 $x=[x_1,x_2]^T\in\mathbb C^2$。比较下面两个 Hermite 矩阵对应的二次型，它们只在右下角相差 $1$。

$$
A=\begin{bmatrix}1&i\\-i&2\end{bmatrix},\qquad
A'=\begin{bmatrix}1&i\\-i&1\end{bmatrix}.
$$

**第一步，先乘开。**

$$
\begin{aligned}
f(x)
&=\begin{bmatrix}\overline{x_1}&\overline{x_2}\end{bmatrix}
\begin{bmatrix}1&i\\-i&2\end{bmatrix}
\begin{bmatrix}x_1\\x_2\end{bmatrix}\\
&=|x_1|^2+i\overline{x_1}x_2-i\overline{x_2}x_1+2|x_2|^2.
\end{aligned}
$$

**第二步，把 $|x_1+i x_2|^2$ 展开，和上式对照。**

$$
\begin{aligned}
|x_1+i x_2|^2
&=\overline{(x_1+i x_2)}(x_1+i x_2)\\
&=(\overline{x_1}-i\overline{x_2})(x_1+i x_2)\\
&=|x_1|^2+i\overline{x_1}x_2-i\overline{x_2}x_1+|x_2|^2.
\end{aligned}
$$

**矩阵 $A$**　配完方还剩一项 $|x_2|^2$，

$$
x^H A x=|x_1+i x_2|^2+|x_2|^2\ge 0.
$$

等号成立时，第二项给出 $x_2=0$，再由第一项得到 $x_1=0$。所以只有零向量能让二次型取到 $0$，**$A$ 正定**。

**矩阵 $A'$**　右下角改成 $1$ 后，恰好只剩下一个模平方，

$$
x^H A' x=|x_1+i x_2|^2\ge 0.
$$

只要 $x_1=-i x_2$ 就能取到等号。例如取非零向量

$$
x=\begin{bmatrix}-i\\1\end{bmatrix},
\qquad x^H A' x=|-i+i|^2=0.
$$

因此 **$A'$ 半正定，但不正定**。关键在于等号能不能在非零向量处成立。

> **顺序主子式判别法**　Hermite 矩阵正定当且仅当各阶顺序主子式均为正。这里 $A$ 的两个顺序主子式都是 $1$，而 $\det A'=0$，所以 $A'$ 不正定。一般地，判断半正定要检查所有主子式非负，或直接使用上面的配方。

#### 例　由正定 Hermite 矩阵定义内积

在 $\mathbb C^n$ 中，取 $x=[x_1,\ldots,x_n]^T$，$y=[y_1,\ldots,y_n]^T$。设 $A\in\mathbb C^{n\times n}$ 是正定 Hermite 矩阵，令

$$
(x,y)=y^H A x.
$$

由 $A=A^H$ 得到共轭对称性，由矩阵乘法得到可加性和齐次性，由 $A$ 正定得到 $(x,x)>0$ 对所有 $x\ne 0$ 成立。四条性质都满足，所以 $\mathbb C^n$ 在这个内积下是酉空间。

#### 例　连续函数空间上的积分内积

在闭区间 $[a,b]$ 上的实连续函数空间 $C[a,b]$ 中，定义

$$
(f,g)=\int_a^b f(x)g(x)\,\mathrm dx.
$$

它满足内积的四条公理，因此 $C[a,b]$ 构成一个实内积空间（若为复值连续函数，则第二项需取共轭 $\overline{g(x)}$）。

#### 度量矩阵（Gram 矩阵）

设 $\varepsilon_1,\ldots,\varepsilon_n$ 是内积空间 $V$ 的一组基。把第 $i$ 个基向量和第 $j$ 个基向量的内积放在第 $i$ 行、第 $j$ 列，得到 $n$ 阶矩阵

$$
G_\varepsilon=
\begin{bmatrix}
(\varepsilon_1,\varepsilon_1)&(\varepsilon_1,\varepsilon_2)&\cdots&(\varepsilon_1,\varepsilon_n)\\
(\varepsilon_2,\varepsilon_1)&(\varepsilon_2,\varepsilon_2)&\cdots&(\varepsilon_2,\varepsilon_n)\\
\vdots&\vdots&\ddots&\vdots\\
(\varepsilon_n,\varepsilon_1)&(\varepsilon_n,\varepsilon_2)&\cdots&(\varepsilon_n,\varepsilon_n)
\end{bmatrix}.
$$

称它为 $V$ 关于这组基的**度量矩阵**，也叫 **Gram 矩阵**，记作

$$
G_\varepsilon=G(\varepsilon_1,\ldots,\varepsilon_n)
=\big((\varepsilon_i,\varepsilon_j)\big)_{n\times n}.
$$

**用度量矩阵计算内积**　设 $x=[\varepsilon_1,\ldots,\varepsilon_n]\xi$，$y=[\varepsilon_1,\ldots,\varepsilon_n]\eta$，按上面定义 $G_{ij}=(\varepsilon_i,\varepsilon_j)$（对第一变元线性、第二变元共轭线性），展开得

$$
(x,y)=\sum_{i=1}^{n}\sum_{j=1}^{n}\xi_i\overline{\eta_j}(\varepsilon_i,\varepsilon_j)=\eta^H G_\varepsilon^T \xi.
$$

**性质**　设 $G_\varepsilon=G(\varepsilon_1,\ldots,\varepsilon_n)$ 和 $G_\xi=G(\xi_1,\ldots,\xi_n)$ 是同一个内积空间 $V$ 在两组基下的度量矩阵。

1. 两个度量矩阵都是正定 Hermite 矩阵（当且仅当该基为标准正交基时，度量矩阵为单位阵 $I$）。
2. 同一内积在不同基下的度量矩阵在实数域上合同，在复数域上共轭合同。

设 $[\xi_1,\ldots,\xi_n]=[\varepsilon_1,\ldots,\varepsilon_n]P$。由第一变量线性、第二变量共轭线性可得

$$
(G_\xi)_{ij}=\sum_{k,\ell}p_{ki}\overline{p_{\ell j}}(G_\varepsilon)_{k\ell},
\qquad G_\xi=P^T G_\varepsilon\overline P.
$$

这就是取 $C=\overline P$ 时的 $G_\xi=C^H G_\varepsilon C$。若把下标反过来，定义 $H_{ij}=(\varepsilon_j,\varepsilon_i)$，则 $H=G^T$，相应地有 $(x,y)=\eta^H H_\varepsilon\xi$ 和 $H_\xi=P^H H_\varepsilon P$。实数域上两种写法一致。

##### 度量矩阵有什么用

度量矩阵记录了基向量的长度和两两之间的内积。基固定后，这些值只需计算一次。

###### 例一　非正交基下怎样计算内积

在 $\mathbb R^2$ 中取标准正交基 $e_1=(1,0)^T,\ e_2=(0,1)^T$。两个向量的内积等于对应坐标乘积之和，

$$
(\boldsymbol{x}, \boldsymbol{y}) = \xi_1\eta_1 + \xi_2\eta_2 = \boldsymbol{\eta}^T \underbrace{\begin{bmatrix} 1 & 0 \\ 0 & 1 \end{bmatrix}}_{I} \boldsymbol{\xi}
$$

换成下面这组基后，第一个基向量长度为 $1$，第二个长度为 $\sqrt{2}$，而且两者不正交。

$$
\boldsymbol{\varepsilon}_1 = \begin{bmatrix} 1 \\ 0 \end{bmatrix}, \qquad \boldsymbol{\varepsilon}_2 = \begin{bmatrix} 1 \\ 1 \end{bmatrix}
$$

设 $x=\xi_1\varepsilon_1+\xi_2\varepsilon_2$，$y=\eta_1\varepsilon_1+\eta_2\varepsilon_2$。展开内积，得到

$$
\begin{aligned}
(x,y)&=\xi_1\eta_1+\xi_1\eta_2+\xi_2\eta_1+2\xi_2\eta_2\\
&=\boldsymbol{\eta}^T\begin{bmatrix}1&1\\1&2\end{bmatrix}\boldsymbol{\xi}.
\end{aligned}
$$

例如 $\varepsilon_1,\varepsilon_2$ 在自身这组基下的坐标分别为 $(1,0)^T,(0,1)^T$。直接把坐标相乘再相加会得到 $0$，但实际内积为 $1$。这个 $1$ 正是度量矩阵的非对角元。

###### 例二　用矩阵计算多项式的积分内积

在 $P_2(\mathbb R)$ 上定义 $(f,g)=\int_{-1}^{1}f(x)g(x)\,\mathrm dx$。取基 $1,x,x^2$，先把基函数两两相乘并积分，得到

$$
G = \begin{bmatrix}
(1,1) & (1,x) & (1,x^2) \\
(x,1) & (x,x) & (x,x^2) \\
(x^2,1) & (x^2,x) & (x^2,x^2)
\end{bmatrix}
= \begin{bmatrix}
2 & 0 & \dfrac{2}{3} \\[6pt]
0 & \dfrac{2}{3} & 0 \\[6pt]
\dfrac{2}{3} & 0 & \dfrac{2}{5}
\end{bmatrix}
$$

例如取 $f(x)=2+3x-x^2$，$g(x)=1+x$。它们的坐标分别为 $\xi=[2,3,-1]^T$ 和 $\eta=[1,1,0]^T$。直接计算得

$$
(f,g)=\eta^T G\xi=\frac{16}{3}.
$$

对这个空间里的任意两个多项式，都可以用同一个 $G$ 计算内积。

#### 向量的长度（模）及其性质

设 $V$ 是内积空间。向量 $x$ 的**长度（模）**为 $\|x\|=\sqrt{(x,x)}$。长度为 $1$ 的向量称为**单位向量**。

- 实数的绝对值和复数的模值都是向量长度的特例。
- 对任意 $x,y\in V$ 和 $k\in F$，长度满足以下性质。
  1. **正定性**　$\|x\| \ge 0$，当且仅当 $x = 0$ 时 $\|x\| = 0$。
  2. **齐次性**　$\|kx\| = |k|\,\|x\|$。
  3. **平行四边形法则**　$\|x + y\|^2 + \|x - y\|^2 = 2(\|x\|^2 + \|y\|^2)$。
  4. **三角不等式**　$\|x + y\| \le \|x\| + \|y\|$。

#### Cauchy–Schwarz 不等式及多种形式

在内积空间 $V$ 中，对任意 $x,y\in V$ 都有

$$
|(x,y)|\le\|x\|\,\|y\|.
$$

等号成立当且仅当 $x,y$ 线性相关。由此也有 $\operatorname{Re}(x,y)\le\|x\|\,\|y\|$。

在 $\mathbb R^n$ 的标准内积和 $C[a,b]$ 的实积分内积下，分别得到

$$
\begin{aligned}
\left|\sum_{i=1}^n x_i y_i\right|&\le \sqrt{\sum_{i=1}^n x_i^2}\,\sqrt{\sum_{i=1}^n y_i^2},\\
\left|\int_a^b f(x)g(x)\,\mathrm dx\right|&\le \sqrt{\int_a^b f^2(x)\,\mathrm dx}\,\sqrt{\int_a^b g^2(x)\,\mathrm dx}.
\end{aligned}
$$

#### 实内积空间中的夹角

对非零向量 $x,y$，由 Cauchy–Schwarz 不等式知 $\frac{(x,y)}{\|x\|\,\|y\|}\in[-1,1]$。定义两向量的夹角为

$$
\alpha=\arccos\frac{(x,y)}{\|x\|\,\|y\|}\in[0,\pi].
$$

##### 例　二阶 Gram 矩阵行列式的几何意义

设 $x_1,x_2$ 是 $\mathbb R^2$ 中的两个非零向量，夹角为 $\alpha$。将 Gram 矩阵的定义推广到任意向量组，得到

$$
G(\boldsymbol{x}_1, \boldsymbol{x}_2) = \begin{bmatrix}
(\boldsymbol{x}_1, \boldsymbol{x}_1) & (\boldsymbol{x}_2, \boldsymbol{x}_1) \\
(\boldsymbol{x}_1, \boldsymbol{x}_2) & (\boldsymbol{x}_2, \boldsymbol{x}_2)
\end{bmatrix}
$$

利用 $(x_1,x_2)=(x_2,x_1)=\|x_1\|\|x_2\|\cos\alpha$ 展开行列式，

$$
\begin{aligned}
|G(\boldsymbol{x}_1, \boldsymbol{x}_2)|
&= (\boldsymbol{x}_1,\boldsymbol{x}_1)(\boldsymbol{x}_2,\boldsymbol{x}_2) - (\boldsymbol{x}_1,\boldsymbol{x}_2)^2 \\
&= \|\boldsymbol{x}_1\|^2 \|\boldsymbol{x}_2\|^2 - \|\boldsymbol{x}_1\|^2 \|\boldsymbol{x}_2\|^2 \cos^2\alpha \\
&= \|\boldsymbol{x}_1\|^2 \|\boldsymbol{x}_2\|^2 (1 - \cos^2\alpha) \\
&= \|\boldsymbol{x}_1\|^2 \|\boldsymbol{x}_2\|^2 \sin^2\alpha \\
&= \bigl(\|\boldsymbol{x}_1\|\,\|\boldsymbol{x}_2\|\sin\alpha\bigr)^2 = S^2
\end{aligned}
$$

$S$ 是以 $x_1,x_2$ 为邻边的平行四边形面积。类似地，三个三维向量的 Gram 行列式等于它们张成的平行六面体体积的平方。
由面积公式还可以看出以下两点。

1. 因为 $S^2 \ge 0$，立得 $|(\boldsymbol{x}_1,\boldsymbol{x}_2)|^2 \le \|\boldsymbol{x}_1\|^2\|\boldsymbol{x}_2\|^2$（**Cauchy–Schwarz 不等式**）。
2. $|G(\boldsymbol{x}_1,\boldsymbol{x}_2)| > 0 \iff \sin\alpha \ne 0 \iff \boldsymbol{x}_1,\boldsymbol{x}_2$ **线性无关**（不共线，围出的面积不为 $0$）。反之 $|G|=0 \iff$ 线性相关。

#### 正交、正交向量组与标准正交向量组

**定义（正交和正交向量组）**　设 $V$ 是内积空间，对 $V$ 中任意向量 $x$ 和 $y$，若 $(x, y) = 0$，则称 $x$ 与 $y$ **正交（或垂直）**，记为 $x \perp y$。若一组**非零向量**两两正交，则称为**正交向量组**。单位向量构成的正交向量组称为**标准正交向量组**。

- 零向量与任何向量均正交，但这里约定正交向量组不含零向量。
- **勾股恒等式**　在实内积空间里，$x\perp y\iff\|x+y\|^2=\|x\|^2+\|y\|^2$。在复内积空间里，正交仍能推出这个等式，反向只能推出 $\operatorname{Re}(x,y)=0$。例如 $\mathbb C$ 中 $x=1,y=i$ 满足等式，但 $(x,y)=-i\ne 0$。

**正交向量组线性无关。** 设 $x_1,\ldots,x_s$ 是正交向量组，且

$$
k_1x_1+\cdots+k_sx_s=\theta.
$$

任取 $i$，在等式两边与 $x_i$ 作内积。向量等式就变成了标量等式，

$$
0=(\theta,x_i)=\sum_{j=1}^s k_j(x_j,x_i)=k_i\|x_i\|^2.
$$

每个 $x_i$ 都非零，故 $k_i=0$。这对所有 $i$ 成立，所以向量组线性无关。

#### 正交基、标准正交基与正交函数族

##### 正交基下的坐标与长度

| 名称       | 条件                         | 平面中的例子        |
| ---------- | ---------------------------- | ------------------- |
| 基         | 线性无关且张成全空间         | $(1,0)^T,\ (1,1)^T$ |
| 正交基     | 基向量两两正交               | $(2,0)^T,\ (0,3)^T$ |
| 标准正交基 | 正交基中的每个向量长度为 $1$ | $(1,0)^T,\ (0,1)^T$ |

若 $x=\sum_i c_i x_i$，其中 $x_1,\ldots,x_n$ 是一组正交基，对两边与 $x_i$ 作内积就能求出 $c_i$。将各基向量单位化，记为 $e_i$，则

$$
c_i=\frac{(x,x_i)}{(x_i,x_i)},\qquad
e_i=\frac{x_i}{\|x_i\|},\qquad (e_i,e_j)=\delta_{ij}.
$$

标准正交基的度量矩阵为单位阵，坐标和模长的计算进一步简化为

$$
x=\sum_{i=1}^n(x,e_i)e_i,\qquad
\|x\|^2=\sum_{i=1}^n |(x,e_i)|^2.
$$

这也是正交投影和 Gram–Schmidt 正交化的出发点。

##### 三角函数的正交性与傅里叶系数

**空间与内积**　在闭区间 $[-\pi,\pi]$ 的实连续函数空间 $C[-\pi,\pi]$（无限维空间）上，定义积分内积

$$
(f,g) = \int_{-\pi}^{\pi} f(x)g(x)\,\mathrm{d}x
$$

取三角函数族

$$
1,\quad \cos x,\quad \sin x,\quad \cos 2x,\quad \sin 2x,\quad \ldots,\quad \cos nx,\quad \sin nx,\quad \ldots
$$

**第一步，验证正交性。** 以下 $m,n$ 都是正整数。

1. 常数函数与正弦、余弦的内积均为零。

$$
(1,\cos nx)=\left[\frac{\sin nx}{n}\right]_{-\pi}^{\pi}=0,\qquad (1,\sin nx)=0.
$$

2. $\cos mx$ 与 $\sin nx$（$\forall m,n\ge 1$），$\cos mx$ 是偶函数、$\sin nx$ 是奇函数，乘积为**奇函数**，故

$$
(\cos mx,\sin nx)=\int_{-\pi}^{\pi}\cos mx\sin nx\,\mathrm{d}x=0
$$

3. 对于 $\cos mx$ 与 $\cos nx$（$m\ne n$），由积化和差公式得

$$
(\cos mx,\cos nx)=\frac{1}{2}\int_{-\pi}^{\pi}\bigl[\cos(m+n)x+\cos(m-n)x\bigr]\,\mathrm{d}x=0
$$

4. 对于 $\sin mx$ 与 $\sin nx$（$m\ne n$），同理有

$$
(\sin mx,\sin nx)=\frac{1}{2}\int_{-\pi}^{\pi}\bigl[\cos(m-n)x-\cos(m+n)x\bigr]\,\mathrm{d}x=0
$$

$\implies$ 任意两个不同函数内积都为 $0$，且每个函数非零，所以它们构成**正交函数族**（线性无关）。

**第二步，计算模长并单位化。**

$$
\begin{aligned}
\|1\|^2&=\int_{-\pi}^{\pi}1\,\mathrm dx=2\pi,\\
\|\cos nx\|^2&=\int_{-\pi}^{\pi}\frac{1+\cos(2nx)}{2}\,\mathrm dx=\pi,\\
\|\sin nx\|^2&=\int_{-\pi}^{\pi}\frac{1-\cos(2nx)}{2}\,\mathrm dx=\pi.
\end{aligned}
$$

各自除以模长后，即得标准正交函数族

$$
\frac{1}{\sqrt{2\pi}},\quad \frac{\cos x}{\sqrt{\pi}},\quad \frac{\sin x}{\sqrt{\pi}},\quad \frac{\cos 2x}{\sqrt{\pi}},\quad \frac{\sin 2x}{\sqrt{\pi}},\quad \ldots
$$

**第三步，求傅里叶系数。** 取前 $2N+1$ 个函数张成的子空间，将 $f$ 正交投影到这个子空间，得到

$$
S_N f(x)=\frac{a_0}{2}+\sum_{n=1}^N\bigl(a_n\cos nx+b_n\sin nx\bigr).
$$

由正交基的坐标公式，

$$
\begin{aligned}
\frac{a_0}{2}&=\frac{(f,1)}{(1,1)}=\frac{1}{2\pi}\int_{-\pi}^{\pi}f(x)\,\mathrm dx,\\
a_n&=\frac{1}{\pi}\int_{-\pi}^{\pi}f(x)\cos nx\,\mathrm dx,\\
b_n&=\frac{1}{\pi}\int_{-\pi}^{\pi}f(x)\sin nx\,\mathrm dx.
\end{aligned}
$$

> 这组函数在 $C[-\pi,\pi]$ 中两两正交，但有限线性组合只能得到三角多项式，无法表示所有连续函数。单位化后，它们在 $L^2[-\pi,\pi]$ 中构成标准正交基，相应的收敛是均方收敛。

#### Gram–Schmidt 正交化

每一步都从当前向量中减去它在前面各正交方向上的投影。剩余部分与前面所有向量正交，再除以自己的长度就得到单位向量。

设 $\boldsymbol{x}_1,\boldsymbol{x}_2,\dots,\boldsymbol{x}_n$ 是内积空间 $V$ 的一组基，按如下递推构造正交基 $\boldsymbol{y}_1,\dots,\boldsymbol{y}_n$ 和标准正交基 $\boldsymbol{z}_1,\dots,\boldsymbol{z}_n$

1. **正交化**

$$
\begin{aligned}
\boldsymbol{y}_1 &= \boldsymbol{x}_1, \\
\boldsymbol{y}_2 &= \boldsymbol{x}_2 - \frac{(\boldsymbol{x}_2,\boldsymbol{y}_1)}{(\boldsymbol{y}_1,\boldsymbol{y}_1)}\boldsymbol{y}_1, \\
&\ \ \vdots \\
\boldsymbol{y}_k &= \boldsymbol{x}_k - \sum_{i=1}^{k-1}\frac{(\boldsymbol{x}_k,\boldsymbol{y}_i)}{(\boldsymbol{y}_i,\boldsymbol{y}_i)}\boldsymbol{y}_i
= \boldsymbol{x}_k - \sum_{i=1}^{k-1}(\boldsymbol{x}_k,\boldsymbol{z}_i)\boldsymbol{z}_i.
\end{aligned}
$$

2. **单位化**

$$
\boldsymbol{z}_k = \frac{\boldsymbol{y}_k}{\|\boldsymbol{y}_k\|},\qquad k=1,2,\dots,n.
$$

> 投影用的是已经正交化的 $y_i$。在复标准内积下，分子是 $(x_k,y_i)=y_i^H x_k$。由于 $\|y_i\|$ 是正实数，把 $y_i$ 单位化后，投影也可以直接写成 $(x_k,z_i)z_i$。

**过渡矩阵形式**　将正交化公式反解，得到

$$
[\boldsymbol{x}_1,\dots,\boldsymbol{x}_n] = [\boldsymbol{z}_1,\dots,\boldsymbol{z}_n]A,
\qquad
A = \begin{bmatrix}
\|\boldsymbol{y}_1\| & (\boldsymbol{x}_2,\boldsymbol{z}_1) & \cdots & (\boldsymbol{x}_n,\boldsymbol{z}_1) \\
0 & \|\boldsymbol{y}_2\| & \cdots & (\boldsymbol{x}_n,\boldsymbol{z}_2) \\
\vdots & \vdots & \ddots & \vdots \\
0 & 0 & \cdots & \|\boldsymbol{y}_n\|
\end{bmatrix}.
$$

因为 $\boldsymbol{x}_k$ 只与前 $k$ 个 $\boldsymbol{z}_i$ 有关，且对角元 $\|\boldsymbol{y}_k\|>0$，所以过渡矩阵 $A$ 是主对角元全为正实数的上三角矩阵。

**例　积分内积下的正交化**

在实连续函数空间 $C[-1,1]$ 中取内积 $(f,g)=\int_{-1}^1 f(x)g(x)\,\mathrm dx$。对 $1,x,x^2$ 依次正交化和单位化。

- $y_1 = 1$，注意 $\|y_1\| = \sqrt{\int_{-1}^1 1\,\mathrm{d}x} = \sqrt{2}$，故 $z_1 = \dfrac{1}{\sqrt{2}}$。
- $(x,1)=\int_{-1}^1 x\,\mathrm{d}x=0$，故 $y_2 = x$，$\|y_2\|=\sqrt{\int_{-1}^1 x^2\,\mathrm{d}x}=\sqrt{\dfrac{2}{3}}$，$z_2 = \sqrt{\dfrac{3}{2}}x$。
- $(x^2,1)=\dfrac{2}{3}$，$(x^2,x)=0$，故 $y_3 = x^2 - \dfrac{2/3}{2}\cdot 1 = x^2 - \dfrac{1}{3}$，$\|y_3\|=\sqrt{\int_{-1}^1(x^2-\frac{1}{3})^2\,\mathrm{d}x}=\dfrac{2\sqrt{2}}{3\sqrt{5}}$，$z_3 = \dfrac{3\sqrt{5}}{2\sqrt{2}}\left(x^2-\dfrac{1}{3}\right)$。

### 1.5 正交补、投影与幂等矩阵

#### 子空间正交与正交补

本节设 $V$ 为有限维内积空间。

1. **向量正交于子空间**（$\boldsymbol{x}\perp W$），$\forall\boldsymbol{y}\in W$ 都有 $(\boldsymbol{x},\boldsymbol{y})=0$。
2. **子空间正交**（$W_1\perp W_2$），$\forall\boldsymbol{x}\in W_1,\ \forall\boldsymbol{y}\in W_2$ 都有 $(\boldsymbol{x},\boldsymbol{y})=0$。
   即使在 $\mathbb R^3$ 中，$xOy$ 平面和 $yOz$ 平面也不满足这个条件。它们共有 $y$ 轴上的非零向量，这些向量与自身的内积为正。
3. **正交直和**　若 $W_1\perp W_2$，则 $W_1+W_2 = W_1\oplus W_2$（称为**正交直和**，记作 $W_1\oplus^\perp W_2$）。
   - 证明时任取 $\boldsymbol{x}\in W_1\cap W_2$，由正交性得 $(\boldsymbol{x},\boldsymbol{x})=0\implies\boldsymbol{x}=\boldsymbol{\theta}$，故交为零子空间。
4. **正交补**　与 $W$ 中每个向量正交的向量构成

$$
W^\perp = \{\boldsymbol{x}\in V \mid \boldsymbol{x}\perp W\}.
$$

$W^\perp$ 必是 $V$ 的子空间，且给出正交直和分解 $V = W \oplus^\perp W^\perp$，维数满足 $\dim W + \dim W^\perp = \dim V$。

- **常用运算性质**　$(W_1+W_2)^\perp = W_1^\perp \cap W_2^\perp$，$(W_1\cap W_2)^\perp = W_1^\perp + W_2^\perp$。

#### 矩阵四个基本子空间的正交直和分解

对任意 $A\in\mathbb C^{m\times n}$，在标准内积下有

$$
R^\perp(A) = N(A^H),\qquad \mathbb{C}^m = R(A)\oplus^\perp N(A^H),
$$

$$
N^\perp(A) = R(A^H),\qquad \mathbb{C}^n = N(A)\oplus^\perp R(A^H).
$$

（实矩阵将 $A^H$ 换成 $A^T$。）

**证明**　以 $\mathbb C^n=N(A)\oplus^\perp R(A^H)$ 为例。

1. **证正交**　任取 $\boldsymbol{x}\in N(A)$（$A\boldsymbol{x}=\mathbf{0}$）与 $\boldsymbol{y}\in R(A^H)$（$\boldsymbol{y}=A^H\boldsymbol{c}$），计算标准内积

$$
(\boldsymbol{x},\boldsymbol{y}) = \boldsymbol{y}^H\boldsymbol{x} = (A^H\boldsymbol{c})^H\boldsymbol{x} = \boldsymbol{c}^H(A\boldsymbol{x}) = \boldsymbol{c}^H\mathbf{0} = 0 \implies N(A)\perp R(A^H).
$$

2. **由正交得直和**　$N(A)+R(A^H)=N(A)\oplus R(A^H)$。
3. **比较维数**　设 $\operatorname{rank}A=r$。上述直和是 $\mathbb C^n$ 的子空间，且

$$
\dim\bigl(N(A)\oplus R(A^H)\bigr) = \dim N(A)+\dim R(A^H) = (n-r)+r = n = \dim\mathbb{C}^n.
$$

故 $\mathbb{C}^n = N(A)\oplus^\perp R(A^H)$，且 $R(A^H) = N(A)^\perp$。$\square$

> 对长方阵，$N(A)$ 和 $R(A^H)$ 都在 $\mathbb C^n$ 中，而 $R(A)$ 和 $N(A^H)$ 都在 $\mathbb C^m$ 中。配对时要先看所在空间。

#### 一般投影与正交投影

- **一般投影**　若 $V=W_1\oplus W_2$，则每个 $x$ 唯一分解为 $x=y+z$，其中 $y\in W_1,\ z\in W_2$。称 $y$ 为 $x$ 沿 $W_2$ 到 $W_1$ 的投影。两个子空间无需正交。
- **正交投影**　由**正交直和分解** $V=W\oplus^\perp W^\perp$ 引出。设 $\boldsymbol{x}_1,\dots,\boldsymbol{x}_r$ 是 $W$ 的一组**正交基**，则

$$
\operatorname{Proj}_W\boldsymbol{y} = \sum_{i=1}^r \frac{(\boldsymbol{y},\boldsymbol{x}_i)}{(\boldsymbol{x}_i,\boldsymbol{x}_i)}\boldsymbol{x}_i
\qquad\text{（若为标准正交基，分母为 }1\text{）}.
$$

**例　求向量在平面上的正交投影。** 在 $\mathbb R^3$ 中，若 $W$ 是过原点的平面，就有 $\dim W^\perp=1$。求出平面的非零法向量 $n$，再从 $y$ 中减掉它沿 $n$ 的分量即可。

$$
\operatorname{Proj}_W y=y-\operatorname{Proj}_{W^\perp}y
=y-\frac{(y,n)}{(n,n)}n.
$$

#### 幂等矩阵与正交投影矩阵

设 $A\in\mathbb C^{n\times n}$，$\operatorname{rank}A=r$。若 $A^2=A$，就称 $A$ 为**幂等矩阵**。

- $A^H$、经典伴随矩阵 $\operatorname{adj}(A)$ 与 $I-A$ 也都幂等。
- $A$ 相似于 $\operatorname{diag}(I_r,O)$，特征值只能取 $0$ 或 $1$，且 $\operatorname{tr}A=r$。
- $Ax=x\iff x\in R(A)$。$Ax$ 是 $x$ 沿 $N(A)$ 向 $R(A)$ 的投影，$\mathbb C^n=R(A)\oplus N(A)$。

##### Hermite 幂等矩阵给出正交投影

设 $A^2=A=A^H$。从恒等式 $x=Ax+(I-A)x$ 出发，可以证明以下两个结论。

1. **证 $N(A)=R(I-A)$（双向包含）**
   - ($\supseteq$) 任取 $\boldsymbol{y}=(I-A)\boldsymbol{z}\in R(I-A)$，则 $A\boldsymbol{y}=(A-A^2)\boldsymbol{z}=\mathbf{0}\implies\boldsymbol{y}\in N(A)$。
   - ($\subseteq$) 任取 $\boldsymbol{x}\in N(A)$（$A\boldsymbol{x}=\mathbf{0}$），则 $\boldsymbol{x}=\boldsymbol{x}-A\boldsymbol{x}=(I-A)\boldsymbol{x}\in R(I-A)$。
2. **证 $R(A)^\perp=N(A)$**
   - 对任意 $\boldsymbol{x}\in\mathbb{C}^n$，写成 $\boldsymbol{x}=A\boldsymbol{x}+(I-A)\boldsymbol{x}$，故 $\mathbb{C}^n = R(A)+R(I-A)$。
   - 为验证正交性，任取 $A\boldsymbol{x}\in R(A)$ 与 $(I-A)\boldsymbol{y}\in R(I-A)$，

$$
\bigl((I-A)y,Ax\bigr)=x^H A^H(I-A)y=x^H(A-A^2)y=0.
$$

由此 $\mathbb C^n=R(A)\oplus^\perp R(I-A)$，所以 $R(A)^\perp=R(I-A)=N(A)$。

##### 由任意一组基构造正交投影矩阵

**问题**　设 $\boldsymbol{\alpha}_1,\dots,\boldsymbol{\alpha}_m\in\mathbb{C}^n$ 线性无关（$m\le n$），$V_m = \operatorname{span}\{\boldsymbol{\alpha}_1,\dots,\boldsymbol{\alpha}_m\}$，求向量 $\boldsymbol{b}\in\mathbb{C}^n$ 在 $V_m$ 上的正交投影。

这组向量未必正交。可以直接利用法方程得到投影，无需事先正交化。

1. 构造列满秩矩阵 $A = [\boldsymbol{\alpha}_1,\dots,\boldsymbol{\alpha}_m]\in\mathbb{C}^{n\times m}$。由列满秩知 $\operatorname{rank}(A^H A)=\operatorname{rank}(A)=m$，故 $A^H A\in\mathbb{C}^{m\times m}$ **可逆**。
2. 构造正交投影矩阵

$$
P = A(A^H A)^{-1}A^H \in \mathbb{C}^{n\times n}.
$$

3. 验证 $P$ 的三个性质。
   - **Hermite 性**　$P^H = A\bigl((A^H A)^H\bigr)^{-1}A^H = A(A^H A)^{-1}A^H = P$。
   - **幂等性**　$P^2 = A(A^H A)^{-1}\underbrace{(A^H A)(A^H A)^{-1}} _{I_m}A^H = P$。
   - **值空间 $R(P)=R(A)=V_m$**
     - $R(P)\subseteq R(A)$　任取 $\boldsymbol{y}=P\boldsymbol{z}=A\bigl[(A^H A)^{-1}A^H\boldsymbol{z}\bigr]\in R(A)$。
     - $R(A)\subseteq R(P)$　任取 $\boldsymbol{y}=A\boldsymbol{x}\in R(A)$，取 $\boldsymbol{z}=A\boldsymbol{x}$，有 $P\boldsymbol{z}=A(A^H A)^{-1}(A^H A)\boldsymbol{x}=A\boldsymbol{x}=\boldsymbol{y}\in R(P)$。
4. 所以 $\operatorname{Proj}_{V_m}\boldsymbol{b} = P\boldsymbol{b} = A(A^H A)^{-1}A^H\boldsymbol{b}$。

## 二、线性映射与矩阵

### 2.1 映射与多项式

- **映射类型**　单射（不同原像对应不同像）、满射（$R(f)=W$）、双射（既单又满 $\iff$ 可逆）。有限集到自身的双射称为**置换**。
- **复合顺序**　先作用 $f_1$ 再作用 $f_2$ 写作 $f_2\circ f_1$（从右往左作用）。
- **多项式带余除法**　$g(\lambda)=p(\lambda)h(\lambda)+q(\lambda)$，其中 $h\ne 0$，且 $q(\lambda)=0$ 或 $\deg q < \deg h$。
- **友矩阵（伴侣矩阵）**　对**首一多项式** $f(\lambda)=\lambda^n+a_{n-1}\lambda^{n-1}+\cdots+a_1\lambda+a_0$，定义两种互为转置的友矩阵

$$
A = \begin{bmatrix}
0 & 1 & 0 & \cdots & 0 \\
0 & 0 & 1 & \cdots & 0 \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
0 & 0 & 0 & \cdots & 1 \\
-a_0 & -a_1 & -a_2 & \cdots & -a_{n-1}
\end{bmatrix}
\quad\text{或}\quad
A^T = \begin{bmatrix}
0 & 0 & \cdots & 0 & -a_0 \\
1 & 0 & \cdots & 0 & -a_1 \\
0 & 1 & \cdots & 0 & -a_2 \\
\vdots & \vdots & \ddots & \vdots & \vdots \\
0 & 0 & \cdots & 1 & -a_{n-1}
\end{bmatrix}.
$$

（主对角线上方或下方紧邻斜线全为 $1$，末行或末列依次放 $-a_0,-a_1,\dots,-a_{n-1}$。）

### 2.2 线性映射、核空间与值空间

#### 线性映射与线性变换

设 $V,W$ 是同一数域 $F$ 上的线性空间。对任意 $x,y\in V$ 和 $\lambda\in F$，考察映射 $T:V\to W$ 的以下两条性质。

1. **可加性**　$T(\boldsymbol{x}+\boldsymbol{y})=T(\boldsymbol{x})+T(\boldsymbol{y})$（左边是 $V$ 的加法，右边是 $W$ 的加法）。
2. **齐次性**　$T(\lambda\boldsymbol{x})=\lambda T(\boldsymbol{x})$。

若两条都成立，就称 $T$ 为**线性映射**。特别当 $V=W$ 时称为**线性变换（线性算子）**。全体 $V\to W$ 线性映射构成**线性映射空间** $\mathcal{L}(V,W)$。

**几个例子**

- 平移 $T(x)=x+b$ 在 $b\ne 0$ 时不保持零向量，因而不满足线性条件。
- 微分 $D(p)=p'$ 可视为 $P_n\to P_n$ 的线性变换，也可视为 $P_n\to P_{n-1}$ 的线性映射。这里 $P_n=P_n(F)$，$n\ge 1$。
- 积分 $(Tf)(x)=\int_a^x f(t)\,\mathrm dt$ 是 $C[a,b]$ 上的线性变换。
- 转置 $T(A)=A^T$ 是 $\mathbb R^{m\times n}\to\mathbb R^{n\times m}$ 的线性映射。

#### 线性映射怎样影响线性相关性

| 命题                                         | 是否恒成立 | 原因 / 补充条件                                                                         |
| :------------------------------------------- | :--------: | :-------------------------------------------------------------------------------------- |
| 原向量组线性相关 $\implies$ 像向量组线性相关 |     是     | 将 $T$ 作用到原来的非平凡线性关系上                                                     |
| 像向量组线性无关 $\implies$ 原向量组线性无关 |     是     | 上一条的逆否命题                                                                        |
| 原向量组线性无关 $\implies$ 像向量组线性无关 |   不一定   | 对所有无关组都成立，等价于 $T$ 是单射。对给定的一组，只需它张成的空间与核的交为零子空间 |
| $V$ 的一组基映为 $W$ 的一组基                |   不一定   | 等价于 $T$ 是双射。若两个空间有限且等维，单射或满射任一条件就足够                       |

#### 核空间、值空间与秩–零化度定理

给定 $T\in\mathcal L(V,W)$，定义它的核与像。

- **核空间（零空间）**　$N(T)=\{\boldsymbol{x}\in V \mid T(\boldsymbol{x})=\boldsymbol{\theta}'\}\le V$，其维数 $\dim N(T)$ 称**零度（亏）**。
- **值空间（像空间）**　$R(T)=\{T(\boldsymbol{x})\mid \boldsymbol{x}\in V\}\le W$，其维数 $\dim R(T)$ 称**秩**。

**秩–零化度定理（亏加秩定理）**　在有限维空间中，核与像的维数之和等于定义域的维数。

$$
\dim N(T)+\dim R(T)=\dim V.
$$

**用基扩充法证明**

1. 设 $\dim V = n$，$\dim N(T) = m$，其中 $0\le m\le n$。取 $N(T)$ 的一组基 $\boldsymbol{\alpha}_1,\dots,\boldsymbol{\alpha}_m$，扩充为 $V$ 的一组基 $\boldsymbol{\alpha}_1,\dots,\boldsymbol{\alpha}_m,\boldsymbol{\alpha}_{m+1},\dots,\boldsymbol{\alpha}_n$。目标是证 $T(\boldsymbol{\alpha}_{m+1}),\dots,T(\boldsymbol{\alpha}_n)$ 是 $R(T)$ 的一组基。
2. **证张成 $R(T)$**　任取 $\boldsymbol{x}=\sum_{i=1}^n k_i\boldsymbol{\alpha}_i\in V$，作用 $T$ 得

$$
T(\boldsymbol{x}) = \sum_{i=1}^m k_i\underbrace{T(\boldsymbol{\alpha}_i)}_{\boldsymbol{\theta}'} + \sum_{i=m+1}^n k_i T(\boldsymbol{\alpha}_i) = \sum_{i=m+1}^n k_i T(\boldsymbol{\alpha}_i).
$$

故 $R(T)=\operatorname{span}\{T(\boldsymbol{\alpha}_{m+1}),\dots,T(\boldsymbol{\alpha}_n)\}$。
3. **证线性无关**　设 $\sum_{i=m+1}^n l_i T(\boldsymbol{\alpha}_i)=\boldsymbol{\theta}'$，由线性性合并为 $T\!\left(\sum_{i=m+1}^n l_i\boldsymbol{\alpha}_i\right)=\boldsymbol{\theta}'$，说明向量 $\sum_{i=m+1}^n l_i\boldsymbol{\alpha}_i\in N(T)$，故可由 $N(T)$ 的基线性表出

$$
\sum_{i=m+1}^n l_i\boldsymbol{\alpha}_i = \sum_{i=1}^m l_i\boldsymbol{\alpha}_i
\implies (-l_1)\boldsymbol{\alpha}_1+\cdots+(-l_m)\boldsymbol{\alpha}_m+l _ {m+1}\boldsymbol{\alpha}_{m+1}+\cdots+l_n\boldsymbol{\alpha}_n = \boldsymbol{\theta}.
$$

因为 $\boldsymbol{\alpha}_1,\dots,\boldsymbol{\alpha}_n$ 是 $V$ 的基（线性无关），故所有系数全为 $0$，特别地 $l _ {m+1}=\cdots=l_n=0$。
4. **收尾**　$T(\boldsymbol{\alpha}_{m+1}),\dots,T(\boldsymbol{\alpha}_n)$ 为 $R(T)$ 的基，$\dim R(T)=n-m$，从而 $\dim N(T)+\dim R(T)=n=\dim V$。$\square$

### 2.3 线性映射的矩阵表示、换基与同构

选定定义域 $V$ 和到达域 $W$ 的基以后，线性映射就可以用矩阵乘法表示。无论原来的向量是多项式、矩阵还是函数，矩阵作用的对象都是它们的坐标列。

#### 线性映射的矩阵

设 $V,W$ 的有序基分别为 $\varepsilon_1,\ldots,\varepsilon_n$ 和 $\eta_1,\ldots,\eta_m$。把每个 $T(\varepsilon_j)$ 在 $W$ 的基下的坐标**按列排列**，得到 $A\in F^{m\times n}$，满足

$$
[T(\varepsilon_1),\ldots,T(\varepsilon_n)]=[\eta_1,\ldots,\eta_m]A.
$$

- $A$ 的行数是 $\dim W$，列数是 $\dim V$。第 $j$ 列是 $T(\varepsilon_j)$ 在 $W$ 的基下的坐标。
- 当 $V=W$ 且取同一组基时，$A\in F^{n\times n}$ 为方阵。

**例　微分算子的矩阵**　取幂基 $1,x,x^2,\ldots,x^n$，有 $D(1)=0$，$D(x^k)=kx^{k-1}$。

- 若取 $T: P_n\to P_n$（线性变换），则是 **$(n+1)\times(n+1)$ 方阵**（末行全 $0$），

$$
A = \begin{bmatrix}
0 & 1 & 0 & \cdots & 0 \\
0 & 0 & 2 & \cdots & 0 \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
0 & 0 & 0 & \cdots & n \\
0 & 0 & 0 & \cdots & 0
\end{bmatrix}_{(n+1)\times(n+1)}.
$$

- 若改为 $T: P_n\to P_{n-1}$（线性映射，到达域基只有 $1,x,\dots,x^{n-1}$），则是 **$n\times(n+1)$ 长方阵**（删掉末行全零行）。

#### 坐标变换与换基公式

1. **像的坐标公式**　若 $\boldsymbol{x}=[\boldsymbol{\varepsilon}]\boldsymbol{\alpha}$，$T(\boldsymbol{x})=[\boldsymbol{\eta}]\boldsymbol{\beta}$，则

$$
\boldsymbol{\beta} = A\boldsymbol{\alpha}.
$$

2. **一般换基公式（相抵关系）**　设 $V$ 中 $[\boldsymbol{\varepsilon}']=[\boldsymbol{\varepsilon}]Q$，$W$ 中 $[\boldsymbol{\eta}']=[\boldsymbol{\eta}]P$，$T$ 在旧基下矩阵为 $A$、在新基下矩阵为 $B$，则

$$
B = P^{-1}AQ.
$$

这里 $Q$ 作用于定义域的坐标，$P$ 作用于到达域的坐标。若输入的新坐标为 $u$，先换回旧坐标得到 $Qu$，再应用映射得到 $AQu$，最后换成输出的新坐标 $P^{-1}AQu$。

3. **线性变换换基推论（相似关系）**　当 $V=W$，新旧基满足 $[\boldsymbol{\varepsilon}']=[\boldsymbol{\varepsilon}]P$ 时，

$$
B = P^{-1}AP.
$$

一般线性映射允许定义域和到达域分别换基，对应矩阵相抵。线性变换在输入和输出端使用同一组基，对应矩阵相似。

##### 使线性变换对角化的基

以 $T\colon \mathbb R^3\to\mathbb R^3$ 为例。先在标准基下把 $T(e_1),T(e_2),T(e_3)$ 按列排成矩阵 $A$。如果能找到三个线性无关的实特征向量 $p_1,p_2,p_3$，令 $P=[p_1,p_2,p_3]$，则

$$
AP=P\operatorname{diag}(\lambda_1,\lambda_2,\lambda_3).
$$

所以这三个向量就是所求的基。若找不到三个线性无关的实特征向量，则 $T$ 在实数域上不能对角化。

#### 同构与维数判据

- **同构映射**　既是**线性映射**又是**双射**（线性 + 单射 + 满射）。它双向保持线性相关性，把基映成基，且逆映射也是同构。
- **维数判据**　同数域上两个有限维线性空间**同构 $\iff$ 维数相等**。
- 固定基后，有以下推论。
  1. 任意 $n$ 维实（复）线性空间 $\cong\mathbb{R}^n$（$\mathbb{C}^n$）。
  2. $\mathcal{L}(V,W)\cong F^{m\times n}$，故 **$\dim\mathcal{L}(V,W)=mn$**。
  3. 固定基后 $T$ 与矩阵 $A$ 满足 $\dim N(T)=\dim N(A)$，$\dim R(T)=\dim R(A)=\operatorname{rank}(A)$，$\dim N(A)+\dim R(A)=n$。
     坐标映射把 $N(T)$ 中的抽象向量一一对应到 $N(A)$ 中的坐标列。两者同构，但一般不能直接视为同一集合。

### 2.4 特征值、特征向量与多项式降幂

#### 线性变换和表示矩阵的特征向量

- **定义**　对线性变换 $T\in\mathcal{L}(V)$，若存在 $\lambda_0\in F$ 和**非零向量** $\boldsymbol{\xi}\in V$ 使 $T\boldsymbol{\xi}=\lambda_0\boldsymbol{\xi}$，则 $\lambda_0$ 为特征值，$\boldsymbol{\xi}$ 为特征向量，它张成的一维子空间在 $T$ 下保持不变。
- **坐标与向量的对应关系**　设 $T$ 在基 $\boldsymbol{\varepsilon}_1,\dots,\boldsymbol{\varepsilon}_n$ 下的矩阵为 $A$。
  1. $T$ 与 $A$ 的**特征值完全相同**。
  2. $\boldsymbol{\alpha}$ 是矩阵 $A$ 的特征向量 $\iff$ **$\boldsymbol{\xi}=[\boldsymbol{\varepsilon}_1,\dots,\boldsymbol{\varepsilon}_n]\boldsymbol{\alpha}$** 是线性变换 $T$ 的特征向量。

#### 基础性质与重数对比

- **数域依赖**　实方阵在 $\mathbb{R}$ 上未必有特征值（如 $\begin{bmatrix}0&-1\\1&0\end{bmatrix}$ 特征值为 $\pm i$）。在复数域 $\mathbb{C}$ 上，任意 $n$ 阶方阵必有 $n$ 个特征值（计入重数）。
- **迹与行列式**　$\sum_{i=1}^n \lambda_i = \operatorname{tr}(A)$，$\prod_{i=1}^n \lambda_i = |A|$。
- **逆矩阵与经典伴随矩阵**　设 $A$ 可逆，$Ax=\lambda x$，$x\ne 0$。则 $A^{-1}x=\lambda^{-1}x$，$\operatorname{adj}(A)x=\det(A)\lambda^{-1}x$。这里的经典伴随矩阵与共轭转置 $A^H$ 是两个概念。
- **代数重数与几何重数**
  - **代数重数 $d_i$**　$\lambda_i$ 作为特征方程 $|\lambda I-A|=0$ 根的重数。
  - **几何重数 $\dim E(\lambda_i)$**　特征子空间 $E(\lambda_i)=N(\lambda_i I-A)$ 的维数 $= n - \operatorname{rank}(\lambda_i I-A)$。
  - 恒有 $1\le \dim E(\lambda_i)\le d_i$。当特征多项式在所取数域上分裂时，矩阵可对角化当且仅当每个特征值的几何重数等于代数重数。单根的几何重数一定是 $1$。

**例　相同特征多项式，不同几何重数**　下面三个矩阵的特征多项式都是 $(\lambda-1)^3$。

$$
J_1=\begin{bmatrix}1&0&0\\0&1&0\\0&0&1\end{bmatrix},\quad
J_2=\begin{bmatrix}1&1&0\\0&1&0\\0&0&1\end{bmatrix},\quad
J_3=\begin{bmatrix}1&1&0\\0&1&1\\0&0&1\end{bmatrix}.
$$

依次计算 $3-\operatorname{rank}(J_i-I)$，可知特征值 $1$ 的几何重数分别为 $3,2,1$。

#### 两个矩阵交换乘法次序后的特征多项式

设 $A\in\mathbb C^{m\times n},\ B\in\mathbb C^{n\times m}$，则

$$
\lambda^n|\lambda I_m - AB| = \lambda^m|\lambda I_n - BA|.
$$

所以 $AB$ 和 $BA$ 有相同的非零特征值，各自的代数重数也相同。零特征值的代数重数相差 $|m-n|$。

**证明**　构造两个相似的分块矩阵。下面等式左侧的第一个和第三个矩阵互逆。

$$
\begin{bmatrix}I_m & -A \\ O & I_n\end{bmatrix}
\begin{bmatrix}AB & O \\ B & O\end{bmatrix}
\begin{bmatrix}I_m & A \\ O & I_n\end{bmatrix}
= \begin{bmatrix}O & O \\ B & BA\end{bmatrix}.
$$

两分块矩阵相似，故特征多项式相等

$$
\begin{vmatrix}\lambda I_m - AB & O \\ -B & \lambda I_n\end{vmatrix}
= \begin{vmatrix}\lambda I_m & O \\ -B & \lambda I_n - BA\end{vmatrix}
\implies \lambda^n|\lambda I_m - AB| = \lambda^m|\lambda I_n - BA|. \quad\square
$$

#### 用多项式带余除法计算矩阵的高次幂

设 $A$ 的特征多项式为 $\varphi(\lambda)$。计算 $f(A)$ 时，如求 $A^{100}+2A^{50}$，可以先求余式。

1. 写带余除法 $f(\lambda) = \varphi(\lambda)q(\lambda) + r(\lambda)$，其中 $\deg r < \deg\varphi$（设 $r(\lambda)=c_{n-1}\lambda^{n-1}+\cdots+c_1\lambda+c_0$）。
2. 若 $\lambda_i$ 是 $\varphi$ 的 $k$ 重根，则 $f-r$ 可被 $(\lambda-\lambda_i)^k$ 整除。因此 $f^{(j)}(\lambda_i)=r^{(j)}(\lambda_i)$ 对 $j=0,\ldots,k-1$ 都成立。由这些条件解出 $r$ 的系数。
3. 由 Cayley–Hamilton 定理，$\varphi(A)=O$，故 $f(A)=r(A)$。也可把除式换成最小多项式 $m_A$，降低余式的次数上界。

### 2.5 酉变换、Givens 矩阵与 Householder 矩阵

#### 正交/酉变换与正交/酉矩阵

- 在欧氏空间或酉空间中，若线性变换满足 $(Tx,Ty)=(x,y)$，就分别称为**正交变换**或**酉变换**。实方阵满足 $A^T A=I$ 时称为正交矩阵，复方阵满足 $A^H A=I$ 时称为酉矩阵。
- 对有限维实或复内积空间上的线性变换 $T$，以下四条等价。
  1. $T$ 是正交（酉）变换。
  2. $T$ 保长，即 $\|T(\boldsymbol{x})\|=\|\boldsymbol{x}\|$。
  3. $T$ 把标准正交基映为标准正交基。
  4. $T$ 在任一标准正交基下的矩阵为正交（酉）矩阵。
     **保长为什么能推出保持内积？** 展开 $\|T(x+y)\|^2=\|x+y\|^2$ 可得 $\operatorname{Re}(Tx,Ty)=\operatorname{Re}(x,y)$。实内积空间中这已经足够。在复内积空间中，再把 $y$ 换成 $iy$。因为 $(x,iy)=-i(x,y)$，这次比较的正是虚部，所以内积相等。

另一方面，矩阵的列就是标准正交基向量的像在该基下的坐标。列向量标准正交等价于 $A^H A=I$，并且 $(Ax,Ay)=y^H A^H Ax=y^H x$。

**正交矩阵和酉矩阵的性质**

1. 正交阵 $|A|=\pm 1$，酉矩阵 $|\det A|=1$。
2. $A^{-1}=A^T$（或 $A^H$），仍正交/酉。乘积仍正交/酉。
3. **所有特征值的模长为 $1$**（$|\lambda|=1$）。
   实正交矩阵也可以有非实特征值。例如平面旋转矩阵的特征值为 $e^{\pm i\varphi}$。由 $Ax=\lambda x$ 得 $x^H x=x^H A^H A x=|\lambda|^2 x^H x$。这里要用 $x^H x$，因为非零复向量 $[1,i]^T$ 也可能满足 $x^T x=0$。

#### Givens 矩阵（初等旋转矩阵）

- **结构**　在 $n$ 阶单位阵的 $(i,i),(i,j),(j,i),(j,j)$ 四个交叉处分别填入 $\cos\varphi, \sin\varphi, -\sin\varphi, \cos\varphi$，记作 $T(i,j)$。它是实正交矩阵，左乘列向量 $\boldsymbol{x}$ 时**只改变第 $i,j$ 两个分量**

$$
y_i = \cos\varphi\,x_i + \sin\varphi\,x_j,\qquad y_j = -\sin\varphi\,x_i + \cos\varphi\,x_j.
$$

- **置零取角公式**（对实向量，当 $x_i^2+x_j^2\neq 0$），取

$$
\cos\varphi = \frac{x_i}{\sqrt{x_i^2+x_j^2}},\qquad \sin\varphi = \frac{x_j}{\sqrt{x_i^2+x_j^2}},
$$

即得 $y_i = \sqrt{x_i^2+x_j^2}$，$y_j = 0$。

- **将向量化为 $\|\boldsymbol{x}\|\boldsymbol{e}_1$**　依次用 $n-1$ 个 Givens 矩阵消去第 $2,\dots,n$ 分量，连乘矩阵**最先作用的放最右**

$$
T = T(1,n)\cdots T(1,3)T(1,2),\qquad T\boldsymbol{x} = \|\boldsymbol{x}\|\boldsymbol{e}_1.
$$

每次旋转都取上一步所得向量的分量。若两个待处理分量同时为零，该步取单位矩阵即可。

#### Householder 矩阵（初等反射矩阵）

- **定义**　设 $\boldsymbol{w}\in\mathbb{C}^n$ 为**单位向量**（$\|\boldsymbol{w}\|_2=1$），定义

$$
H(\boldsymbol{w}) = I - 2\boldsymbol{w}\boldsymbol{w}^H.
$$

> **几何直观**　$H(\boldsymbol{w})\boldsymbol{x}=\boldsymbol{x}-2(\boldsymbol{x},\boldsymbol{w})\boldsymbol{w}$ 就是把向量 $\boldsymbol{x}$ 关于垂直于 $\boldsymbol{w}$ 的超平面 $\operatorname{span}\{\boldsymbol{w}\}^\perp$ 做一次**镜像反射**。

- **性质**
  1. **既是 Hermite 矩阵又是酉矩阵，且自逆**　$H^H = H = H^{-1}$。
  2. **特征值与行列式**　特征值为 **$1$ 个 $-1$**（特征向量 $\boldsymbol{w}$）和 **$n-1$ 个 $+1$**（特征子空间为 $\operatorname{span}\{\boldsymbol{w}\}^\perp$），故 $|H(\boldsymbol{w})| = -1$。
  3. **构造反射变换的充要条件**　对 $\boldsymbol{x}\neq\boldsymbol{y}\in\mathbb{C}^n$，存在单位向量 $\boldsymbol{w}$ 使 $H(\boldsymbol{w})\boldsymbol{x}=\boldsymbol{y}$ 当且仅当

$$
\boldsymbol{x}^H\boldsymbol{x} = \boldsymbol{y}^H\boldsymbol{y}\quad\text{且}\quad \boldsymbol{x}^H\boldsymbol{y} = \boldsymbol{y}^H\boldsymbol{x}\ \text{（即内积为实数）}.
$$

此时可取 $w=e^{i\theta}(x-y)/\|x-y\|$，其中 $\theta\in\mathbb R$。实数情形取 $\theta=0$ 即可。令 $u=x-y$，利用两向量等长且内积为实数，有

$$
u^H u=2(x^H x-y^H x)=2u^H x.
$$

代入即得 $H(w)x=x-2u(u^H x)/(u^H u)=x-u=y$。

## 三、矩阵分解

同一个矩阵可以有多种分解。先看矩阵的形状，再看需要保留的是秩、内积还是特征结构。

| 分解        | 形式                    | 条件与唯一性                                         | 用途                     |
| ----------- | ----------------------- | ---------------------------------------------------- | ------------------------ |
| 满秩分解    | $A=BC$                  | 秩为 $r>0$，通常不唯一                               | 左右逆、矩阵方程         |
| QR 分解     | $A=QR$                  | 一般矩阵都可分解。列满秩且要求正对角元时，薄 QR 唯一 | 正交化                   |
| Schur 分解  | $U^H A U=T$             | 任意复方阵，$T$ 上三角                               | 特征值、正规性           |
| 对角化      | $P^{-1}AP=\Lambda$      | 存在一组特征向量基，基通常不唯一                     | 高次幂、矩阵函数         |
| 谱分解      | $A=\sum_j\lambda_j E_j$ | 可对角化，按互异特征值确定的谱投影唯一               | 幂的求和、函数求值       |
| Jordan 分解 | $P^{-1}AP=J$            | 任意复方阵，除块次序外标准形唯一                     | 最小多项式、广义特征向量 |

以下用 $\mathbb C_r^{m\times n}$ 表示秩为 $r$ 的 $m\times n$ 复矩阵全体。

### 3.1 相抵分解、左右逆与满秩分解

#### 相抵分解与 Sylvester 秩不等式

任意 $A\in\mathbb{C}_r^{m\times n}$ 存在可逆阵 $P\in\mathbb{C}^{m\times m}, Q\in\mathbb{C}^{n\times n}$ 使 $A = P\begin{bmatrix}I_r & O \\ O & O\end{bmatrix}Q$（不唯一）。

**Sylvester 秩不等式**　设 $A\in\mathbb{C}^{m\times n},\ B\in\mathbb{C}^{n\times p}$，则

$$
\operatorname{rank}(A) + \operatorname{rank}(B) - n \le \operatorname{rank}(AB) \le \min\bigl\{\operatorname{rank}(A),\,\operatorname{rank}(B)\bigr\}.
$$

- **证明核心**　令 $A = P\begin{bmatrix}I_r & O \\ O & O\end{bmatrix}Q$，将 $QB$ 分块为 $\begin{bmatrix}C \\ D\end{bmatrix}$（$C\in\mathbb{C}^{r\times p},\ D\in\mathbb{C}^{(n-r)\times p}$），则 $AB = P\begin{bmatrix}C \\ O_{(m-r)\times p}\end{bmatrix}$，故 $\operatorname{rank}(AB)=\operatorname{rank}(C)$。
  - 右端由下式得到，$\operatorname{rank}(C)\le r=\operatorname{rank}(A)$ 且 $\operatorname{rank}(C)\le\operatorname{rank}(QB)=\operatorname{rank}(B)$。
  - 左端由下式得到，$\operatorname{rank}(B)=\operatorname{rank}(QB)\le\operatorname{rank}(C)+\operatorname{rank}(D)\le\operatorname{rank}(AB)+(n-r)$，移项即得。$\square$

#### 核心秩等式与左逆、右逆

对任意复矩阵 $A\in\mathbb C^{m\times n}$，有

$$
\operatorname{rank}(A) = \operatorname{rank}(A^H A) = \operatorname{rank}(AA^H) = \operatorname{rank}(A^H).
$$

- **证法要点**　证 $N(A)=N(A^H A)$ 再用亏加秩定理。正向显然。反向若 $A^H A\boldsymbol{z}=\mathbf{0}$，左乘 $\boldsymbol{z}^H$ 得 $\boldsymbol{z}^H A^H A\boldsymbol{z}=(A\boldsymbol{z},A\boldsymbol{z})=0\implies A\boldsymbol{z}=\mathbf{0}$。

**左逆与右逆**　设 $A\in\mathbb C_r^{m\times n}$。

| 类型                 | 存在充要条件            | 一个构造              | 唯一性                                                 |
| :------------------- | :---------------------- | :-------------------- | :----------------------------------------------------- |
| **右逆**（$AB=I_m$） | $A$ **行满秩**（$r=m$） | $B = A^H(AA^H)^{-1}$  | 可逆方阵唯一。非方阵行满秩**存在但不唯一**。其他不存在 |
| **左逆**（$BA=I_n$） | $A$ **列满秩**（$r=n$） | $B = (A^H A)^{-1}A^H$ | 可逆方阵唯一。非方阵列满秩**存在但不唯一**。其他不存在 |

#### 满秩分解

设 $A\in\mathbb C^{m\times n}$，$\operatorname{rank}A=r>0$。把 $A$ 写成 $A=BC$，其中 $B\in\mathbb C^{m\times r}$ 列满秩、$C\in\mathbb C^{r\times n}$ 行满秩，这就叫作 $A$ 的满秩分解。$A$ 本身可以是长方阵，也可以不满秩。

**用行最简形构造满秩分解**

1. 只做初等行变换，将 $A$ 化为行最简阶梯形 $R$。行变换保持列之间的线性关系。
2. 记下 $R$ 中**主元所在的列号** $j_1,\dots,j_r$，把**原矩阵 $A$** 的这 $r$ 列原封不动抄下来组成 $B$，这些列构成 $R(A)$ 的一组基。
3. 去掉 $R$ 下方的全零行，留下前 $r$ 行就是 $C$。
4. 将 $B$ 与 $C$ 相乘，检验 $BC=A$。

- **过渡矩阵关系**　若 $A = B_1 C_1 = B_2 C_2$ 是两种满秩分解，则存在可逆方阵 $D\in\mathbb{C}^{r\times r}$ 使得 $B_1 = B_2 D,\ C_1 = D^{-1}C_2$。
- **核与像**　若 $A=BC$ 是满秩分解，则 **$N(A)=N(C)$** 且 **$R(A)=R(B)$**。
  - 证 $N(A)=N(C)$，$C\boldsymbol{x}=\mathbf{0}\Rightarrow BC\boldsymbol{x}=\mathbf{0}$ 显然。反之 $BC\boldsymbol{x}=\mathbf{0}$，因 $B$ 列满秩（列向量线性无关），故必有 $C\boldsymbol{x}=\mathbf{0}$。
  - 又因 $C$ 行满秩，$Cx$ 遍历 $\mathbb C^r$，所以 $BCx$ 遍历 $R(B)$，即 $R(A)=R(B)$。

##### 用满秩分解求矩阵方程的一个特解

设 $A\in\mathbb C_r^{m\times n}$，$r>0$，求 $AXA=A$ 的一个解。

1. 做满秩分解 $A = BC$（$B\in\mathbb{C}_r^{m\times r}$ 列满秩，$C\in\mathbb{C}_r^{r\times n}$ 行满秩），代入得 $B(CXB)C = BC$。
2. 观察到 $CXB$ 是 $r\times r$ 方阵，只需令 **$CXB = I_r$**。
3. 拼入 $C$ 的右逆与 $B$ 的左逆，利用 $C\bigl[C^H(CC^H)^{-1}\bigr] = I_r$ 与 $\bigl[(B^H B)^{-1}B^H\bigr]B = I_r$，直接拼接得特解

$$
X = C^H(CC^H)^{-1}(B^H B)^{-1}B^H.
$$

**用相抵分解构造零化矩阵**　若 $A=P\begin{bmatrix}I_r&O\\O&O\end{bmatrix}Q$，取任意 $D\in\mathbb C^{(n-r)\times(m-r)}$，则

$$
B=Q^{-1}\begin{bmatrix}O&O\\O&D\end{bmatrix}P^{-1}
\quad\Longrightarrow\quad AB=O,\quad BA=O.
$$

当 $m=n$ 时，可以取 $D=I_{n-r}$。

### 3.2 QR 分解

设 $A\in\mathbb C^{m\times n}$。完整 QR 分解写作 $A=QR$，其中 $Q$ 为 $m$ 阶酉矩阵，$R$ 为 $m\times n$ 上梯形矩阵，即 $i>j$ 时 $r_{ij}=0$。在实数域上，$Q$ 为正交矩阵。

#### 可逆方阵的存在性和唯一性

对可逆方阵 $A$ 的列做 Gram–Schmidt 标准正交化，按列排出 $Q$，第 1.4 节得到的上三角过渡矩阵就是 $R$，且对角元全为正实数。

若 $A=Q_1R_1=Q_2R_2$，则 $Q_2^H Q_1=R_2R_1^{-1}$。左侧是酉矩阵，右侧是对角元为正的上三角矩阵。两种性质同时成立时矩阵只能是 $I$，所以 $Q_1=Q_2$ 且 $R_1=R_2$。

去掉正对角元的约束后，分解就可能不唯一。例如 $I_2=I_2 I_2=\operatorname{diag}(-1,1)\operatorname{diag}(-1,1)$。

#### 薄 QR 与完整 QR

若 $A$ 列满秩，$n\le m$，对列向量做标准正交化，得到**薄 QR 分解** $A=Q_1 R_1$，其中 $Q_1\in\mathbb C^{m\times n}$，$Q_1^H Q_1=I_n$，$R_1$ 为 $n$ 阶上三角阵。要求 $R_1$ 对角元为正时，薄 QR 唯一。

再补上正交补的一组标准正交基 $Q_2$，即可得到**完整 QR 分解**，

$$
A=[Q_1\ Q_2]\begin{bmatrix}R_1\\O\end{bmatrix}.
$$

当 $m>n$ 时，$Q_2$ 的选择通常不唯一。

**例**　求 $B=\begin{bmatrix}3&0\\0&1\\4&0\end{bmatrix}$ 的 QR 分解。

- 先对两列做标准正交化，得到 $\boldsymbol{z}_1=\begin{bmatrix}3/5\\0\\4/5\end{bmatrix}$（$\|\boldsymbol{y}_1\|=5$），$\boldsymbol{z}_2=\begin{bmatrix}0\\1\\0\end{bmatrix}$（已与 $\boldsymbol{z}_1$ 正交且单位长），得 $R_1=\begin{bmatrix}5&0\\0&1\end{bmatrix}$。
- 再补第 3 列单位向量 $\boldsymbol{z}_3=\begin{bmatrix}-4/5\\0\\3/5\end{bmatrix}$（与 $\boldsymbol{z}_1,\boldsymbol{z}_2$ 正交），下方补 1 行零

$$
B = \begin{bmatrix}
3/5 & 0 & -4/5 \\
0 & 1 & 0 \\
4/5 & 0 & 3/5
\end{bmatrix}
\begin{bmatrix}
5 & 0 \\
0 & 1 \\
0 & 0
\end{bmatrix} = QR.
$$

**秩亏时的处理**　按原来的列顺序逐列正交化，残差为零时跳过该列。得到列空间的标准正交基后再补成酉矩阵 $Q$，取 $R=Q^H A$。由于前 $j$ 列最多产生 $j$ 个基向量，$R$ 仍为上梯形。若任意挑选或调换列的顺序，则要同时记录列置换。

### 3.3 Schur 分解、Cayley–Hamilton 定理与最小多项式

#### 复方阵的酉上三角化

对任意复方阵 $A\in\mathbb C^{n\times n}$，存在酉矩阵 $U$，使得

$$
U^H A U = \Lambda = \begin{bmatrix}\lambda_1 & & * \\ & \ddots & \\ 0 & & \lambda_n\end{bmatrix},
$$

其中上三角矩阵的主对角元为 $A$ 的全部特征值，按代数重数计。
若已知 $P^{-1}AP=T$ 为上三角矩阵，对可逆矩阵 $P$ 作 QR 分解 $P=UR$，则 $U^H A U=RTR^{-1}$ 仍是上三角矩阵。

实方阵可被实正交矩阵化成实上三角矩阵，当且仅当它的特征值全为实数。若存在非实共轭特征值，实 Schur 形允许在对角线上出现 $2\times2$ 块。

#### 矩阵多项式与 Cayley–Hamilton 定理

- **矩阵多项式**　$\varphi(A)=a_n A^n+\cdots+a_1 A+a_0 I$。
  若 $Ax=\lambda x$，则 $\varphi(A)x=\varphi(\lambda)x$。由 Schur 分解可知，$\varphi(A)$ 的全部特征值为 $\varphi(\lambda_1),\ldots,\varphi(\lambda_n)$。原来的特征向量仍然适用，但 $\varphi(A)$ 可能有更多特征向量。例如 $\varphi$ 为常数时，所有非零向量都是特征向量。
- **Cayley–Hamilton 定理**　$f_A(\lambda)=|\lambda I-A| \implies f_A(A)=O$（零矩阵，因此 $f_A(A)$ 的特征值全为 $0$）。
  - 可用带余除法降低求 $g(A)$ 时所需的幂次。
  - 若 $f_A(\lambda)=\sum_{j=0}^n a_j\lambda^j$，$a_n=1$ 且 $a_0\ne 0$，则 $A^{-1}=-\dfrac{1}{a_0}\sum_{j=1}^n a_j A^{j-1}$。

#### 最小多项式

> **直观理解**　把矩阵 $A$ 代进去能变成零矩阵的多项式叫“零化多项式”（有无穷多个，特征多项式 $f_A(\lambda)$ 只是其中一个）。在所有零化多项式里，**次数最低且最高次项系数为 $1$（首一）**的那个，就是唯一的**最小多项式 $m_A(\lambda)$**。

**最小多项式的性质**

1. $m_A$ **唯一**，且整除每个零化多项式 $g$，特别地 $m_A\mid f_A$。将 $g$ 除以 $m_A$ 得到的余式也使 $A$ 零化，由最小性可知余式为零。
2. $m_A(\lambda)$ 与特征多项式 $f_A(\lambda)$ 拥有**完全相同的互异根**（只是各根的重数可以更低，但每个互异根至少出现一次）。

**用零化条件求最小多项式**

1. 算特征多项式并分解为 $f_A(\lambda)=(\lambda-\lambda_1)^{d_1}\cdots(\lambda-\lambda_s)^{d_s}$。
2. 列出候选 $m_A(\lambda)$（每个因子至少 1 次、至多 $d_i$ 次），**按次数从低到高**代入 $A$ 验算是否为零矩阵 $O$。
3. 第一个使 $m(A)=O$ 的首一候选多项式就是 $m_A$。在第 3.6 节的 Jordan 标准形中，$(\lambda-\lambda_i)$ 的指数等于对应的最大 Jordan 块阶数。

### 3.4 对角化分解（单纯矩阵与正规矩阵）

#### 可对角化的等价条件

设复方阵 $A\in\mathbb C^{n\times n}$ 的互异特征值为 $\lambda_1,\ldots,\lambda_m$。以下五条等价。

1. $A$ 是**单纯矩阵**（即存在可逆 $P$ 使 $P^{-1}AP=\Lambda$ 为对角阵）。
2. $A$ 有 $n$ 个线性无关的特征向量。
3. 每个特征值的**代数重数 $=$ 几何重数**。
4. $\sum_{i=1}^m \dim E(\lambda_i) = n$。
5. **最小多项式 $m_A(\lambda)$ 无重根**（即 $m_A(\lambda)=(\lambda-\lambda_1)\cdots(\lambda-\lambda_m)$）。

在多项式矩阵的语言下，这也等价于 $\lambda I-A$ 的所有初等因子均为一次，或每个不变因子都无重根。

**无重根条件究竟用在哪个多项式上？**

- 特征多项式无重根是充分条件。它并非必要条件，例如 $n>1$ 时 $I_n$ 有重特征值，仍然可以对角化。
- **存在一个无重根的非零零化多项式**是充要条件。因为最小多项式整除每一个零化多项式，反过来，可对角化时最小多项式本身就满足要求。
- 即使可对角化，也能把最小多项式乘上重复因子，得到有重根的零化多项式。

例如幂等矩阵满足 $A^2=A$，多项式 $\lambda(\lambda-1)$ 无重根，所以幂等矩阵可对角化。另一个例子是秩一方阵 $A=uv^T$，有 $A^2=(\operatorname{tr}A)A$。当迹非零时它可对角化。若迹为零，则 $A^2=O$ 且 $A\ne O$，最小多项式为 $\lambda^2$，无法对角化。

#### 正规矩阵与酉相似对角化

- **定义**　满足 $A^H A = A A^H$ 的复方阵称**正规矩阵**。
- **谱定理**　$A$ 正规当且仅当存在酉矩阵 $U$ 使 $U^H A U$ 为对角阵，也等价于存在一组由特征向量构成的标准正交基。不同特征值对应的特征子空间彼此正交。在每个特征子空间内单独选取标准正交基即可。

| 正规矩阵的类型      | 定义              | 特征值性质                     | 对角化变换阵                                       |
| :------------------ | :---------------- | :----------------------------- | :------------------------------------------------- |
| **Hermite 矩阵**    | $A^H = A$         | **全为实数**                   | 酉矩阵 $U$（$U^H A U=\Lambda$）                    |
| **反 Hermite 矩阵** | $A^H = -A$        | **全为纯虚数或 $0$**           | 酉矩阵 $U$                                         |
| **实对称矩阵**      | $A^T = A$（实阵） | **全为实数**                   | **实正交阵 $Q$**（$Q^T A Q=\Lambda$）              |
| **酉矩阵**          | $A^H A=I$         | $\lvert\lambda_i\rvert=1$      | 酉矩阵 $U$                                         |
| **实正交矩阵**      | $A^T A=I$         | 模长均为 $1$，可能有非实特征值 | 在复数域上用酉矩阵。特征值全为实数时可用实正交矩阵 |

若 $A=P\Lambda P^{-1}$，则 $A^{100}=P\Lambda^{100}P^{-1}$。把相同特征值对应的项合并，就得到下面的谱分解。

### 3.5 谱分解

把 $P$ 的第 $k$ 列记为 $\alpha_k$，把 $P^{-1}$ 的第 $k$ 行记为 $\beta_k^H$，并记 $\Lambda$ 的对角元为 $\mu_k$。对每个互异特征值 $\lambda_j$，令

$$
E_j=\sum_{k:\,\mu_k=\lambda_j}\alpha_k\beta_k^H.
$$

由于 $\beta_k^H\alpha_\ell=\delta_{k\ell}$，每个 $E_j$ 都投影到对应的特征子空间，且不同投影相乘为零。于是

$$
A=\sum_{k=1}^n\mu_k\alpha_k\beta_k^H=\sum_{j=1}^m\lambda_j E_j.
$$

#### 谱投影的性质

设单纯矩阵 $A\in\mathbb{C}^{n\times n}$ 有 $m$ 个互异特征值 $\lambda_1,\dots,\lambda_m$，则谱分解 $A=\sum_{j=1}^m\lambda_j E_j$ 中的谱阵 $E_1,\dots,E_m$ 满足以下性质。

1. **幂等性**　$E_j^2 = E_j$。

2. **两两零化**　$E_i E_j=O$（$i\ne j$）。
3. **吸收特征值**　$E_i A = A E_i = \lambda_i E_i$。
4. **单位分解**　$\sum_{k=1}^m E_k = I$。
5. **唯一性**　谱阵集 $\{E_1,\dots,E_m\}$ 唯一（设另有一组 $\{G_j\}$，对比 $(E_i A)G_j = \lambda_i E_i G_j$ 与 $E_i(A G_j)=\lambda_j E_i G_j \implies i\neq j$ 时 $E_i G_j=O$，故 $E_i = E_i\sum G_j = E_i G_i = (\sum E_k)G_i = G_i$）。

$A$ 正规当且仅当**所有**谱投影都满足 $E_j^H=E_j$。此时它们都是正交投影。

#### 谱分解与多项式求值

对任意多项式 $f$ 与正整数 $k$，有

$$
f(A) = \sum_{j=1}^m f(\lambda_j)E_j, \qquad\text{特别地}\quad A^k = \sum_{j=1}^m \lambda_j^k E_j.
$$

**用拉格朗日插值计算谱投影**

先写最小多项式 $m_A(\lambda)=\prod_{l=1}^m(\lambda-\lambda_l)$，记去掉第 $i$ 个因子的乘积为 $f_i(\lambda)=\prod_{l\neq i}(\lambda-\lambda_l)$，则

$$
E_i = \frac{f_i(A)}{f_i(\lambda_i)} = \frac{\displaystyle\prod_{l\neq i}(A - \lambda_l I)}{\displaystyle\prod_{l\neq i}(\lambda_i - \lambda_l)}.
$$

这是因为 $f_i(\lambda_\ell)=0$ 对所有 $\ell\ne i$ 成立，所以 $f_i(A)=f_i(\lambda_i)E_i$。

**例　计算矩阵的高次幂与幂之和。** 设 $A=\begin{bmatrix}2&1\\2&3\end{bmatrix}$。

1. 特征多项式 $(\lambda-2)(\lambda-3)-2=(\lambda-1)(\lambda-4)$，两互异根 $\lambda_1=1,\ \lambda_2=4$（必单纯，$m_A(\lambda)=(\lambda-1)(\lambda-4)$）。
2. 代入插值公式，分别得到两个谱投影。

$$
E_1 = \frac{A-4I}{1-4} = -\frac{1}{3}\begin{bmatrix}-2&1\\2&-1\end{bmatrix} = \frac{1}{3}\begin{bmatrix}2&-1\\-2&1\end{bmatrix},\qquad
E_2 = \frac{A-I}{4-1} = \frac{1}{3}\begin{bmatrix}1&1\\2&2\end{bmatrix};
$$

检验可得 $E_1+E_2=I$ 且 $E_1+4E_2=A$。

3. 分别计算两个特征值对应的系数，

$$
A^{100}=E_1+4^{100}E_2,\qquad
\sum_{k=1}^{100} A^k=100E_1+\frac{4(4^{100}-1)}{3}E_2.
$$

### 3.6 Jordan 标准形与相似变换矩阵

当特征向量不足以构成一组基时，可以补充广义特征向量。任意复方阵都相似于由若干 Jordan 块构成的块对角矩阵。一个 $n_i$ 阶 Jordan 块具有以下形式。

$$
J_i(\lambda_i) = \begin{bmatrix}
\lambda_i & 1 & & \\
& \lambda_i & \ddots & \\
& & \ddots & 1 \\
& & & \lambda_i
\end{bmatrix}_{n_i\times n_i}.
$$

每个块的特征子空间为一维，最小多项式为 $(\lambda-\lambda_i)^{n_i}$。要确定各个块的阶数，可以研究特征矩阵 $\lambda I-A$ 的多项式因子。

#### 多项式矩阵

1. **定义**　矩阵的每个元素都属于多项式环 $\mathbb C[\lambda]$，这里 $\lambda$ 是未定元。
2. **秩**　不恒为零的子式的最高阶数就是秩。代入某个具体数值后，秩可能下降。对 $n$ 阶方阵 $A$，$\det(\lambda I-A)$ 是首一的 $n$ 次多项式，所以特征矩阵的秩为 $n$。
3. **可逆性**　在多项式环上，方阵可逆当且仅当行列式为非零常数。因此 $n\ge 1$ 时，$\lambda I-A$ 在多项式环上满秩却不可逆。
4. **初等变换**　允许交换两行，用非零常数乘一行，或将一行的多项式倍加到另一行。列变换同理。

#### 行列式因子、不变因子与初等因子

设多项式矩阵 $A(\lambda)$ 的秩为 $r$。

1. **$k$ 阶行列式因子 $D_k(\lambda)$**　全部 $k$ 阶子式的**首一最大公因式**（$1\le k\le r$）。
   求最大公因式时可忽略零子式。例如 $\gcd(\lambda,0,0,\lambda)=\lambda$。
2. **Smith 标准形与不变因子**　用初等行列变换将矩阵化成对角形式，非零对角元 $d_1,\ldots,d_r$ 均为首一多项式，且 $d_1\mid d_2\mid\cdots\mid d_r$。满足这些条件的标准形唯一，非零对角元称为不变因子。它们与行列式因子的关系为

$$
D_0=1,\qquad d_k=\frac{D_k}{D_{k-1}},\qquad D_k=d_1d_2\cdots d_k.
$$

3. **初等因子（组）**　把每个不变因子 $d_i(\lambda)$ 在 $\mathbb{C}$ 上分解成一次因式的幂次乘积，提取**所有指数 $>0$ 的因子 $(\lambda-\lambda_j)^{e_{ij}}$**。
   相同的初等因子要保留重数。例如 $d_1=1,\ d_2=\lambda,\ d_3=\lambda(\lambda+1)$ 的初等因子为 $\lambda,\lambda,\lambda+1$。

**从对角块求 Smith 标准形**

- 先用初等变换把多项式矩阵化成块对角形式，分别求各块的初等因子。
- 各对角块的初等因子全部合在一起（不去重）就是整个矩阵的初等因子组。
- 从最后一个不变因子 $d_r$ 开始，取各个根当前最高次幂的初等因子相乘，每个根只取一个。移除这些因子后按同样方式确定 $d_{r-1}$，一直到 $d_1$，空位补 $1$。

#### 相抵、相似、Jordan 标准形与 Frobenius 定理

- **多项式矩阵相抵**　两个同型多项式矩阵相抵，当且仅当它们的秩相同且各阶行列式因子相同。也可以比较全部不变因子，或比较秩和初等因子组。
- **复方阵相似**　$A\sim B \iff (\lambda I-A)\cong(\lambda I-B) \iff \lambda I-A$ 与 $\lambda I-B$ 有相同初等因子（数字阵特征矩阵恒满秩 $n$，自动同秩）。
- **拼装 Jordan 标准形 $J$**　每个初等因子 $(\lambda-\lambda_i)^{n_i}$ 一一对应一个 $n_i$ 阶 Jordan 块 $J_i(\lambda_i)$，沿主对角线摆成对角块矩阵 $J=\operatorname{diag}(J_1,\dots,J_s)$（块的排列顺序任意）。
- **Frobenius 定理**　矩阵 $A$ 的最小多项式等于 $\lambda I-A$ 的**最后一个不变因子 $d_n(\lambda)$**（即所有初等因子的最小公倍式，每个特征值的指数取对应的最大 Jordan 块阶数）。

#### 怎样构造 Jordan 基

若某个块的阶数至少为 $2$，链首向量 $v$ 必须满足 $(A-\lambda I)v=0$，还要使 $(A-\lambda I)w=v$ 有解。换句话说，$v$ 要同时属于 $N(A-\lambda I)$ 和 $R(A-\lambda I)$。

**例**　求 $A=\begin{bmatrix}-1&-2&6\\-1&0&3\\-1&-1&4\end{bmatrix}$ 的 Jordan 标准形 $J$ 及可逆阵 $P$。

1. **求 Smith 标准形与 $J$**　对 $\lambda I-A$ 做初等变换得 Smith 标准形 $\operatorname{diag}\bigl(1,\ \lambda-1,\ (\lambda-1)^2\bigr)$，初等因子为 $\lambda-1$ 和 $(\lambda-1)^2$，故

$$
J = \begin{bmatrix}1&0&0\\0&1&1\\0&0&1\end{bmatrix}.
$$

最后一个不变因子给出 $m_A(\lambda)=(\lambda-1)^2$。

2. **按 $AP = PJ$ 写出列向量耦合方程组**　设 $P=[\boldsymbol{p}_1,\boldsymbol{p}_2,\boldsymbol{p}_3]$，逐列展开 $AP=PJ$ 得

$$
\begin{cases}
(A - I)\boldsymbol{p}_1 = \mathbf{0}, \\
(A - I)\boldsymbol{p}_2 = \mathbf{0}, \\
(A - I)\boldsymbol{p}_3 = \boldsymbol{p}_2 .
\end{cases}
$$

3. **确定长度为 2 的链首向量。** 先求特征子空间。
   - 计算 $A-I=\begin{bmatrix}-2&-2&6\\-1&-1&3\\-1&-1&3\end{bmatrix}$，解 $(A-I)\boldsymbol{x}=\mathbf{0}$ 得两个线性无关特征向量

$$
\boldsymbol{\xi}_1 = \begin{bmatrix}3\\0\\1\end{bmatrix},\qquad \boldsymbol{\xi}_2 = \begin{bmatrix}0\\3\\1\end{bmatrix}.
$$

由相容条件，要在特征子空间内寻找属于 $R(A-I)$ 的非零向量，设

$$
\boldsymbol{p}_2 = k_1\boldsymbol{\xi}_1 + k_2\boldsymbol{\xi}_2 = \begin{bmatrix}3k_1\\3k_2\\k_1+k_2\end{bmatrix}.
$$

$A-I$ 的每一列都是 $[2,1,1]^T$ 的倍数。取 $k_1=2/3,\ k_2=1/3$，得到 $p_2=[2,1,1]^T$。
4. **回代求 $\boldsymbol{p}_3$，补选无关的 $\boldsymbol{p}_1$**

- 解 $(A-I)\boldsymbol{p}_3 = [2,1,1]^T$，可取特解 $\boldsymbol{p}_3 = [-1,0,0]^T$。
- 再从基础解系里挑一个与 $\boldsymbol{p}_2$ 线性无关的特征向量作 $\boldsymbol{p}_1$，取 $\boldsymbol{p}_1 = [3,0,1]^T$。
- 将这三列按顺序拼起来，得到

$$
P=\begin{bmatrix}3&2&-1\\0&1&0\\1&1&0\end{bmatrix},
\qquad \det P=1,\qquad AP=PJ.
$$

因此 $P$ 可逆，且 $P^{-1}AP=J$。

**三阶块的情形**　记 $N=A-\lambda_0 I$。可以从链尾开始，取 $N^3p_3=0$ 且 $N^2p_3\ne 0$ 的向量 $p_3$，依次令 $p_2=Np_3$、$p_1=Np_2$。这样便得到 $Np_1=0,\ Np_2=p_1,\ Np_3=p_2$。若有多个块，还要确保各条链合起来线性无关。

## 四、范数、级数与矩阵函数

### 4.1 向量范数

- **三公理**　正定性（$\|\boldsymbol{x}\|\ge 0$，等号 $\iff\boldsymbol{x}=\boldsymbol{\theta}$）、齐次性（$\|k\boldsymbol{x}\|=|k|\|\boldsymbol{x}\|$）、三角不等式（$\|\boldsymbol{x}+\boldsymbol{y}\|\le\|\boldsymbol{x}\|+\|\boldsymbol{y}\|$）。内积诱导的范数一定是向量范数（还额外满足平行四边形法则）。
- **常用 $p$-范数**　对 $\boldsymbol{x}=[x_1,\dots,x_n]^T\in\mathbb{C}^n$，

$$
\begin{aligned}
\|x\|_1&=\sum_{i=1}^n|x_i|,&
\|x\|_2&=\left(\sum_{i=1}^n|x_i|^2\right)^{1/2},\\
\|x\|_\infty&=\max_i|x_i|,&
\|x\|_p&=\left(\sum_{i=1}^n|x_i|^p\right)^{1/p}\quad(1\le p<\infty).
\end{aligned}
$$

当 $n\ge 2$ 且 $0<p<1$ 时，取前两个标准基向量就有 $\|e_1+e_2\|_p=2^{1/p}>2$，三角不等式不成立。

在任意基下对坐标取 $2$-范数都能定义一个范数。它与给定内积诱导的长度对所有向量都相等，当且仅当该基为标准正交基。

#### Hölder 不等式与 Minkowski 不等式

1. **Hölder 不等式**（乘积型，$p,q>1$ 且 $\frac{1}{p}+\frac{1}{q}=1$），

$$
\sum_{i=1}^n |x_i y_i| \le \left(\sum_{i=1}^n |x_i|^p\right)^{\frac{1}{p}}\left(\sum_{i=1}^n |y_i|^q\right)^{\frac{1}{q}}.
$$

2. **Minkowski 不等式**（求和型，$p\ge 1$，即 $p$-范数三角不等式），

$$
\left(\sum_{i=1}^n |x_i+y_i|^p\right)^{\frac{1}{p}} \le \left(\sum_{i=1}^n |x_i|^p\right)^{\frac{1}{p}} + \left(\sum_{i=1}^n |y_i|^p\right)^{\frac{1}{p}}.
$$

- **有限维范数等价定理**　在有限维空间中，对任意两个范数，存在 $k_1,k_2>0$ 使 $k_1\|x\|_\beta\le\|x\|_\alpha\le k_2\|x\|_\beta$ 对所有 $x$ 成立。因此在一个范数下收敛的序列在另一个范数下也收敛到同一极限。
  - 常用关系为 $\|x\|_\infty\le\|x\|_2\le\|x\|_1\le\sqrt n\|x\|_2\le n\|x\|_\infty$。在 $\mathbb R^2$ 中，三种范数的闭单位球依次满足包含关系，$1$-范数的菱形包含于欧氏圆盘，欧氏圆盘又包含于 $\infty$-范数的正方形。

### 4.2 矩阵范数与相容范数

#### 逐元素范数与次可乘性

- 将矩阵的元素排成向量后取范数，所得函数满足正定性、齐次性和三角不等式。
- 本文将额外满足下列**次可乘性**的范数称为矩阵范数，乘积的维数需相容。

$$
\|AB\| \le \|A\|\|B\|.
$$

> 最大元素模 $\|A\|_{v\infty}=\max_{i,j}|a_{ij}|$ 一般不满足次可乘性。
> 例如取 $A=B=\begin{bmatrix}1&1\\1&1\end{bmatrix}$，则 $\|A\|_{v\infty}=\|B\|_{v\infty}=1$，但 $AB=\begin{bmatrix}2&2\\2&2\end{bmatrix}$，$\|AB\|_{v\infty}=2>1\times 1$。
> 对 $n$ 阶方阵，改用 $n\max_{i,j}|a_{ij}|$ 就能满足次可乘性。

#### 四种常用矩阵范数

| 名称           | 计算公式                                                                                  | 诱导它的向量范数   | 单位阵的范数 |
| -------------- | ----------------------------------------------------------------------------------------- | ------------------ | ------------ |
| 列和范数       | $\lVert A\rVert_1=\max_j\sum_i\lvert a_{ij}\rvert$                                        | $1$-范数           | $1$          |
| 行和范数       | $\lVert A\rVert_\infty=\max_i\sum_j\lvert a_{ij}\rvert$                                   | $\infty$-范数      | $1$          |
| 谱范数         | $\lVert A\rVert_2=\sqrt{\lambda_{\max}(A^H A)}=\sigma_{\max}(A)$                          | $2$-范数           | $1$          |
| Frobenius 范数 | $\lVert A\rVert_F=\sqrt{\sum_{i,j}\lvert a_{ij}\rvert^2}=\sqrt{\operatorname{tr}(A^H A)}$ | $n>1$ 时非诱导范数 | $\sqrt n$    |

列和范数与行和范数满足 $\|A\|_1=\|A^T\|_\infty$。谱范数和 Frobenius 范数在左右乘酉矩阵时保持不变。

1. **与向量长度的关系**　将列向量看成单列矩阵，有 $\|Ax\|_2=\|Ax\|_F\le\|A\|_F\|x\|_F=\|A\|_F\|x\|_2$。
2. **Schur 不等式**　设 $A$ 是方阵，$U^H A U=T$ 是 Schur 分解。由 Frobenius 范数的酉不变性，$\|A\|_F^2=\sum_i|\lambda_i|^2+\sum_{i<j}|t_{ij}|^2\ge\sum_i|\lambda_i|^2$。等号成立当且仅当 $A$ 正规。
3. **常用夹逼**　$\|A\|_2 \le \|A\|_F$。$\|A\|_2 \le \sqrt{\|A\|_1\|A\|_\infty}$。

#### 相容范数、诱导范数与逆矩阵估计

对 $n$ 阶方阵，若 $\|Ax\|_v\le\|A\|_m\|x\|_v$ 对一切 $A,x$ 成立，就称矩阵范数与向量范数相容。

- 给定矩阵范数 $\|\cdot\|_m$，固定非零向量 $\alpha\in\mathbb C^n$，令 $\|x\|_v=\|x\alpha^T\|_m$。由次可乘性，这给出与之相容的向量范数。
- 给定向量范数 $\|\cdot\|_v$，定义它诱导的算子范数

$$
\|A\|=\max_{\|x\|_v=1}\|Ax\|_v
=\max_{x\ne 0}\frac{\|Ax\|_v}{\|x\|_v}.
$$

由定义，诱导范数恒满足 $\|I\|=1$。

**逆矩阵估计**　若对某一个矩阵范数有 $\|A\|<1$，则 $I-A$ 可逆，且

$$
\|(I-A)^{-1}\| \le \frac{\|I\|}{1-\|A\|}.
$$

**证明**　若 $I-A$ 奇异，存在 $x\ne0$ 使 $Ax=x$。取相容向量范数，则 $\|x\|_v=\|Ax\|_v\le\|A\|\|x\|_v$，与 $\|A\|<1$ 矛盾。

由 $(I-A)^{-1}=I+(I-A)^{-1}A$ 得

$$
\|(I-A)^{-1}\|\le\|I\|+\|(I-A)^{-1}\|\|A\|.
$$

移项即得结论。分子保留 $\|I\|$，只有在已知 $\|I\|=1$ 时才可简化。

### 4.3 谱半径与盖尔圆盘定理

#### 谱半径及其与矩阵范数的关系

- **定义**　$\rho(A) = \max_{1\le i\le n}|\lambda_i|$（$A$ 的最大特征值模）。
  - **反例**　当 $n\ge 2$ 时，谱半径不满足矩阵范数的公理。取 $A=\begin{bmatrix}0&1\\0&0\end{bmatrix}\neq O$，但 $\rho(A)=0$（破坏正定性）。再取 $B=\begin{bmatrix}0&0\\1&0\end{bmatrix}$，$\rho(A+B)=1>0$ 且 $\rho(AB)=1>0$（同时破坏三角不等式与乘法相容性）。
- **谱半径的上界**　对任意矩阵范数，$\rho(A)\le\|A\|$。事实上，若 $Ax=\lambda x$ 且 $x\ne0$，取相容向量范数即得 $|\lambda|\|x\|_v=\|Ax\|_v\le\|A\|\|x\|_v$。
  - **特例**　若 $A$ 是**正规矩阵**，则 $\rho(A) = \|A\|_2$。
- **逼近谱半径**　任给 $\varepsilon>0$，存在矩阵范数使得 $\|A\|_M\le\rho(A)+\varepsilon$。

为构造这个范数，取 $P^{-1}AP=J$ 为 Jordan 标准形，令

$$
D=\operatorname{diag}(1,\varepsilon,\ldots,\varepsilon^{n-1}),\quad
S=PD,\quad \|X\|_M=\|S^{-1}XS\|_1.
$$

在 $D^{-1}JD$ 中，每个 Jordan 块超对角线上的 $1$ 都变成了 $\varepsilon$。所以每列元素的模之和不超过 $\rho(A)+\varepsilon$。

#### 盖尔圆盘定理

对 $A=(a_{ij})\in\mathbb{C}^{n\times n}$，第 $i$ 个**行盖尔圆盘**以对角元 $a_{ii}$ 为圆心、同行非对角元模之和 $\delta_i=\sum_{j\neq i}|a_{ij}|$ 为半径

$$
G_i = \left\{z\in\mathbb{C} \;\middle|\; |z - a_{ii}| \le \sum_{j\neq i}|a_{ij}|\right\}\qquad (i=1,\dots,n).
$$

将 $A^T$ 的行圆盘记为 $G'_1,\ldots,G'_n$。它们就是 $A$ 的**列圆盘**，圆心不变，半径改为同列非对角元的模之和。

1. **定位**　所有特征值都落在两个并集的交集中，即 $\lambda\in\left(\bigcup_iG_i\right)\cap\left(\bigcup_iG'_i\right)$。
2. **定理 2（计数）**　若 $k$ 个盖尔圆盘的并集构成一个连通区域 $D$，且与其余 $n-k$ 个圆盘**完全不相交**，则 $D$ 内**恰有 $k$ 个特征值**（按代数重数计）。特别地，**孤立圆盘内有且仅有 1 个特征值**。
   盖尔圆盘是闭圆盘，相切也算相交。两个圆盘分离的条件是圆心距严格大于半径之和。
3. **推论**
   - 严格行对角占优使 $0$ 不属于行圆盘并集，严格列对角占优使 $0$ 不属于列圆盘并集。任一条件都能保证 $A$ 非奇异。
   - $n$ 个圆盘两两不相交 $\implies A$ 有 $n$ 个互异特征值 $\implies A$ 是**单纯矩阵**。
   - **实方阵**的孤立圆盘内必含**唯一实特征值**（因为非实根必成对共轭出现。同理，含奇数个圆盘的独立连通域里至少有 1 个实特征值）。

#### 用对角相似变换分离相交圆盘

取正对角矩阵 $D=\operatorname{diag}(d_1,\ldots,d_n)$，令 $B=DAD^{-1}$。此时 $b_{ij}=a_{ij}d_i/d_j$，所以特征值与圆心保持不变，行圆盘的半径变为

$$
r_i(B)=\sum_{j\ne i}|a_{ij}|\frac{d_i}{d_j}.
$$

若只有 $d_k$ 从 $1$ 增大，第 $k$ 个半径变为原来的 $d_k$ 倍。其余各行只有第 $k$ 列的贡献缩小，若该项原本为零，半径不变。减小 $d_k$ 则变化方向相反。

**例**　下面矩阵的三个行圆盘以 $9,i,3$ 为圆心，半径均为 $2$。后两个圆盘的圆心距为 $\sqrt{10}<4$，因而相交。

$$
A=\begin{bmatrix}9&1&1\\1&i&1\\1&1&3\end{bmatrix},
\qquad D=\operatorname{diag}(2,1,1).
$$

第一个圆盘离另两个较远。选取上面的 $D$，可以让第一个圆盘扩大，同时缩小后两个圆盘。

$$
B=DAD^{-1}=\begin{bmatrix}9&2&2\\1/2&i&1\\1/2&1&3\end{bmatrix}.
$$

新半径分别为 $4,3/2,3/2$。三对圆心距满足

$$
|3-i|=\sqrt{10}>3,\quad |9-3|=6>5.5,\quad |9-i|=\sqrt{82}>5.5.
$$

所以三个圆盘两两分离，各含一个特征值。$A$ 有三个互异特征值，因而可对角化。

### 4.4 矩阵序列、矩阵级数与 Neumann 级数

#### 矩阵序列与收敛矩阵

- **等价性**　$\lim_{k\to\infty}A_k = A_0 \iff$ 每个元素 $(A_k)_{ij}\to(A_0)_{ij} \iff$ 对任一矩阵范数 $\|A_k-A_0\|\to 0$。
  - 有界性不能保证收敛。例如 $A_k=(-1)^k I$ 有界却不收敛。
- **矩阵幂趋于零的充要条件**

$$
\lim_{k\to\infty} A^k = O \iff \rho(A) < 1.
$$

事实上，下面三个条件等价。

$$
A^k\to O\quad\iff\quad\rho(A)<1
\quad\iff\quad\text{存在矩阵范数使 }\|A\|<1.
$$

若 $A^k\to O$，将其作用于特征向量可知每个特征值都满足 $|\lambda|<1$。反过来，若 $\rho(A)<1$，可取 $0<\varepsilon<1-\rho(A)$，用上节构造的范数得到 $\|A\|\le\rho(A)+\varepsilon<1$。再由 $\|A^k\|\le\|A\|^k$ 得 $A^k\to O$。

这里说的是存在某个范数。对事先指定的范数，$\|A\|<1$ 只是充分条件。例如

$$
A=\begin{bmatrix}0&2\\0&0\end{bmatrix}
$$

满足 $A^2=O$，但行和范数为 $2$。若特征值含有实参数，如 $\lambda=4c$，则要检验 $|4c|<1$，即 $-1/4<c<1/4$。

#### 矩阵级数与幂级数的收敛边界

一般矩阵级数记作 $\sum_{k=1}^\infty A_k$。若 $\sum_k\|A_k\|$ 收敛，则称原级数绝对收敛。范数和发散时，原级数仍可能条件收敛。

矩阵幂级数记作 $\sum_{m=0}^\infty c_m A^m$，约定 $A^0=I$，对零矩阵也采用这一约定。设相应标量幂级数 $\sum_{m=0}^\infty c_m z^m$ 的收敛半径为 $r$，则有以下三种情形。

1. $\rho(A) < r \implies \sum c_m A^m$ **绝对收敛**。
2. $\rho(A) > r \implies \sum c_m A^m$ **发散**。
3. 当 $\rho(A)=r$ 时，仅凭谱半径无法判断，可用 Jordan 块计算通项并逐元分析。

**例　边界上一个发散的矩阵级数**

设 $A=\begin{bmatrix}-1&1\\0&-1\end{bmatrix}$，判断 $\sum_{k=1}^\infty A^k/k$ 的敛散性。标量级数 $\sum z^k/k$ 的收敛半径为 $1$，恰好等于 $\rho(A)$。由于 $(A+I)^2=O$，由二项式展开可得

$$
A^k = \begin{bmatrix}(-1)^k & k(-1)^{k-1} \\ 0 & (-1)^k\end{bmatrix}
\implies
\frac{1}{k}A^k = \begin{bmatrix}\dfrac{(-1)^k}{k} & (-1)^{k-1} \\[6pt] 0 & \dfrac{(-1)^k}{k}\end{bmatrix}.
$$

右上角的元素 $(-1)^{k-1}$ 不趋于 $0$，所以矩阵级数发散。

#### Neumann 级数

$$
\sum_{m=0}^\infty A^m \text{ 收敛} \iff \rho(A) < 1,\qquad\text{且此时}\quad \sum_{m=0}^\infty A^m = (I-A)^{-1}.
$$

**证明**

1. **必要性**　级数收敛时，通项 $A^m\to O$，所以 $\rho(A)<1$。
2. **充分性**　若 $\rho(A)<1$，则 $I-A$ 可逆，且 $A^k\to O$。记部分和 $S_k=\sum_{m=0}^k A^m$，相邻项相消可得

$$
S_k(I-A) = (I+A+\cdots+A^k)(I-A) = I - A^{k+1}.
$$

两边右乘 $(I-A)^{-1}$ 并令 $k\to\infty$

$$
S_k = (I-A)^{-1} - A^{k+1}(I-A)^{-1} \xrightarrow{k\to\infty} (I-A)^{-1}. \quad\square
$$

只要 $I-A$ 可逆，就有 $(I-A)^{-1}A=(I-A)^{-1}-I=A(I-A)^{-1}$。这个交换关系本身不要求 $\rho(A)<1$。

### 4.5 矩阵函数与常微分方程组

#### 常用展开式与恒等式

指数、正弦和余弦的幂级数对所有方阵都收敛。

$$
\begin{aligned}
e^A&=\sum_{m=0}^\infty\frac{A^m}{m!},\\
\sin A&=\sum_{m=0}^\infty\frac{(-1)^m A^{2m+1}}{(2m+1)!},\\
\cos A&=\sum_{m=0}^\infty\frac{(-1)^m A^{2m}}{(2m)!}.
\end{aligned}
$$

当 $\rho(A)<1$ 时，还有

$$
(I-A)^{-1} = \sum_{m=0}^\infty A^m,\qquad
\ln(I+A) = \sum_{m=0}^\infty \frac{(-1)^m A^{m+1}}{m+1}\quad (\rho(A)<1).
$$

由欧拉公式可得

$$
e^{iA} = \cos A + i\sin A,\qquad
\cos A = \frac{1}{2}(e^{iA}+e^{-iA}),\qquad
\sin A = \frac{1}{2i}(e^{iA}-e^{-iA}).
$$

**几个常用结论**

1. 若 $AB=BA$，则 $e^A e^B=e^B e^A=e^{A+B}$。无交换条件时，等式一般不成立。
2. $e^A$ 总可逆，且 $(e^A)^{-1}=e^{-A}$，$\det(e^A)=e^{\operatorname{tr}A}\ne0$。
3. $\sin^2 A + \cos^2 A = I$。
4. **谱映射**　若 $f$ 在 $A$ 的谱附近解析，则 $f(A)$ 的特征值为 $f(\lambda_1),\dots,f(\lambda_n)$，其中 $\lambda_1,\dots,\lambda_n$ 按代数重数列出。

#### 计算矩阵函数的五种方法

| 方法           | 适用情况                                 | 计算要点                                                           |
| -------------- | ---------------------------------------- | ------------------------------------------------------------------ |
| 零化多项式降幂 | 已知 $A^2=A$、$A^2=-I$ 或 $A^3=O$ 等关系 | 在幂级数中降幂并合并同类项                                         |
| 相似对角化     | 已知 $A=P\Lambda P^{-1}$                 | $f(A)=P\operatorname{diag}(f(\lambda_1),\dots,f(\lambda_n))P^{-1}$ |
| 谱分解         | 可对角化且已知互异特征值                 | 由插值公式求谱投影，再算 $\sum_i f(\lambda_i)E_i$                  |
| Jordan 块求值  | 已知 Jordan 分解                         | 对各块分别求值，再变换回原来的基                                   |
| 谱上插值       | 已知最小多项式                           | 由函数值与导数值确定低次多项式                                     |

##### 用 Jordan 块计算含参数的矩阵函数

若 $P^{-1}AP=\operatorname{diag}(J_1,\ldots,J_s)$，其中 $J_i=\lambda_i I+N_i$，$N_i^{n_i}=O$，则

$$
f(tA)=P\operatorname{diag}\bigl(f(tJ_1),\ldots,f(tJ_s)\bigr)P^{-1}.
$$

对在相应谱点附近解析的 $f$，Taylor 展开中高阶项因幂零性消失，得到

$$
f(tJ_i)=\sum_{j=0}^{n_i-1}\frac{t^j}{j!} f^{(j)}(t\lambda_i)N_i^j.
$$

注意 $tJ_i=t\lambda_i I+tN_i$，整个块都乘以 $t$。这正是各条超对角线上出现 $t^j$ 的原因。写成矩阵就是

$$
f(tJ_i)=\begin{bmatrix}
f(\lambda_i t) & t f'(\lambda_i t) & \dfrac{t^2}{2!}f''(\lambda_i t) & \cdots & \dfrac{t^{n_i-1}}{(n_i-1)!}f^{(n_i-1)}(\lambda_i t) \\
& f(\lambda_i t) & t f'(\lambda_i t) & \cdots & \vdots \\
& & \ddots & \ddots & \dfrac{t^2}{2!}f''(\lambda_i t) \\
& & & f(\lambda_i t) & t f'(\lambda_i t) \\
& & & & f(\lambda_i t)
\end{bmatrix}.
$$

例如，取 $A=\begin{bmatrix}2&1\\0&2\end{bmatrix}$，则 $\cos(tA)=\begin{bmatrix}\cos 2t&-t\sin 2t\\0&\cos 2t\end{bmatrix}$。令 $t=1$ 即得无参数情形。

##### 谱上一致性与待定系数法

设最小多项式 $m_A(\lambda)=\prod_{i=1}^s(\lambda-\lambda_i)^{n_i}$，其中 $\lambda_i$ 互异，$n_i$ 是相应的最大 Jordan 块阶数，$\ell=\sum_i n_i$。

给定 $f$ 在各谱点的函数值及直到 $n_i-1$ 阶的导数值，存在唯一的次数**小于 $\ell$** 的插值多项式 $p$ 满足

$$
p^{(j)}(\lambda_i)=f^{(j)}(\lambda_i),
\qquad 0\le j<n_i,\quad 1\le i\le s.
$$

由 Jordan 块的求值公式，$f(A)=p(A)$。两个满足条件的多项式之差能被 $m_A$ 整除，而次数小于 $\ell$，故差只能是零多项式。

##### 例　由矩阵指数求解常微分方程组

设 $A=\begin{bmatrix}2&0&0\\1&1&1\\1&-1&3\end{bmatrix}$，求 $e^{At}$ 及 $\boldsymbol{x}'(t)=A\boldsymbol{x}(t)$ 满足 $\boldsymbol{x}(0)=[1,1,1]^T$ 的解。

1. **求最小多项式**　特征多项式为 $(\lambda-2)^3$。因为 $A-2I\ne O$ 而 $(A-2I)^2=O$，所以 $m_A(\lambda)=(\lambda-2)^2$。
2. **确定插值多项式**　把 $t$ 当常数，对 $\lambda$ 求导。
   取 $f(\lambda)=e^{\lambda t}$，$p(\lambda)=a(t)\lambda + b(t)$。因 $\lambda=2$ 为 2 重根，列 0 阶与 1 阶导数方程

$$
\begin{cases}
p(2) = f(2) \implies 2a + b = e^{2t}, \\
p'(2) = f'(2) \implies a = t e^{2t}
\end{cases}
\implies
\begin{cases}
a = t e^{2t}, \\
b = e^{2t} - 2t e^{2t}.
\end{cases}
$$

3. **代回 $e^{At} = p(A) = aA + bI$ 并合并成单个矩阵**

$$
e^{At} = t e^{2t} A + (1-2t)e^{2t} I = e^{2t}\begin{bmatrix}
1 & 0 & 0 \\
t & 1-t & t \\
t & -t & 1+t
\end{bmatrix}.
$$

令 $t=0$ 得 $e^{0A}=I_3$，与定义一致。

4. **解一阶线性常系数齐次微分方程组 $\boldsymbol{x}'(t)=A\boldsymbol{x}(t)$**
   - **基础解系**　因为 $e^{At}$ 恒可逆，它的 $n$ 个**列向量**就是解空间的一组基础解系。通解为 $\boldsymbol{x}(t)=e^{At}\boldsymbol{k}$。
   - 将初值 $\boldsymbol{x}(0)=[1,1,1]^T$ 代入，得到

$$
\boldsymbol{x}(t)=e^{At}\boldsymbol{x}(0)=e^{2t}
\begin{bmatrix}1\\1+t\\1+t\end{bmatrix}.
$$

**矩阵求导**　乘积求导时要保留因子的次序，即 $(A(t)B(t))'=A'(t)B(t)+A(t)B'(t)$。对常矩阵 $A$，有

$$
\begin{aligned}
\frac{\mathrm d}{\mathrm dt}e^{tA}&=Ae^{tA}=e^{tA}A,\\
\frac{\mathrm d}{\mathrm dt}\cos(tA)&=-A\sin(tA),\\
\frac{\mathrm d}{\mathrm dt}\sin(tA)&=A\cos(tA).
\end{aligned}
$$
