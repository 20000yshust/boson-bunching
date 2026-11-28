#set document(title: "双端口异常光子聚束的有限尺度律", author: "Niles Yang", description: "PRA 稿件的中文证明与有理数核验")
#let ink = rgb("#20323a")
#let teal = rgb("#195e62")
#let muted = rgb("#546872")
#set page(paper: "a4", margin: (x: 22mm, top: 20mm, bottom: 19mm),
  header-ascent: 5mm, header: context if counter(page).get().first()>1 {
    set text(size: 8.5pt, fill: muted)
    [双端口异常光子聚束的有限尺度律 #h(1fr) PRA 稿件的中文核验]
    line(length: 100%, stroke: .45pt + rgb("#b8c9c8"))
  }, footer: context align(center, text(size: 9pt, fill: muted, counter(page).display("1"))))
#set text(font: ("Libertinus Serif", "Noto Sans SC"), lang: "zh", size: 12pt, fill: ink)
#set par(justify: true, leading: .85em, spacing: .92em)
#set heading(numbering: "1.1")
#show heading: set text(font: "Noto Sans SC", weight: 650, fill: ink)
#show heading.where(level: 1): set text(size: 17pt)
#show heading.where(level: 2): set text(size: 12.6pt, fill: teal)
#show heading: set block(above: .9em, below: .55em)
#show link: set text(fill: teal)
#show math.equation.where(block: true): set block(above: .62em, below: .62em)
#let per=math.op("per")
#let tr=math.op("Tr")
#let diag=math.op("diag")
#let E=$𝔼$
#let eq(n, body)={set math.equation(numbering: (..args)=>text(size: 9pt,fill: muted)[(#n)]); body}
#let panel(body)=block(width:100%,breakable:false,inset:(x:11pt,y:8pt),fill:rgb("#eef5f4"),stroke:(left:1.5pt+teal),body)
#let refline(n, body)=block(above: 3pt, below: 3pt)[#grid(columns:(19pt,1fr), [［#n］], body)]

#align(center)[
  #text(font:"Noto Sans SC",size:23pt,weight:680)[双端口异常光子聚束的有限尺度律]

  #text(size:12pt,fill:muted)[临界点的逆线性衰减、有限光子数阈值及其证明]

  #text(size:12pt)[Niles Yang]

  #text(size:9pt,fill:muted)[PRA Regular Article 的中文核验稿　·　2026 年 11 月 27 日]
]
#panel[
  给每个光子附加权重为 $epsilon$ 的专属正交标签。与同一网络中完全相同的无标签光子比较，最优聚束比的量级为 $[(1-epsilon)e/2]^n slash (n+1)$。其中 $1/(n+1)$ 决定临界点本身的行为，也决定有限 $n$ 的可容忍权重与极限相差多少。上界允许共享内部维数随 $n$ 任意增长，下界只需两个共享偏振能级。
]

= 双端口事件及其概率比

无损干涉仪的 $n$ 个不同输入各有一个光子。固定两个输出端口，所有光子都落入这两个端口记为一次成功，对两端口内的分配及全部内部态求和。$v_i in CC^2$ 为第 $i$ 个输入列在端口中的单位投影方向，$ell_i>0$ 为投影长度。共享空间中的制备态为单位向量 $psi_i$。增加标签后的内部态是
$ phi_i=sqrt(a) psi_i ⊕ sqrt(epsilon) f_i, quad a=1-epsilon. $
所有单位标签 $f_i$ 与共享空间正交，并先假定彼此正交。$epsilon$ 表示平方振幅。记 $P_epsilon$ 为此制备的成功概率，$P_0$ 为只使用 $psi_i$ 的概率，$P_"id"$ 为所有光子都处在同一无标签内部态时的概率。三种制备使用同一光学网络。

记空间与共享态的 Gram 矩阵为 $A_(i j)=⟨v_i,v_j⟩$、$S_(i j)=⟨psi_i,psi_j⟩$，并令 $G=A⊙S$。积和式定义为 $per C=sum_sigma product_i C_(i,sigma(i))$。投影到指定输出后的产生算符乘积的范数平方等于联合 Gram 矩阵的积和式，每个置换对应一次完整配对。每种概率均含 $product_i ell_i^2$，故
#eq(1)[$ frac(P_epsilon,P_"id")=frac(per(a G+epsilon I),per A). $]
任取单位列组成矩阵 $V$，选 $c>0$ 使 $c^2 A ≼ I$。在 $c V$ 下接 $(I-c^2 A)^(1/2)$，正交归一的列可补全为酉矩阵，因而式（1）中的空间方向都可以实现。

令 $g=e/2$，$cal(R)_(n) (epsilon)$ 为式（1）在所有网络和独立制备的共享纯态上的上确界。给定任意 $epsilon_*<1$，存在与 $n$ 和网络无关的正常数 $c_0,C_*$，使得对 $0<=epsilon<=epsilon_*$
#eq(2)[$ c_0 frac((a g)^n,n+1) <= cal(R)_(n) (epsilon) <= C_* frac((a g)^n,n+1). $]
我们独立推导了固定共享维数 $d>=2$ 的无标签双端口底数 $e/2$。11 月 26 日公开的文献［2］推论 6.1 已给出该底数和多端口推广。下一节保留我们的原推导。式（2）把指数精度推进到了上下相差常数倍的精度。

== 独立混合光源为何有相同的最优值

设输入 $i$ 的单光子密度矩阵支持在共享空间和它自己的 $f_i$ 上，标签布居固定为 $epsilon_i$。网络保持各 $f_i$ 的全局占据数，探测事件也与该占据数对易。只有输入 $i$ 能占据 $f_i$，故把该输入在共享与标签之间的相干项置零不会改变事件概率。剩下的块是 $a_i rho_i ⊕ epsilon_i |f_i⟩⟨f_i|$，其中 $a_i=1-epsilon_i$。把每个共享态 $rho_i$ 分解为纯态，独立输入的事件概率就是相应纯态实验概率的加权平均，每项都可由上述纯态模型实现。基准概率仅由网络决定，故即使允许独立混合输入，最优比值对每个 $n$ 都完全相同。这里用到了标签彼此正交及制备独立。

#pagebreak()
= 无标签 $e/2$ 的独立推导

设单位向量 $x_i in CC^D$ 的 Gram 矩阵为 $C$，$q(x)=max_(norm(u)=1)product_i |⟨u,x_i⟩|^2$。对简单张量求对称投影 $Pi$，所得模方是 $frac(per C,n!)$，因为 $Pi$ 是对所有置换的平均。向任意形式为 $u^(⊗ n)$ 的单位向量再投影可得下界。反之，均匀平均 $|u^(⊗ n)⟩⟨u^(⊗ n)|$ 得到 $Pi/B_(n,D)$，其中 $B_(n,D)=binom(n+D-1,D-1)$ 是对称空间维数。这一平均在对称空间上与所有酉变换对易，取迹确定归一化。于是
#eq(3)[$ q(x)<=frac(per C,n!)=B_(n,D) integral product_i |⟨u,x_i⟩|^2 dif mu(u)<=B_(n,D)q(x). $]

== 对所有网络给出上界

令 $q=q(v)$，$M=max_(X ≽ 0,tr X=1)product_i v_i^dagger X v_i$。对任意单位联合模式 $z in CC^2⊗CC^d$，其空间约化态记为 $X_z$，则 $|⟨z,v_i⊗psi_i⟩|^2<=v_i^dagger X_z v_i$。由（3），$P_0/P_"id"<=B_(n,2d) M/q$。要控制混合态乘积与纯态乘积之比，取实现 $M$ 的 $X$，记 $b_i=v_i^dagger X v_i$。选 $X=I/2$ 已给出正乘积，故极大点的全部 $b_i$ 严格为正。

对 Haar 均匀的二维复单位向量 $u$，$s=u^dagger X u$，$y=sqrt(X)u/sqrt(s)$。任一固定单位向量与 $u$ 的重叠模方在 $[0,1]$ 上均匀，平均对数为 $-1$。对 $sqrt(X)v_i$ 用这一事实，并用 $E log s<=log(E s)=-log 2$，有
#eq(4)[$ E log |⟨y,v_i⟩|^2=log b_i-1-E log s>=log b_i-log g. $]
各项求和，某个 $y$ 的乘积至少等于该对数平均的指数，故 $M/q<=g^n$。$d$ 固定时 $B_(n,2d)$ 的 $n$ 次方根趋于 1。这也是 Yuan 与 Parrilo 的乘积舍入在二维上的推导。［3］

== 对每个光子数都给出达界序列

取 $h=floor(sqrt(n))$，在 $s=(k+1/2)/h$、$theta=2pi l/h$ 的各组合上各用一次 $v=(sqrt(s),e^(i theta)sqrt(1-s))^upright(T)$，$0<=k,l<h$。其余 $O(sqrt(n))$ 个方向任取。经验分布趋于均匀，因为纯二能级态的 Haar 概率测度在 $s,theta$ 坐标上均匀。平均 $u$ 给出 $frac(log q,n)>=-1$。沿达到上极限的子列，让最大化方向 $u_n$ 再取收敛子列。用 $max(log|⟨u,v⟩|^2,-K)$ 截断，此函数在零重叠处取 $-K$ 后联合连续。弱收敛与紧性给出上极限至多 $integral_0^1 max(log t,-K) dif t=-1+e^(-K)$。令 $K->infinity$，由（3）得 $(frac(per A,n!))^(1/n)->1/e$。

取 $psi_i=overline(v_i)$，联合 Bell 模式 $(|00⟩+|11⟩)/sqrt(2)$ 与每个 $v_i⊗overline(v_i)$ 的重叠模方恒为 $1/2$。故 $frac(per G,n!)>=2^(-n)$，这列网络的增强底数达到 $g=e/2$。与第 2.1 节的上界合并，对每个固定共享维数 $d>=2$，我们的独立推导给出
$ lim_(n->infinity) (sup_(A,op("rank") S<=d) frac(P_0,P_"id"))^(1/n)=frac(e,2). $

#pagebreak()
= 有限 $n$ 的下界为何能精确到 $1/n$

对 $a>0$ 令 $t=epsilon/a$，$F_(n) (t)=sup_(A,S) frac(per(G+t I),per A)$。则 $cal(R)_(n) (epsilon)=a^n F_(n) (t)$。令 $K$ 为采用新增对角元的位置，展开得到
#eq(5)[$ per(G+t I)=sum_(K subset.eq [n]) t^(|K|) per G[[n]∖K]. $]
空矩阵积和式约定为 1。各项均非负，故 $F_(n) (t)>=F_(n) (0)$。这里使用额外的二维结构来选择空间方向，使分母尽可能小。

== 所有方向都满足的分母下界

对均匀 $u$，$E sum_i log |⟨u,v_i⟩|^2=-n$。Jensen 不等式作用于指数函数给出 $integral product_i |⟨u,v_i⟩|^2 dif mu(u)>=e^(-n)$。式（3）在二维的系数为 $n+1$，故 $frac(per A,n!)>=(n+1)e^(-n)$。只看最佳纯模式的重叠，会漏掉这个 $n+1$。

== 用可完全分解的二元多项式逼近上述下界

在 $n+1$ 维对称空间中均匀抽取单位向量 $w$。对任一固定 $u$，$|⟨w,u^(⊗ n)⟩|^2$ 具有 $op("Beta")(1,n)$ 分布，密度为 $n(1-x)^(n-1)$，平均对数为 $-H_n$，$H_n=sum_(l=1)^n 1/l$。例如用尾积分可算出 $-E log x=integral_0^1(1-(1-x)^n) slash x dif x=H_n$。对数非正且绝对值均值有限，可以交换 $w$ 与 $u$ 两个积分。因此至少有一个 $w$，其对 $u$ 的平均对数不低于 $-H_n$。

函数 $⟨w,u^(⊗ n)⟩$ 是 $u$ 两个复坐标的齐次 $n$ 次多项式。根据代数基本定理，它等于 $c_w product_i ⟨v_i,u⟩$，其中可把每个线性因子归一化，常数全部计入 $c_w$。仿射坐标中的无穷远根对应齐次坐标中的线性因子。对数平均后，$log |c_w|^2-n>=-H_n$。原对称态 $w$ 范数为 1，线性因子乘积对应的对称张量范数平方为 $frac(per A,n!)=|c_w|^(-2)$。合并可得
#eq(6)[$ (n+1)e^(-n)<=min_A frac(per A,n!)<=e^(-n+H_n). $]
同一批方向配共轭偏振，分子仍满足 $frac(per G,n!)>=2^(-n)$，故 $F_(n) (0)>=g^n e^(-H_n)$。因 $H_n<=1+log n$，这已经给出（2）的下界，可取 $c_0=1/e$。这里的随机化是求证存在性，实际测量可选定一套方向并一直使用。二元分解亦称对称自旋态的 Majorana 表示。［4］

在 $epsilon=1$ 的全专属标签端点，式（1）的分子为 1，式（6）直接给出 $e^(n-H_n) slash n! <=cal(R)_(n) (1)<=e^n slash [(n+1)n!]$。此时 $n$ 次方根趋于零。

#pagebreak()
= 与内部维数无关的分子估计

取第 2 节实现 $M$ 的 $X$。沿 $X$ 指向任意迹 1 半正定态 $Y$ 的方向求 $sum_i log(v_i^dagger X v_i)$ 的一侧导数，必定非正。记
$ D=frac(1,n)sum_i frac(v_i v_i^dagger,b_i), quad
  y_i=frac(v_i⊗psi_i,sqrt(b_i)), quad B=frac(1,n)sum_i y_i y_i^dagger. $
导数条件给 $tr(D Y)<=tr(D X)=1$，对所有纯态 $Y$ 取值即得 $D≼I_2$。每个 $|psi_i⟩⟨psi_i|≼I$，故 $0≼B≼D⊗I≼I$，且 $tr B=tr D=frac(1,n)sum_i b_i^(-1)<=2$。这里上界 2 来自监测端口的个数。

== 用一次高斯平均同时处理所有标签

设 $mu_1>=mu_2>=dots$ 是 $B$ 的本征值，令 $h_(j) (B)=sum_(alpha_1+alpha_2+dots=j) product_l mu_l^(alpha_l)$，$h_0=1$。取所有 $y_i$ 张成的空间内的标准复高斯向量 $Z$，另取与它独立的标准复高斯标量 $xi_i$，这些标量彼此独立。振幅 $sqrt(b_i)⟨y_i,Z⟩+sqrt(t)xi_i$ 的协方差矩阵正是 $G+t I$。高斯矩将共轭与非共轭因子按所有置换配对，故所有振幅模方的乘积的期望为 $per(G+t I)$。

固定 $Z$，先积分独立的 $xi_i$。每个因子的条件均值是 $b_i |⟨y_i,Z⟩|^2+t$。提出 $M=product_i b_i$ 后，再对每个 $Z$ 用算术几何平均，得到
$ frac(per(G+t I),M)= E product_i (|⟨y_i,Z⟩|^2+frac(t,b_i))
   <= E (Z^dagger B Z+t tr B)^n. $
在 $B$ 的本征基中，$|Z_l|^2$ 是均值 1 的独立指数变量。其 $alpha_l$ 阶矩为 $alpha_l!$，与多项式系数的分母相消，给出 $E (Z^dagger B Z)^j=j!h_(j) (B)$。上式用 $tr B<=2$，按二项式展开再除以 $n!$。由于 $binom(n,k) frac((n-k)!,n!)=frac(1,k!)$，有
#eq(7)[$ frac(per(G+t I),n! M)<=sum_(k=0)^n frac((2t)^k,k!)h_(n-k) (B). $]

== 两种不同精度

生成级数满足 $sum_(j>=0)h_(j) (B) z^j=product_l (1-mu_l z)^(-1)$。取对数，$z^p$ 系数是 $tr(B^p)/p<=2/p$。对具有非负系数的级数取指数保留逐系数上界，故 $h_(j) (B)<=[z^j](1-z)^(-2)=j+1$。这使（7）右端至多为 $(n+1)e^(2t)$。若 $mu_2<=1-delta$，对所有 $j$ 有更强的结论
#eq(8)[$ h_(j) (B)<=product_(l>=2)(1-mu_l)^(-1)<=exp(2/delta). $]
第一步使用 $mu_1<=1$，再对其余特征值的所有次数求和。第二步用 $-log(1-x)<=x/delta$ 和 $sum_l mu_l<=2$。这一改进会从分子上界中去掉整个 $n+1$。

#pagebreak()
= 哪些空间方向可能与最优底数竞争

给定 $T>=0$。若（2）上界失效，可选 $n->infinity$ 的一列网络使
$ frac((n+1)per(G+T I),g^n per A)->infinity. $
有限 $n$ 的上确界有限。将（7）的粗界与（4）合用，得 $frac(per(G+T I),per A)<=(n+1)e^(2T) M slash q<=(n+1)e^(2T) g^n$。故这列网络的概率比（去掉 $a^n$）根极限为 $g$，且 $(M/q)^(1/n)->g$。

== 极大混合态趋于 $I/2$

式（4）的 Jensen 损失为 $L(X)=-log 2-E log(u^dagger X u)>=0$，且 $frac(log(M/q),n)<=log g-L(X)$。由此 $L(X)->0$。态空间紧，由 Fatou 引理 $L$ 下半连续。严格 Jensen 等号只在 $u^dagger X u$ 几乎处处相同，即 $X=I/2$ 时成立。故 $X->I/2$，即使最初允许奇异的极大态也成立。于是所有 $b_i$ 一致趋于 $1/2$，$frac(log M,n)->-log 2$，$frac(log q,n)->-1$。

== 把球面的体积因子保留下来

对充分大的 $n$，$X$ 正定。在式（3）的二维球面积分中换元 $y=sqrt(X)u/sqrt(s)$，其中 $s=u^dagger X u$。换元公式为 $dif mu(y)=det(X)s^(-2) dif mu(u)$。一种推导是将标准二维复高斯乘 $sqrt(X)$。生成的新方向在球面上的密度与 $det(X)^(-1)(y^dagger X^(-1)y)^(-2)$ 成正比，常数由高斯径向积分等于 1。在对应方向上 $y^dagger X^(-1)y=1/s$，得到上述雅可比。写 $w_i=sqrt(X)v_i/sqrt(b_i)$，由 Jensen 及 $E log s<=-log 2$，
#eq(9)[$ frac(per A,n!) &=(n+1)M det(X) integral s^(-n-2)product_i |⟨u,w_i⟩|^2 dif mu(u) \
  &>=(n+1)M det(X) exp(-n-(n+2)E log s) \
  &>=(n+1) M g^(-n) 4det(X). $]
因 $4det(X)->1$，若 $mu_2$ 在某子列上一致小于 $1-delta$，其中 $delta>0$，则（7）、（8）、（9）使本页开头的归一化比值有界，和所选序列矛盾。剩下唯一需要排除的是 $mu_2->1$。

== 空间方向不能只集中在两条线上

假设空间经验分布的某弱极限只支持一至两条射线。取 Bloch 向量垂直于这两条射线对应的 Bloch 向量，得到方向 $u_0$，与它们的重叠模方都等于 $1/2$。在 $u_0$ 周围取足够小的固定球冠 $E_0$，上述重叠模方都大于 $1/e$。球冠平均核 $v↦(1/mu(E_0))integral_(E_0) log|⟨u,v⟩|^2 dif mu(u)$ 是有界连续函数。将对数截断在 $-K$ 处的均匀误差至多 $e^(-K)/mu(E_0)$，这是由整个球面的均匀重叠分布得到的。因此 $frac(log q,n)$ 至少为该球冠上的平均，其极限严格大于 $-1$，与上段矛盾。

#pagebreak()
= 即使共享内部维数增长，也能排除第二个饱和模式

假定前节序列中 $mu_2->1$。设 $W_n$ 为 $B$ 的前两个本征向量张成的二维空间。由 $mu_1<=1$、$tr B<=2$，$sum_(l>2)mu_l -> 0$。$v_i⊗psi_i$ 到 $W_n$ 的平方距离的平均值趋零，因为把每项乘上 $b_i^(-1)>=1$ 后的平均值正是这条谱尾。

== 将内部空间压缩到至多四维

$W_n$ 的两个本征向量各自的 Schmidt 秩至多为 2，因为空间一侧维数是 2。故每个 $n$ 都可用同一内部等距变换把这两个向量用到的内部方向放进固定的 $CC^4$。必要时可添加未占据模式。将 $psi_i$ 投影到这四维所丢失的模方平均趋零，然后归一化造成的平方距离平均也趋零。设投影范数为 $r$，原单位态到归一化投影的距离平方为 $2(1-r)<=2(1-r^2)$。零投影处任选单位向量即可。

从紧的 Grassmann 流形中抽取子列，使 $W_n$ 趋于某二维空间 $W subset.eq CC^2⊗CC^4$，再使归一化的空间及内部射线对的经验概率测度弱收敛。极限平均到 $W$ 的平方距离为零，故支持上的每个乘积向量都在 $W$ 中。空间投影仍有至少三条不同射线。若 $W$ 中两点为 $v⊗f$ 和 $v'⊗f'$，且两侧因子分别都线性独立，则两系数均非零的线性组合所对应的矩阵秩为 2。因此这个平面只有上述两条乘积射线，矛盾。只剩 $W=CC^2⊗eta$。回到原内部态，在该子列上
$ frac(1,n)sum_i (1-|⟨eta,psi_i⟩|^2)->0. $

== 把接近共同内部态转换为概率上界

可为每个共享态另选相位使 $alpha_i=⟨eta,psi_i⟩>=0$，单位对角合同保留 $per(G+T I)$。令 $D_alpha=diag(alpha_i)$，则 $G=D_alpha A D_alpha+E_1$，其中 $E_1≽0$ 且 $tr E_1=sum_i(1-alpha_i^2)=o(n)$。矩阵 $(I-D_alpha)A(I-D_alpha)$ 也半正定，迹为 $sum_i(1-alpha_i)^2=o(n)$。对任意固定 $delta>0$ 将 $V D_alpha=V+V(D_alpha-I)$ 作用于任意向量并使用带参数的平方三角不等式，得到
$ G+T I≼(1+delta)A+s_n I, quad s_n=o(n), quad s_n>=0. $
积和式在正半定序下单调。把 $e_1⊗dots⊗e_n$ 的所有置换相加并除以 $sqrt(n!)$，所得单位向量对 $Q^(⊗ n)$ 的期望恰为 $per Q$。张量幂保留正半定序，因为两幂之差展开为含一个正差因子的望远镜和。

第 7 节的对角估计用于秩 2 的 $A$，得到 $frac(per(A+t I),per A)<=exp(2sqrt(e n t))$。取 $t=s_n/(1+delta)$，再乘 $(1+delta)^n$，即可知 $frac(per(G+T I),per A)$ 的 $n$ 次根上极限至多 $1+delta$。令 $delta$ 趋零，这与所需的 $g=e/2>1$ 矛盾。上界的两个分支均已闭合，（2）得证。证明给出量级，最前面的准确乘法常数仍待确定。

#pagebreak()
= 对角扰动、重叠标签与两种参考实验

== 逐网络的对角估计

设 $C$ 为 $D$ 维单位向量构成的 Gram，$K$ 有 $k$ 个指标，$J$ 为补集。Lieb 的分块积和式不等式给出 $per C>=per C[K] per C[J]$。［5］用（3）的对称投影下界，对均匀方向取对数平均，第 $i$ 个重叠模方具有 $op("Beta")(1,D-1)$ 分布。因此 $per C[K]>=k!e^(-k H_(D-1))$。$D=1$ 时对数为零，约定 $H_0=0$。从而 $frac(per C[J],per C)<=e^(k H_(D-1)) slash k!$。对 $d_i>=0$ 展开新增的对角元，再用互异指标的 $k$ 个 $d_i$ 之积的和至多 $(sum_i d_i)^k slash k!$，得
#eq(10)[$ 1<=frac(per(C+diag(d_i)),per C)
       <=sum_(k>=0) frac((e^(H_(D-1)) sum_i d_i)^k,(k!)^2)
       <=exp(2sqrt(e^(H_(D-1))sum_i d_i)). $]
最后一个上界由比较 $e^(sqrt(x))$ 级数平方的对角项得到。若 $D=2$、$d_i=t$，即得上一节所用的估计。

== 标签部分重叠

令 $T_f=(⟨f_i,f_j⟩)_(i j)$，$tau=norm(T_f)$。Schur 乘积保半正定且 $A⊙I=I$，故 $0≼A⊙T_f≼tau I$。若权重可不同，记 $a_i=1-epsilon_i>0$、$lambda_i=epsilon_i/a_i$。从联合 Gram 两侧提出 $diag(sqrt(a_i))$ 后，剩下的矩阵介于 $G$ 与 $G+tau diag(lambda_i)$ 之间。由（10），逐网络有
$ 1<=frac(P_(bold(epsilon)),P_0 product_i a_i)
       <=exp(2sqrt(tau e^(H_(D-1)) sum_i lambda_i)), quad D="rank"(G). $
专属标签、固定联合秩、固定统一权重时，$(P_epsilon/P_0)^(1/n)->1-epsilon$。各权重不同时，若根号中的量是 $o(n^2)$，则指数尺度上的因子为各 $a_i$ 的几何平均。

取相同权重，允许共享维数任意大。给定所有标签后在空间方向及共享态上取最优值，得到的概率比介于 $a^n F_(n) (0)$ 与 $a^n F_(n) (t tau)$。若 $tau$ 有固定上界，则式（2）连同 $1/(n+1)$ 均保留。若只知 $tau=o(n)$，式（7）的粗界仍保留底数 $a g$。$tau/n$ 正是平均标签单光子态的最大本征值。例如正交标签通道中的同载频无啁啾高斯包，以固定时间间隔 $Delta$ 平移，取光强方差 $sigma^2$，则重叠模为 $exp(-(i-j)^2 Delta^2/(8sigma^2))$。绝对行和有界，故 $tau$ 有界。当 $epsilon=1$ 且 $tau=o(n)$，分子至多 $tau^n$，用（6）和 Stirling 公式仍得根极限为零。若泄漏态是共享态在另一空间内的等距副本，联合内积完全保留，任意权重下都得到原有的 $P_0$。

固定监测端口数 $m$ 和共享维数 $d$，记 $r=min(m,d)$，则联合秩 $D<=m d$。文献［2］推论 6.1 的无标签底数为 $e^(H_(r-1))/r$。由本节逐网络界的一致性，对专属标签取最优后，底数也精确地乘以 $1-epsilon$。

== 参考实验保留同一套标签

令共享偏振全部相同，同时保留每个光子的专属标签。此参考概率为 $P_("ref",epsilon)$。优化后的比值满足
$ e^(-2sqrt(e n t)) F_(n) (0)<=sup frac(P_epsilon,P_("ref",epsilon))<=F_(n) (t). $
这是因为基准的归一化积和式为 $a^n per(A+t I)$，用（10）可从两侧控制。故对任意固定 $epsilon<1$，这个比值的最优底数仍是 $e/2$。$epsilon=1$ 时两种制备的比值恰为 1。

#pagebreak()
= 临界点和有限光子数的阈值

由（2），在任一固定 $epsilon<=epsilon_*<1$ 的区间中一致成立
$ log cal(R)_(n) (epsilon)=n log((1-epsilon)e/2)-log(n+1)+O(1). $
当 $epsilon_c=1-2/e$ 时，第一项恰好消失。于是存在与 $n$ 无关的两个正常数，分别从下方和上方夹住 $(n+1)cal(R)_(n) (epsilon_c)$。特别地，充分大的 $n$ 下，连最优概率比都小于 1，且趋于零。证明从未假设有限 $n$ 的最优干涉仪恰是球面网格。

== 为什么可以用“最高可容忍权重”

由（5），$per(a G+epsilon I)$ 等于一个独立随机子集 $J$ 上 $per G[J]$ 的均值，各光子以概率 $a$ 被保留。Lieb 不等式作用于单个新指标及原集合，且单点积和式为 1，故给 $J$ 增加指标不会使主积和式下降。用同一组独立的均匀随机数选择各个 $a$ 的保留集合，即得最优概率比随 $epsilon$ 单调不增。各相关矩阵集紧，$per A>=1$，所以最大值存在且对权重连续。

当 $n$ 足够大时，$cal(R)_(n) (0)>1$ 而 $cal(R)_(n) (epsilon_c)<1$。定义 $epsilon_n=sup\{epsilon:cal(R)_(n) (epsilon)>1\}$，边界处的最大比值等于 1。对（2）取对数并在此处代入，
$ n log(g(1-epsilon_n))=log(n+1)+O(1). $
取指数，用 $exp(x)=1+x+O(x^2)$，且 $(log n)^2/n^2=o(1/n)$，得到
#eq(11)[$ epsilon_n=1-frac(2,e)-frac(2,e)frac(log n,n)+O(1/n). $]
作为另一核对，把 $epsilon=epsilon_c-beta frac(log n,n)$ 代回，$n log(g(1-epsilon))=g beta log n+o(1)$，因此最优增强比的数量级是 $n^(g beta-1)$。这个展开确定了阈值偏移的首项系数。未知的 $O(1/n)$ 项会影响具体 $n$ 的交点。

== 不同光子的标签权重可以不同

若 $max_i epsilon_i<=epsilon_*<1$ 且标签 Gram 的算符范数 $tau$ 一致有界，第 7 节提出对角因子后，矩阵介于 $G$ 和 $G+T I$，其中 $T=tau max_i lambda_i$ 一致有界。取最优值并使用第 3 至 6 节对 $F_(n) (0)$ 和 $F_(n) (T)$ 的估计，得到
$ sup frac(P_(bold(epsilon)),P_"id")=Theta(frac(g^n,n+1)product_i (1-epsilon_i)). $
这个结论对共享维数一致。要在有限光子数下使最优比值保持常数量级，条件是 $sum_i log(g(1-epsilon_i))=log(n+1)+O(1)$。因此校准各输入时，可以直接使用共享部分概率的乘积。

== 与固定赤道环方案区别在哪里

取 $q>=2$ 个等距赤道方向、两极各 $p$ 个光子，$n=q+2p$。空间多项式只含两种占据，给出 $per A=2^(1-q)(q+p)! p!$。取共轭偏振，$sum_i v_i v_i^dagger=n I/2$。任一联合模式与各联合输入的重叠模方之和至多为 $n/2$。由算术几何平均及（3），$frac(per G,n!2^(-n))$ 介于 1 和 $B_(n,4)$。故增强比与 $binom(n,p)/(2 times 4^p)$ 有相同的根极限。令 $p/n->x$ 并用 Stirling 公式，每光子对数极限是 $-x log x-(1-x)log(1-x)-x log 4$，在 $x=1/5$ 取最大值，取指数为 $5/4$。再用第 7 节的逐网络定律，这一族可耐受的临界权重是 $20%$。

#pagebreak()
= 从三个占据扇区得到可复算的有限下界

当 $psi_i=overline(v_i)$，令 $r_i in RR^3$ 是空间方向的单位 Bloch 向量。把空间与偏振的联合向量视作 $2 times 2$ 矩阵 $v_i v_i^dagger$ 的向量化。在 $I,sigma_x,sigma_y,sigma_z$ 各除以 $sqrt(2)$ 的正交归一基中，其坐标为 $(1,r_i)/sqrt(2)$。保留集合 $J$，$j=|J|$，对应的产生多项式为 $2^(-j/2)product_(i in J)(s+r_i dot x)$，$s$ 对应 Bell 模式，$x$ 是其余三种模式的变量。

对 $j>=2$，取其含 0、1、2 个 $x$ 的项。记 $u=sum_(i in J)r_i$、$C=(u u^upright(T)-sum_(i in J)r_i r_i^upright(T))/2$。去掉 $s$ 的相应幂次，三项依次为 $1$、$u dot x$、$x^upright(T) C x$。不同占据正交，单项式模方为各占据的阶乘之积，因此二次项的范数平方为 $2 tr(C^2)$。由 Cauchy 不等式 $tr(C^2)>=(tr C)^2/3$。于是
$ frac(per G[J],j!2^(-j))>=1+frac(norm(u)^2,j)
   +frac((norm(u)^2-j)^2,6j(j-1))>=c_j=1+frac(j,6(j-1)). $
把 $norm(u)^2$ 当作非负自变量，中间式随之递增，所以最小值在零处。另取 $c_0=1,c_1=2$，恰好符合空矩阵及单点的精确结果。对各私有标签子集求和，可算的下界为
#eq(12)[$ W_n=frac(n!2^(-n),per A) a^n
    sum_(k=0)^n frac((2epsilon/a)^k,k!) c_(n-k) <=frac(P_epsilon,P_"id"). $]

== 空间分母的整数及有理数计算

在两极各放 $p$ 个输入，纬线从 0 起编号，每条取偶数 $q_r$ 个等距方向。设 $m_r=(p+sum_(l<r)q_l+q_r/2)/n$，取 $s_r=m_r+kappa(2m_r-1)/n$。对偶数编号的纬线将方位角整体平移 $pi/q_r$，对奇数编号不平移。单位根相乘后，每条纬线的贡献等于 $s_r^(q_r/2)x^(q_r)+(-1)^r(1-s_r)^(q_r/2)y^(q_r)$。所有纬线多项式相乘，再乘 $x^p y^p$。若 $d_k$ 是 $x^(n-k)y^k$ 的实系数，则 $per A=sum_k d_k^2 k!(n-k)!$。表中纬线均镜像对称，故 $P_"id"=(2/n)^n per A$。

上界也可以用有理数求得。在这些平衡构型中 $X=I/2$ 达到最大值，因为第 4 节的方向导数全为零，且目标对数为凹函数。各纬线至少四点且方位等距，$sum_i r_i=0$，所以 $B$ 在 Pauli 基中的本征值为 $1,nu,nu,zeta$。这里 $zeta=(2p+sum_r q_r (2s_r-1)^2)/n$ 是轴向平方分量的均值，$nu=(1-zeta)/2$。用 $h_(j) (B)<=1 slash [(1-nu)^2(1-zeta)]$ 代入（7），将有理区间的两端向外取整，得到下表。

#align(center, table(columns:(auto,auto,auto,auto),inset:(x:9pt,y:4pt),align:center,stroke:none,
 table.hline(stroke:.6pt+muted), [光子数], [专属权重], [比值所在区间], [基准概率约为], table.hline(stroke:.3pt+muted),
 [40], [$20.1%$], [$(1.05878,3.052)$], [$1.56 times 10^(-20)$],
 [48], [$21%$], [$(1.02525,2.957)$], [$5.87 times 10^(-25)$],
 [64], [$22%$], [$(1.10516,3.190)$], [$7.44 times 10^(-34)$],
 [256], [$25%$], [$(1.00244,2.899)$], [$6.24 times 10^(-142)$], table.hline(stroke:.6pt+muted)))

按表中顺序，$p$ 依次为 $0,0,0,1$，$kappa$ 依次为 $7/20,1/2,1/2,1/2$。纬线从一侧向中央的半列依次为 $(4,8,8)$、$(4,8,12)$、$(4,10,12)$、$(8,14,18,22,26,26)$。前两组接上半列的逆序，后两组先分别插入中央纬线 12、26，再接上半列的逆序。256 光子的信号概率也被夹在 $6.25 times 10^(-142)$ 和 $1.81 times 10^(-141)$ 之间。此表给出了可实现的光子数，最小光子数仍待求出。

#pagebreak()
= 十光子对照与复现

取六个等距赤道方向，两极各重复两次，配共轭偏振。无标签时 $P_0/P_"id"=15311/8960$，$P_"id"=0.000258048$。用阶数 $j$ 汇总 $A,G$ 的所有主积和式，再乘 $a^j epsilon^(10-j)$ 求和，即得两种加标签概率。在 $epsilon=0.05$ 时，$P_(0.05)/P_"id"=1.1489355…$。将权重升到 $epsilon=1/4$，同一信号对两种对照实验给出不同结论。

#align(center,table(columns:(auto,auto),inset:(x:11pt,y:5pt),align:(left,right),stroke:none,
 table.hline(stroke:.6pt+muted),
 [制备或概率比],[模型值],table.hline(stroke:.3pt+muted),
 [共轭偏振且带标签的信号 $P_(0.25)$], [$5.187165576 times 10^(-5)$],
 [共同偏振且带相同标签的参考 $P_("ref",0.25)$], [$4.644438767 times 10^(-5)$],
 [信号除以完全相同、无标签的基准], [$0.2010155311…$],
 [信号除以同样带标签的参考], [$135978433279/121751175616 approx 1.1168551974$],
 table.hline(stroke:.6pt+muted)))

参考测量也带标签时，信号高约 $11.69%$。对完全相同的无标签基准，本例信号只达约 $20.10%$。第 9 节在 $25%$ 权重下超过无标签基准的例子用的是 256 个光子。两种比较的绝对事件概率均按理想无损网络计算。

== 如何核验源码

在解压后的资料包根目录运行 `python boson-bunching/pra/finite_checks.py`。程序打印十光子的信号和两种参考概率，以及四个有限网络的双边界和绝对概率。十光子实例的空间列用整数对表示 $a+b exp(i pi/3)$。程序在这个整环中用容斥逐个算出所有主积和式，最后除以相应的列长因子，避免浮点相消。各纬线数据则直接进行整系数卷积，平方和最后作为有理数约分。图可由同目录的 `make_figure.py` 重建。

核验（2）可先看第 3 节有限下界，再依次核对（7）、（9）及第 6 节的二维平面论证。数值程序检查有限代入。统一的渐近上界通过第 5、6 节的反证法得到。图中存在性曲线用（6）把（12）里的 $frac(n!2^(-n),per A)$ 替换为 $g^n e^(-H_n)$，再求下界等于 1 时的权重。

我在数学推导、精确计算核验程序的编写以及稿件的起草和修订中，使用了 OpenAI Codex 作为辅助工具。英文投稿稿的作者署名与单位待补。

== 文献
#refline(1)[B. Seron、L. Novo、N. J. Cerf，_Boson bunching is not maximized by indistinguishable particles_（2023），七光子反例与线性增长的构造。#link("https://doi.org/10.1038/s41566-023-01213-0")[论文]]
#refline(2)[Anonymous，_Sharp exponential rates for permanent-on-top and anomalous boson bunching at fixed rank_，2026-11-26 公开预印本。无标签多端口指数见推论 6.1。#link("https://doi.org/10.5281/zenodo.24550760")[版本记录]]
#refline(3)[C. Yuan、P. A. Parrilo，_Semidefinite relaxations of products of nonnegative forms on the sphere_（2021）。#link("https://arxiv.org/abs/2102.13220")[arXiv:2102.13220]]
#refline(4)[M. Aulbach、D. Markham、M. Murao，_The maximally entangled symmetric state in terms of the geometric measure_（2010），对称自旋态的 Majorana 表示。#link("https://doi.org/10.1088/1367-2630/12/7/073025")[论文]]
#refline(5)[E. H. Lieb，_Proofs of some conjectures on permanents_（1966），半正定矩阵的分块积和式不等式。#link("https://doi.org/10.1512/iumj.1967.16.16008")[论文]]
