
For set-based association tests, the **snpsettest** package employed the
statistical model described in VEGAS (**ve**rsatile **g**ene-based
**a**ssociation **s**tudy) \[1\], which takes as input variant-level p
values and reference likage disequilibrium (LD) data. Briefly, the test
statistics is defined as the sum of squared variant-level Z-statistics.
Letting a set of ![Z](https://latex.codecogs.com/png.latex?Z "Z") scores
of individual SNPs
![z\_i](https://latex.codecogs.com/png.latex?z_i "z_i") for
![i \\in 1:p](https://latex.codecogs.com/png.latex?i%20%5Cin%201%3Ap "i \in 1:p")
within a set ![s](https://latex.codecogs.com/png.latex?s "s"), the test
statistic ![Q\_s](https://latex.codecogs.com/png.latex?Q_s "Q_s") is

![Q\_s = \\sum\_{i=1}^p z\_i^2](https://latex.codecogs.com/png.latex?Q_s%20%3D%20%5Csum_%7Bi%3D1%7D%5Ep%20z_i%5E2 "Q_s = \sum_{i=1}^p z_i^2")

Here,
![Z = \\{z\_1,...,z\_p\\}'](https://latex.codecogs.com/png.latex?Z%20%3D%20%5C%7Bz_1%2C...%2Cz_p%5C%7D%27 "Z = \{z_1,...,z_p\}'")
is a vector of multivariate normal distribution with a mean vector
![\\mu](https://latex.codecogs.com/png.latex?%5Cmu "\mu") and a
covariance matrix
![\\Sigma](https://latex.codecogs.com/png.latex?%5CSigma "\Sigma") in
which ![\\Sigma](https://latex.codecogs.com/png.latex?%5CSigma "\Sigma")
represents LD among SNPs. To test a set-level association, we need to
evaluate the distribution of
![Q\_s](https://latex.codecogs.com/png.latex?Q_s "Q_s"). VEGAS uses
Monte Carlo simulations to approximate the distribution of
![Q\_s](https://latex.codecogs.com/png.latex?Q_s "Q_s") (directly
simulate ![Z](https://latex.codecogs.com/png.latex?Z "Z") from
multivariate normal distribution), and thus, compute a set-level p
value. However, its use is hampered in practice when set-based p values
are very small because the number of simulations required to obtain such
p values is be very large. The **snpsettest** package utilizes a
different approach to evaluate the distribution of
![Q\_s](https://latex.codecogs.com/png.latex?Q_s "Q_s") more
efficiently.

Let
![Y = \\Sigma^{-\\frac12}Z](https://latex.codecogs.com/png.latex?Y%20%3D%20%5CSigma%5E%7B-%5Cfrac12%7DZ "Y = \Sigma^{-\frac12}Z")
(instead of
![\\Sigma^{-\\frac12}](https://latex.codecogs.com/png.latex?%5CSigma%5E%7B-%5Cfrac12%7D "\Sigma^{-\frac12}"),
we could use any decomposition that satisfies
![\\Sigma = AA'](https://latex.codecogs.com/png.latex?%5CSigma%20%3D%20AA%27 "\Sigma = AA'")
with a
![p \\times p](https://latex.codecogs.com/png.latex?p%20%5Ctimes%20p "p \times p")
non-singular matrix ![A](https://latex.codecogs.com/png.latex?A "A")
such that
![Y = A^{-1}Z](https://latex.codecogs.com/png.latex?Y%20%3D%20A%5E%7B-1%7DZ "Y = A^{-1}Z")).
Then,

![
\\begin{gathered}
E(Y) = \\Sigma^{-\\frac12} \\mu \\\\
Var(Y) = \\Sigma^{-\\frac12}\\Sigma\\Sigma^{-\\frac12} = I\_p \\\\
Y \\sim N(\\Sigma^{-\\frac12} \\mu,\~I\_p)
\\end{gathered}
](https://latex.codecogs.com/png.latex?%0A%5Cbegin%7Bgathered%7D%0AE%28Y%29%20%3D%20%5CSigma%5E%7B-%5Cfrac12%7D%20%5Cmu%20%5C%5C%0AVar%28Y%29%20%3D%20%5CSigma%5E%7B-%5Cfrac12%7D%5CSigma%5CSigma%5E%7B-%5Cfrac12%7D%20%3D%20I_p%20%5C%5C%0AY%20%5Csim%20N%28%5CSigma%5E%7B-%5Cfrac12%7D%20%5Cmu%2C~I_p%29%0A%5Cend%7Bgathered%7D%0A "
\begin{gathered}
E(Y) = \Sigma^{-\frac12} \mu \\
Var(Y) = \Sigma^{-\frac12}\Sigma\Sigma^{-\frac12} = I_p \\
Y \sim N(\Sigma^{-\frac12} \mu,~I_p)
\end{gathered}
")

Now, we posit
![U = \\Sigma^{-\\frac12}(Z - \\mu)](https://latex.codecogs.com/png.latex?U%20%3D%20%5CSigma%5E%7B-%5Cfrac12%7D%28Z%20-%20%5Cmu%29 "U = \Sigma^{-\frac12}(Z - \mu)")
so that

![U \\sim N(\\mathbf{0}, I\_p),\~\~U = Y - \\Sigma^{-\\frac12}\\mu](https://latex.codecogs.com/png.latex?U%20%5Csim%20N%28%5Cmathbf%7B0%7D%2C%20I_p%29%2C~~U%20%3D%20Y%20-%20%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu "U \sim N(\mathbf{0}, I_p),~~U = Y - \Sigma^{-\frac12}\mu")

and express the test statistic
![Q\_s](https://latex.codecogs.com/png.latex?Q_s "Q_s") as a quadratic
form:

![
\\begin{aligned}
  Q\_s &= \\sum\_{i=1}^p z\_i^2 = Z'I\_pZ = Y'\\Sigma^{\\frac12}I\_p\\Sigma^{\\frac12}Y \\\\
      &= (U + \\Sigma^{-\\frac12}\\mu)'\\Sigma(U + \\Sigma^{-\\frac12}\\mu)
\\end{aligned}
](https://latex.codecogs.com/png.latex?%0A%5Cbegin%7Baligned%7D%0A%20%20Q_s%20%26%3D%20%5Csum_%7Bi%3D1%7D%5Ep%20z_i%5E2%20%3D%20Z%27I_pZ%20%3D%20Y%27%5CSigma%5E%7B%5Cfrac12%7DI_p%5CSigma%5E%7B%5Cfrac12%7DY%20%5C%5C%0A%20%20%20%20%20%20%26%3D%20%28U%20%2B%20%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu%29%27%5CSigma%28U%20%2B%20%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu%29%0A%5Cend%7Baligned%7D%0A "
\begin{aligned}
  Q_s &= \sum_{i=1}^p z_i^2 = Z'I_pZ = Y'\Sigma^{\frac12}I_p\Sigma^{\frac12}Y \\
      &= (U + \Sigma^{-\frac12}\mu)'\Sigma(U + \Sigma^{-\frac12}\mu)
\end{aligned}
")

With the spectral theorem,
![\\Sigma](https://latex.codecogs.com/png.latex?%5CSigma "\Sigma") can
be decomposed as follow:

![
\\begin{gathered}
\\Sigma = P\\Lambda P' \\\\ \\Lambda = \\mathbf{diag}(\\lambda\_1,...,\\lambda\_p),\~\~P'P
= PP' = I\_p
\\end{gathered}
](https://latex.codecogs.com/png.latex?%0A%5Cbegin%7Bgathered%7D%0A%5CSigma%20%3D%20P%5CLambda%20P%27%20%5C%5C%20%5CLambda%20%3D%20%5Cmathbf%7Bdiag%7D%28%5Clambda_1%2C...%2C%5Clambda_p%29%2C~~P%27P%0A%3D%20PP%27%20%3D%20I_p%0A%5Cend%7Bgathered%7D%0A "
\begin{gathered}
\Sigma = P\Lambda P' \\ \Lambda = \mathbf{diag}(\lambda_1,...,\lambda_p),~~P'P
= PP' = I_p
\end{gathered}
")

where ![P](https://latex.codecogs.com/png.latex?P "P") is an orthogonal
matrix. If we set
![X = P'U](https://latex.codecogs.com/png.latex?X%20%3D%20P%27U "X = P'U"),
![X](https://latex.codecogs.com/png.latex?X "X") is a vector of
independent standard normal variable
![X \\sim N(\\mathbf{0}, I\_p)](https://latex.codecogs.com/png.latex?X%20%5Csim%20N%28%5Cmathbf%7B0%7D%2C%20I_p%29 "X \sim N(\mathbf{0}, I_p)")
since

![E(X) = P'E(U) = \\mathbf{0},\~\~Var(X) = P'Var(U)P = P'I\_pP = I\_p](https://latex.codecogs.com/png.latex?E%28X%29%20%3D%20P%27E%28U%29%20%3D%20%5Cmathbf%7B0%7D%2C~~Var%28X%29%20%3D%20P%27Var%28U%29P%20%3D%20P%27I_pP%20%3D%20I_p "E(X) = P'E(U) = \mathbf{0},~~Var(X) = P'Var(U)P = P'I_pP = I_p")

![
\\begin{aligned}
  Q\_s &= (U + \\Sigma^{-\\frac12}\\mu)'\\Sigma(U + \\Sigma^{-\\frac12}\\mu) \\\\
  &= (U + \\Sigma^{-\\frac12}\\mu)'P\\Lambda P'(U + \\Sigma^{-\\frac12}\\mu) \\\\
  &= (X + P'\\Sigma^{-\\frac12}\\mu)'\\Lambda (X + P'\\Sigma^{-\\frac12}\\mu)
\\end{aligned}
](https://latex.codecogs.com/png.latex?%0A%5Cbegin%7Baligned%7D%0A%20%20Q_s%20%26%3D%20%28U%20%2B%20%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu%29%27%5CSigma%28U%20%2B%20%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu%29%20%5C%5C%0A%20%20%26%3D%20%28U%20%2B%20%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu%29%27P%5CLambda%20P%27%28U%20%2B%20%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu%29%20%5C%5C%0A%20%20%26%3D%20%28X%20%2B%20P%27%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu%29%27%5CLambda%20%28X%20%2B%20P%27%5CSigma%5E%7B-%5Cfrac12%7D%5Cmu%29%0A%5Cend%7Baligned%7D%0A "
\begin{aligned}
  Q_s &= (U + \Sigma^{-\frac12}\mu)'\Sigma(U + \Sigma^{-\frac12}\mu) \\
  &= (U + \Sigma^{-\frac12}\mu)'P\Lambda P'(U + \Sigma^{-\frac12}\mu) \\
  &= (X + P'\Sigma^{-\frac12}\mu)'\Lambda (X + P'\Sigma^{-\frac12}\mu)
\end{aligned}
")

Under the null hypothesis,
![\\mu](https://latex.codecogs.com/png.latex?%5Cmu "\mu") is assumed to
be
![\\mathbf{0}](https://latex.codecogs.com/png.latex?%5Cmathbf%7B0%7D "\mathbf{0}").
Hence,

![Q\_s = X'\\Lambda X = \\sum\_{i=1}^p \\lambda\_i x\_i^2](https://latex.codecogs.com/png.latex?Q_s%20%3D%20X%27%5CLambda%20X%20%3D%20%5Csum_%7Bi%3D1%7D%5Ep%20%5Clambda_i%20x_i%5E2 "Q_s = X'\Lambda X = \sum_{i=1}^p \lambda_i x_i^2")

where
![X = \\{x\_1,...,x\_p\\}'](https://latex.codecogs.com/png.latex?X%20%3D%20%5C%7Bx_1%2C...%2Cx_p%5C%7D%27 "X = \{x_1,...,x_p\}'").
Thus, the null distribution of
![Q\_s](https://latex.codecogs.com/png.latex?Q_s "Q_s") is a linear
combination of independent chi-square variables
![x\_i^2 \\sim \\chi\_{(1)}^2](https://latex.codecogs.com/png.latex?x_i%5E2%20%5Csim%20%5Cchi_%7B%281%29%7D%5E2 "x_i^2 \sim \chi_{(1)}^2")
(i.e., central quadratic form in independent normal variables). For
computing a probability with a scalar
![q](https://latex.codecogs.com/png.latex?q "q"),

![Pr(Q\_s &gt; q)](https://latex.codecogs.com/png.latex?Pr%28Q_s%20%3E%20q%29 "Pr(Q_s > q)")

several methods have been proposed, such as numerical inversion of the
characteristic function \[2\]. The **snpsettest** package uses the
algorithm of Davies \[3\] or saddlepoint approximation \[4\] to obtain
set-based p values.

**References**

1.  Liu JZ, Mcrae AF, Nyholt DR, Medland SE, Wray NR, Brown KM, et al. A
    Versatile Gene-Based Test for Genome-wide Association Studies. Am J
    Hum Genet. 2010 Jul 9;87(1):139–45.

2.  Duchesne P, De Micheaux P. Computing the distribution of quadratic
    forms: Further comparisons between the Liu-Tang-Zhang approximation
    and exact methods. Comput Stat Data Anal. 2010;54:858–62.

3.  Davies RB. Algorithm AS 155: The Distribution of a Linear
    Combination of Chi-square Random Variables. J R Stat Soc Ser C Appl
    Stat. 1980;29(3):323–33.

4.  Kuonen D. Saddlepoint Approximations for Distributions of Quadratic
    Forms in Normal Variables. Biometrika. 1999;86(4):929–35.
