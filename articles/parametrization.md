# Parametrization of the density functions

------------------------------------------------------------------------

## TL; DR

This document states the parametrization used for the positive density
functions used in the package. Unlike the Log-Normal

## Log-normal

Let $`Y`$ be a random variable following a Log-normal distribution with
parameters $`\eta`$ and $`\tau`$. We denote $`Y \sim LN(\eta, \tau)`$.
The density function associated with such a variable is
``` math
g(y) = (2 \pi \tau)^{-1 / 2} y^{-1} \exp \left \{ - \frac{(\log y - \eta)^{2}}{2
\tau}\right \}.
```
The expected value (theoretical mean) of such a variable is
``` math
E[Y] = \exp \{\eta + \tau / 2 \},
```
while the variance is:
``` math
V[Y] = [\exp \{ \tau \} - 1] \exp \{2 \eta + \tau \}.
```

Since we are usually interested in parametrization regression models
through the mean of a distribution, we work with an alternative
parametrization of this distribution. In particular, to parametrize the
distribution in terms of the mean (denoted $`\mu`$) on the original
scale. The simplest way to achieve this is as follows by solving the
following system of equations for $`\eta`$ and $`\tau`$
``` math
\begin{align*}
\mu & = \exp \{\eta + \tau / 2 \} \\
\phi & = 2 \tau,
\end{align*}
```
which yields
``` math
\begin{align*}
\eta = \log \mu - \phi \\
\tau = \frac{\phi}{2}.
\end{align*}
```

The parametrization above yields the following density:
``` math
g(y) = {(\pi \phi)}^{-1/2} y^{-1} \exp \left \{ - \frac{1}{\phi} {(\log y -
\log \mu + \phi)}^{2} \right \}.
```

## Gamma

Similarly, let $`Y \sim Gamma(\alpha, \beta)`$, with density given by:
``` math
g(y) = \frac{\beta^\alpha}{\Gamma(\alpha)} y^{\alpha-1} \exp\{- \beta y \},
```
while its mean and variance are
``` math
E[Y] = \alpha / \beta
```
and
``` math
V[Y] = \alpha / \beta^2,
```
respectively.

Using a similar strategy as before, we get a parametrization in terms of
the mean as follows:
``` math
\begin{align*}
\mu & = \alpha / \beta \\
\phi & = \alpha.
\end{align*}
```
Solving for $`\alpha`$ and $`\beta`$ gives:
``` math
\begin{align*}
\alpha & = \phi \\
\beta & = \phi / \mu.
\end{align*}
```
which yields the following density (parametrized in terms of the mean)
``` math
g(y) = \frac{1}{\Gamma(\phi)} \frac{\phi^\phi}{\mu^\phi} y^{\phi-1} \exp \left \{-
\frac{\phi}{\mu} y \right \},
```

## Log-logistic

The density of a Log-logistic is:
``` math
g(y) = \frac{(\phi / \mu)(y / \mu)^{\phi - 1}}{\left(1 + (y /
\mu)^{\phi}\right)^2},
```
where $`\mu`$ is the median of $`Y`$. The mean of this distribution is
``` math
E[Y] = \frac{\mu \pi / \phi}{\sin (\pi / \phi)}, \text{ for } \phi > 1,
```
while the variance is:
``` math
V[Y] = \mu^2 \left(\frac{(2 \pi / \phi)}{\sin (2 \pi / \phi)} - \frac{(\pi /
\phi)^2}{\sin^2 (\pi / \phi)} \right), \text{ for } \phi > 2.
```
When $`\phi < 1`$ both the mean and variance are $`\infty`$, and when
$`\phi \in (1,
2)`$ the variance is $`\infty`$.
