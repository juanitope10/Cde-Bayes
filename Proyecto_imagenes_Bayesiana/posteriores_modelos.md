# Distribuciones posteriores de los tres modelos, paso a paso

Este documento deriva, sin saltarse pasos, la posterior conjunta y cada
condicional completa de los tres modelos del caso (Ising, GMRF en escala de
grises y GMRF multivariado RGB). Al final de cada condicional hay un recuadro
**Verificación** que la compara con:

- la implementación en los scripts (`fuentes/Code/3.2.R`, `3.3.R`, `3.4.R`);
- los documentos `fuentes/ising.qmd`, `gmrf_grises.qmd`, `gmrf_rgb.qmd` y
  `explicacion_completa.qmd`;
- el informe `main.tex`.

La sección 4 resume todas las discrepancias encontradas.

---

## 0. Notación y herramientas que se usan en todas las derivaciones

**Notación.**

- $P = MN = 128\times128 = 16\,384$ píxeles.
- $i\sim j$: par de píxeles vecinos (comparten un lado). Cada arista se cuenta
  **una sola vez**.
- $N_i$: conjunto de vecinos de $i$; $d_i = |N_i| \in\{2,3,4\}$.
- $\mathbf A$: matriz de adyacencia; $\mathbf D=\operatorname{diag}(d_i)$;
  $\mathbf L=\mathbf D-\mathbf A$: Laplaciana; $w_k$: valores propios de
  $\mathbf L$ ($w_0=0$; los demás en $(0,8)$).
- "resto": todos los demás nodos del modelo, incluidos los datos.

**Herramienta 1 (teorema de Bayes).** Para incógnitas $\boldsymbol\theta$ y
datos $\boldsymbol y$,

$$
p(\boldsymbol\theta\mid\boldsymbol y)=\frac{p(\boldsymbol y\mid\boldsymbol\theta)\,p(\boldsymbol\theta)}{p(\boldsymbol y)}
\ \propto\ p(\boldsymbol y\mid\boldsymbol\theta)\,p(\boldsymbol\theta).
$$

$p(\boldsymbol y)$ no depende de ninguna incógnita y se descarta. **Solo se
puede descartar lo que no depende de ninguna incógnita.**

**Herramienta 2 (factorización según el DAG).** La densidad conjunta es el
producto de la densidad de cada nodo dados sus padres.

**Herramienta 3 (condicional completa).** Si
$p(\boldsymbol\theta\mid\boldsymbol y)\propto\prod_k f_k$, la condicional de un
bloque $\theta_j$ es

$$
p(\theta_j\mid\text{resto})\ \propto\ \prod_{k:\ f_k\text{ contiene }\theta_j} f_k .
$$

Los factores que no contienen a $\theta_j$ son constantes cuando todo lo demás
está fijo, y se descartan. En la práctica: se conserva la previa del nodo y las
densidades de sus hijos.

**Herramienta 4 (completar el cuadrado, caso escalar).** Si
$\log p(x)= -\tfrac12 a x^2 + b x + \text{cte}$ con $a>0$, entonces

$$
-\tfrac12 a x^2+bx=-\tfrac{a}{2}\Big(x-\tfrac ba\Big)^2+\tfrac{b^2}{2a}
\quad\Longrightarrow\quad
x\sim\textsf N\Big(\frac ba,\ \frac1a\Big).
$$

Regla mnemotécnica: **precisión = $a$** (menos dos veces el coeficiente de
$x^2$), **media = $b/a$** (coeficiente de $x$ entre la precisión).

**Herramienta 5 (completar el cuadrado, caso vectorial).** Si
$\log p(\boldsymbol x)=-\tfrac12\boldsymbol x^\mathsf T\mathbf A\boldsymbol x+\boldsymbol b^\mathsf T\boldsymbol x+\text{cte}$
con $\mathbf A$ simétrica definida positiva, entonces
$\boldsymbol x\sim\textsf N(\mathbf A^{-1}\boldsymbol b,\ \mathbf A^{-1})$.

**Herramienta 6 (truco de la traza).** Para un vector $\boldsymbol r$ y una
matriz simétrica $\mathbf B$:
$\boldsymbol r^\mathsf T\mathbf B\boldsymbol r=\operatorname{tr}(\boldsymbol r^\mathsf T\mathbf B\boldsymbol r)=\operatorname{tr}(\mathbf B\boldsymbol r\boldsymbol r^\mathsf T)$.
Sumando, $\sum_i\boldsymbol r_i^\mathsf T\mathbf B\boldsymbol r_i=\operatorname{tr}\big(\mathbf B\sum_i\boldsymbol r_i\boldsymbol r_i^\mathsf T\big)$.

**Herramienta 7 (cambio de variable a escala logarítmica).** Si $\theta>0$ tiene
densidad $p(\theta)$ y $\eta=\log\theta$, entonces
$p_\eta(\eta)=p(e^\eta)\,\big|\tfrac{d\theta}{d\eta}\big|=p(e^\eta)\,e^\eta$.
Si $p(\theta)\propto\theta^{a-1}(\cdots)$, la densidad de $\eta$ es
$\propto\theta^{a}(\cdots)$: **el exponente sube en 1**. Por eso el código usa
`a*eta` y no `(a-1)*eta`.

**Núcleos de las familias que aparecen.**

| Familia | Núcleo (como función de la variable) |
|:--|:--|
| $\textsf{Beta}(a,b)$ | $\theta^{a-1}(1-\theta)^{b-1}$ en $(0,1)$ |
| $\textsf G(a,b)$ (forma, tasa) | $\theta^{a-1}e^{-b\theta}$ en $(0,\infty)$ |
| $\textsf{IG}(a,b)$ | $\theta^{-a-1}e^{-b/\theta}$ en $(0,\infty)$ |
| $\textsf N(m,v)$ | $\exp\{-(x-m)^2/(2v)\}$ |
| $\textsf W_p(n,\mathbf V)$ | $\lvert\mathbf W\rvert^{(n-p-1)/2}\exp\{-\tfrac12\operatorname{tr}(\mathbf V^{-1}\mathbf W)\}$, $\textsf E\mathbf W=n\mathbf V$ |
| $\textsf{IW}_p(n,\mathbf S)$ | $\lvert\mathbf\Sigma\rvert^{-(n+p+1)/2}\exp\{-\tfrac12\operatorname{tr}(\mathbf S\mathbf\Sigma^{-1})\}$, $\textsf E\mathbf\Sigma=\mathbf S/(n-p-1)$ |

---

## 1. Modelo de Ising (imagen binaria)

### 1.1 Especificación

- **Verosimilitud** (independiente por píxel dado $\boldsymbol x$):
  $\Pr(Y_i=y_i\mid X_i=x_i,\rho)=(1-\rho)^{\mathbb I(y_i=x_i)}\rho^{\mathbb I(y_i\ne x_i)}$.
- **Previa de la imagen**:
  $p(\boldsymbol x\mid\beta)=Z(\beta)^{-1}\exp\{\beta S(\boldsymbol x)\}$,
  con $S(\boldsymbol x)=\sum_{i\sim j}x_ix_j$ y
  $Z(\beta)=\sum_{\boldsymbol x\in\{-1,1\}^P}e^{\beta S(\boldsymbol x)}$.
- **Previas**: $\beta\sim\textsf G(a_\beta,b_\beta)$ con $(a_\beta,b_\beta)=(2,4)$;
  $\rho\sim\textsf{Beta}(a_\rho,b_\rho)$ truncada a $(0,\tfrac12)$, con
  $(a_\rho,b_\rho)=(1,1)$.

DAG: $(a_\beta,b_\beta)\to\beta\to\boldsymbol X\to\boldsymbol Y\leftarrow\rho\leftarrow(a_\rho,b_\rho)$.

### 1.2 Paso 1: la verosimilitud completa en forma compacta

Se multiplican las $P$ verosimilitudes individuales:

$$
p(\boldsymbol y\mid\boldsymbol x,\rho)=\prod_{i=1}^P(1-\rho)^{\mathbb I(y_i=x_i)}\rho^{\mathbb I(y_i\ne x_i)}
=(1-\rho)^{\sum_i\mathbb I(y_i=x_i)}\ \rho^{\sum_i\mathbb I(y_i\ne x_i)} .
$$

Se define el número de desacuerdos $d_y(\boldsymbol x)=\sum_i\mathbb I(x_i\ne y_i)$.
Como cada píxel o coincide o no coincide,
$\sum_i\mathbb I(y_i=x_i)=P-d_y(\boldsymbol x)$. Por lo tanto

$$
\boxed{\ p(\boldsymbol y\mid\boldsymbol x,\rho)=\rho^{\,d_y(\boldsymbol x)}\,(1-\rho)^{\,P-d_y(\boldsymbol x)}\ }
$$

### 1.3 Paso 2: las previas escritas como núcleos

$$
p(\beta)\propto\beta^{a_\beta-1}e^{-b_\beta\beta}\ (\beta>0),\qquad
p(\rho)\propto\rho^{a_\rho-1}(1-\rho)^{b_\rho-1}\,\mathbb I(0<\rho<\tfrac12).
$$

(La constante de la Beta truncada, $1/[B(a_\rho,b_\rho)F(\tfrac12)]$, no depende
de incógnitas y se descarta.)

### 1.4 Paso 3: posterior conjunta

Por las herramientas 1 y 2:

$$
\begin{aligned}
p(\boldsymbol x,\beta,\rho\mid\boldsymbol y)
&\propto p(\boldsymbol y\mid\boldsymbol x,\rho)\;p(\boldsymbol x\mid\beta)\;p(\beta)\;p(\rho)\\[2pt]
&=\rho^{d_y}(1-\rho)^{P-d_y}\cdot\frac{e^{\beta S(\boldsymbol x)}}{Z(\beta)}\cdot\beta^{a_\beta-1}e^{-b_\beta\beta}\cdot\rho^{a_\rho-1}(1-\rho)^{b_\rho-1}\mathbb I(0<\rho<\tfrac12).
\end{aligned}
$$

Agrupando las potencias de $\rho$:

$$
\boxed{\ p(\boldsymbol x,\beta,\rho\mid\boldsymbol y)\ \propto\
\rho^{\,d_y(\boldsymbol x)+a_\rho-1}(1-\rho)^{\,P-d_y(\boldsymbol x)+b_\rho-1}\mathbb I(0<\rho<\tfrac12)\cdot\frac{e^{\beta S(\boldsymbol x)}}{Z(\beta)}\cdot\beta^{a_\beta-1}e^{-b_\beta\beta}\ }
$$

**¿Por qué no se descarta $Z(\beta)$?** Porque depende de $\beta$, que es una
incógnita (herramienta 1). Es el único factor que no se puede evaluar.

**¿Es propia?** $\boldsymbol x$ toma $2^P$ valores (finitos), $\rho$ vive en un
intervalo acotado y, para cada $\boldsymbol x$,
$e^{\beta S(\boldsymbol x)}/Z(\beta)=p(\boldsymbol x\mid\beta)\le1$. La integral
en $\beta$ queda acotada por la de la Gamma, que es finita. Sí es propia.

**Identificabilidad.** Si se cambia $(\boldsymbol x,\rho)$ por
$(-\boldsymbol x,1-\rho)$, los acuerdos pasan a ser desacuerdos
($d_y\mapsto P-d_y$), así que
$\rho^{d_y}(1-\rho)^{P-d_y}\mapsto(1-\rho)^{P-d_y}\rho^{d_y}$: la verosimilitud
no cambia. Además $S(-\boldsymbol x)=S(\boldsymbol x)$. Sin la restricción
$\rho<\tfrac12$ habría dos modos simétricos; la truncación elige el de "ruido".

> **Verificación.** Coincide con `ising.qmd` (posterior en recuadro de la
> sección "Distribución posterior conjunta"), `explicacion_completa.qmd` y
> `main.tex`. ✔

### 1.5 Paso 4: condicional completa de cada píxel $X_i$

**4a. Factores que contienen a $x_i$.** En la posterior conjunta, $x_i$ aparece
en $d_y(\boldsymbol x)$ (solo a través del término $\mathbb I(x_i\ne y_i)$) y en
$S(\boldsymbol x)$ (solo en las aristas que tocan a $i$). Separando:

$$
S(\boldsymbol x)=x_i\sum_{j\in N_i}x_j+\underbrace{\sum_{\substack{k\sim l\\ k,l\ne i}}x_kx_l}_{\text{no contiene }x_i},
\qquad
d_y(\boldsymbol x)=\mathbb I(x_i\ne y_i)+\underbrace{\sum_{k\ne i}\mathbb I(x_k\ne y_k)}_{\text{no contiene }x_i}.
$$

Llamando $s_i=\sum_{j\in N_i}x_j$ y descartando lo que no contiene $x_i$:

$$
p(x_i\mid\text{resto})\ \propto\ e^{\beta x_is_i}\,\rho^{\mathbb I(x_i\ne y_i)}(1-\rho)^{\mathbb I(x_i=y_i)} .
$$

**4b. Evaluar en los dos valores posibles.** $x_i$ solo puede ser $+1$ o $-1$:

$$
p(+1\mid\text{resto})\propto e^{\beta s_i}\,\Pr(y_i\mid x_i=+1,\rho),\qquad
p(-1\mid\text{resto})\propto e^{-\beta s_i}\,\Pr(y_i\mid x_i=-1,\rho).
$$

**4c. Cociente de probabilidades (odds).**

$$
\frac{p(+1\mid\text{resto})}{p(-1\mid\text{resto})}
=e^{2\beta s_i}\cdot\frac{\Pr(y_i\mid x_i=+1,\rho)}{\Pr(y_i\mid x_i=-1,\rho)} .
$$

**4d. El cociente de verosimilitudes, caso por caso.**

- Si $y_i=+1$: $\Pr(y_i\mid+1)=1-\rho$ (coincide) y $\Pr(y_i\mid-1)=\rho$
  (no coincide). Cociente $=\frac{1-\rho}{\rho}$.
- Si $y_i=-1$: $\Pr(y_i\mid+1)=\rho$ y $\Pr(y_i\mid-1)=1-\rho$. Cociente
  $=\frac{\rho}{1-\rho}=\big(\frac{1-\rho}{\rho}\big)^{-1}$.

En los dos casos el cociente es $\big(\frac{1-\rho}{\rho}\big)^{y_i}$.

**4e. Logit y probabilidad.** Tomando logaritmo,

$$
\eta_i:=\log\frac{p(+1\mid\text{resto})}{p(-1\mid\text{resto})}=2\beta s_i+y_i\log\frac{1-\rho}{\rho}.
$$

Como las dos probabilidades suman 1, $p(+1)=\frac{e^{\eta_i}}{1+e^{\eta_i}}$:

$$
\boxed{\ \Pr(X_i=+1\mid\text{resto})=\operatorname{expit}\Big(2\beta\sum_{j\in N_i}x_j+y_i\log\frac{1-\rho}{\rho}\Big),\qquad \operatorname{expit}(u)=\frac{1}{1+e^{-u}}\ }
$$

**4f. Ejemplo numérico.** Con $\hat\beta=0.549$, $\hat\rho=0.084$: cada vecino
aporta $2\hat\beta=1.10$ y la observación $\log(0.916/0.084)=2.39$. Un píxel con
$y_i=+1$ y sus cuatro vecinos en $-1$ tiene $\eta_i=-4.39+2.39=-2.0$, así que
$\Pr(X_i=+1)=0.12$: se corrige a $-1$ con probabilidad 0.88. En un borde recto
(dos vecinos a favor y dos en contra), $s_i=0$ y manda la observación:
$\operatorname{expit}(2.39)=0.92$.

**4g. Cómo se muestrea.** $x_i=+1$ si $U<\operatorname{expit}(\eta_i)$ con
$U\sim\textsf U(0,1)$, y $-1$ en otro caso. Como $\eta_i$ solo depende de los
vecinos, todos los píxeles de un color del tablero de ajedrez se muestrean a la
vez.

> **Verificación.** `3.2.R`, función `barrido_gibbs` (líneas 139–148):
> `eta <- 2 * beta * (A_sub %*% x)`, `eta <- eta + log((1 - rho)/rho) * y`,
> `x <- 2 * (runif < plogis(eta)) - 1`. Idéntico a la fórmula. Con `y = NULL`
> omite el término de los datos y muestrea el Ising puro (imagen auxiliar del
> intercambio). Coincide con `ising.qmd`, `explicacion_completa.qmd` y
> `main.tex`. ✔

### 1.6 Paso 5: condicional completa de $\rho$

**5a. Factores que contienen a $\rho$.** En la posterior conjunta solo el
primer factor:

$$
p(\rho\mid\text{resto})\ \propto\ \rho^{\,d_y+a_\rho-1}(1-\rho)^{\,P-d_y+b_\rho-1}\,\mathbb I(0<\rho<\tfrac12).
$$

**5b. Reconocer el núcleo.** Es el de una $\textsf{Beta}(a,b)$ con
$a=a_\rho+d_y$ y $b=b_\rho+P-d_y$, multiplicado por la indicadora:

$$
\boxed{\ \rho\mid\boldsymbol x,\boldsymbol y\ \sim\ \textsf{Beta}\big(a_\rho+d_y(\boldsymbol x),\ b_\rho+P-d_y(\boldsymbol x)\big)\ \text{truncada a }(0,\tfrac12)\ }
$$

No depende de $\beta$: en el DAG, $\rho$ y $\beta$ no comparten hijos.

**5c. Cómo se muestrea (inversión de la distribución truncada).** Sea $F$ la
función de distribución de la Beta sin truncar. La truncada a $(0,\tfrac12)$
tiene distribución $F(\rho)/F(\tfrac12)$. Si $U\sim\textsf U(0,1)$, entonces
$\rho=F^{-1}\big(U\cdot F(\tfrac12)\big)$ tiene la distribución truncada.

**5d. Momentos.** Con $(a_\rho,b_\rho)=(1,1)$ y $d_y\ll P/2$:
$\textsf E(\rho\mid\cdot)=\frac{1+d_y}{2+P}\approx\frac{d_y}{P}$ y
$\textsf{DE}(\rho\mid\cdot)\approx\sqrt{\rho(1-\rho)/P}\approx0.0022$ con
$\hat\rho=0.084$. La DE **marginal** posterior es mayor (0.0031) porque $d_y$
varía con $\boldsymbol x$ entre iteraciones.

> **Verificación.** `3.2.R`, función `muestrear_rho` (líneas 151–157):
> `d_y <- sum(x != y)`, `a_p <- a_r + d_y`, `b_p <- b_r + P - d_y`,
> `u <- runif(1) * pbeta(0.5, a_p, b_p)`, `qbeta(u, a_p, b_p)`. Idéntico. ✔

### 1.7 Paso 6: condicional completa de $\beta$

**6a. Factores que contienen a $\beta$.** $p(\boldsymbol x\mid\beta)$ y
$p(\beta)$; la verosimilitud no:

$$
\boxed{\ p(\beta\mid\boldsymbol x)\ \propto\ \beta^{a_\beta-1}e^{-b_\beta\beta}\,\frac{e^{\beta S(\boldsymbol x)}}{Z(\beta)},\qquad\beta>0\ }
$$

No depende de $\boldsymbol y$ ni de $\rho$.

**6b. Por qué no sirve un MH ordinario.** Con propuesta simétrica $\beta^*$:

$$
\alpha_{\text{MH}}=\min\Big\{1,\ \frac{p(\beta^*)}{p(\beta)}\,e^{(\beta^*-\beta)S(\boldsymbol x)}\,\frac{Z(\beta)}{Z(\beta^*)}\Big\},
$$

que contiene $Z(\beta)/Z(\beta^*)$, desconocido.

**6c. Por qué no se puede ignorar $Z(\beta)$.** Sin él el núcleo sería
$\beta^{a_\beta-1}e^{-\beta(b_\beta-S(\boldsymbol x))}$. Como
$S(\boldsymbol x)\approx3\times10^4\gg b_\beta=4$, el exponente crece con $\beta$
y la "densidad" no es integrable.

### 1.8 Paso 7: algoritmo de intercambio, derivación completa

**7a. Distribución ampliada.** Se agregan dos variables: la propuesta $\beta^*$
y una imagen auxiliar $\boldsymbol x^*$:

$$
\pi(\beta,\beta^*,\boldsymbol x^*)\ \propto\ \underbrace{p(\beta)\,p(\boldsymbol x\mid\beta)}_{\propto\,p(\beta\mid\boldsymbol x)}\cdot q(\beta^*\mid\beta)\cdot p(\boldsymbol x^*\mid\beta^*).
$$

Integrando $\boldsymbol x^*$ (suma 1) y $\beta^*$ (integra 1), la marginal en
$\beta$ es $p(\beta\mid\boldsymbol x)$. Muestrear de $\pi$ y quedarse con
$\beta$ es muestrear de la posterior.

**7b. La jugada.** Se propone intercambiar $\beta\leftrightarrow\beta^*$ con
$\boldsymbol x^*$ fijo. El cociente de MH es

$$
\frac{\pi(\beta^*,\beta,\boldsymbol x^*)}{\pi(\beta,\beta^*,\boldsymbol x^*)}
=\frac{p(\beta^*)\,p(\boldsymbol x\mid\beta^*)\,q(\beta\mid\beta^*)\,p(\boldsymbol x^*\mid\beta)}{p(\beta)\,p(\boldsymbol x\mid\beta)\,q(\beta^*\mid\beta)\,p(\boldsymbol x^*\mid\beta^*)} .
$$

**7c. Simplificación, factor por factor.**

1. La propuesta es simétrica: $q(\beta\mid\beta^*)=q(\beta^*\mid\beta)$; se cancela.
2. Previas: $\frac{p(\beta^*)}{p(\beta)}=\big(\frac{\beta^*}{\beta}\big)^{a_\beta-1}e^{-b_\beta(\beta^*-\beta)}$.
3. Previas de la imagen, sustituyendo $p(\boldsymbol x\mid\beta)=e^{\beta S(\boldsymbol x)}/Z(\beta)$:

$$
\frac{p(\boldsymbol x\mid\beta^*)\,p(\boldsymbol x^*\mid\beta)}{p(\boldsymbol x\mid\beta)\,p(\boldsymbol x^*\mid\beta^*)}
=\frac{\dfrac{e^{\beta^*S(\boldsymbol x)}}{Z(\beta^*)}\cdot\dfrac{e^{\beta S(\boldsymbol x^*)}}{Z(\beta)}}{\dfrac{e^{\beta S(\boldsymbol x)}}{Z(\beta)}\cdot\dfrac{e^{\beta^*S(\boldsymbol x^*)}}{Z(\beta^*)}}
=e^{(\beta^*-\beta)S(\boldsymbol x)}\,e^{-(\beta^*-\beta)S(\boldsymbol x^*)}\cdot\underbrace{\frac{Z(\beta)Z(\beta^*)}{Z(\beta^*)Z(\beta)}}_{=\,1}.
$$

**7d. Resultado.**

$$
\boxed{\ \log\alpha=\min\Big\{0,\ \log p(\beta^*)-\log p(\beta)+(\beta^*-\beta)\big[S(\boldsymbol x)-S(\boldsymbol x^*)\big]\Big\}\ }
$$

**7e. Detalles.**

- $\beta^*\le0$: la previa vale 0, así que $\alpha=0$. Rechazar sin simular es
  equivalente y no rompe la reversibilidad.
- **Intuición**: si $\beta^*>\beta$, la imagen auxiliar suele ser más homogénea
  que la actual ($S(\boldsymbol x^*)>S(\boldsymbol x)$) y el término es
  negativo: se rechaza. Se acepta cuando la imagen actual es tan homogénea como
  las que produce $\beta^*$.
- **Aproximación**: la validez exige $\boldsymbol x^*\sim p(\cdot\mid\beta^*)$
  exacto. El código usa $K=25$ barridos de Gibbs desde el estado actual; con $K$
  finito hay un sesgo, que se midió: con $K=50$, $\hat\beta$ baja un 3.6 %.

> **Verificación.** `3.2.R`, función `paso_beta` (líneas 160–171):
> `beta_p <- beta + rnorm(1, 0, delta)`; `if (beta_p <= 0)` rechaza; `x_aux`
> arranca en `x` y recibe `K` barridos de `barrido_gibbs` sin `y`;
> `log_alpha <- dgamma(beta_p, a, b, log=TRUE) - dgamma(beta, a, b, log=TRUE) + (beta_p - beta) * (S_x - S_aux)`.
> `dgamma(x, a, b)` usa (forma, tasa), igual que la previa. Idéntico a 7d. ✔

### 1.9 Paso 8: de las muestras a la restauración

- $\hat\pi_i=\frac1T\sum_t\mathbb I(x_i^{(t)}=+1)$ estima
  $\pi_i=\Pr(X_i=+1\mid\boldsymbol y)$.
- **Restauración**: $\hat x_i=+1$ si $\hat\pi_i\ge\tfrac12$. Es el estimador de
  Bayes bajo pérdida 0–1 por píxel (maximizador de las marginales, MPM). No es el
  MAP conjunto de la imagen.
- **Media en escala de imagen**: con $v_i=(1-x_i)/2\in\{0,1\}$,
  $\textsf E(v_i\mid\boldsymbol y)=\tfrac12(1-\textsf E x_i)=\tfrac12\big(1-(2\pi_i-1)\big)=1-\pi_i$.

### 1.10 Resultados posteriores

| $\rho_0$ | $\textsf E(\beta\mid y)$ | IC 95 % | $\textsf E(\rho\mid y)$ | IC 95 % | $P\hat\rho$ vs. volteos reales | $\Pr(\beta>\beta_c)$ | $\Pr(\rho<\rho_0)$ |
|--:|--:|:--|--:|:--|:--|--:|--:|
| 0.05 | 0.5869 | [0.562, 0.615] | 0.0379 | [0.034, 0.042] | 620 vs. 818 | 1 | 1 |
| 0.10 | 0.5489 | [0.528, 0.573] | 0.0841 | [0.078, 0.090] | 1 377 vs. 1 674 | 1 | 1 |
| 0.20 | 0.5125 | [0.494, 0.533] | 0.1811 | [0.173, 0.189] | 2 967 vs. 3 336 | 1 | 1 |

Lectura: por 5d, $\textsf E(\rho)\approx d_y/P$. El modelo cuenta menos
desacuerdos que volteos reales porque los volteos que parecen estructura se
quedan en $\boldsymbol x$. Por eso $\rho$ se subestima con certeza posterior.

---

## 2. GMRF en escala de grises

### 2.1 Especificación

- **Verosimilitud**: $Y_i\mid X_i,\sigma^2\overset{\text{ind}}{\sim}\textsf N(X_i,\sigma^2)$.
- **Previa de la imagen**: $\boldsymbol x\mid\mu,\tau,\lambda\sim\textsf N_P(\mu\mathbf 1,\mathbf Q^{-1})$, $\mathbf Q=\tau\mathbf I+\lambda\mathbf L$.
- **Previas**: $\sigma^2\sim\textsf{IG}(2,0.01)$, $\mu\sim\textsf N(0.5,0.25)$,
  $\tau\sim\textsf G(1,0.05)$, $\lambda\sim\textsf G(2,0.1)$.

### 2.2 Paso 1: la previa de la imagen en forma explícita

**1a. Densidad normal multivariada.**

$$
p(\boldsymbol x\mid\mu,\tau,\lambda)=(2\pi)^{-P/2}|\mathbf Q|^{1/2}\exp\Big\{-\tfrac12(\boldsymbol x-\mu\mathbf 1)^\mathsf T\mathbf Q(\boldsymbol x-\mu\mathbf 1)\Big\}.
$$

**1b. Desarrollar la forma cuadrática.** Con $\boldsymbol u=\boldsymbol x-\mu\mathbf 1$:

$$
\boldsymbol u^\mathsf T\mathbf Q\boldsymbol u=\tau\,\boldsymbol u^\mathsf T\boldsymbol u+\lambda\,\boldsymbol u^\mathsf T\mathbf L\boldsymbol u .
$$

- $\boldsymbol u^\mathsf T\boldsymbol u=\sum_i(x_i-\mu)^2=:\mathrm{SS}_\mu$.
- $\boldsymbol u^\mathsf T\mathbf L\boldsymbol u=\boldsymbol x^\mathsf T\mathbf L\boldsymbol x-2\mu\mathbf 1^\mathsf T\mathbf L\boldsymbol x+\mu^2\mathbf 1^\mathsf T\mathbf L\mathbf 1=\boldsymbol x^\mathsf T\mathbf L\boldsymbol x$,
  porque $\mathbf L\mathbf 1=\mathbf 0$ (cada fila de $\mathbf L$ suma cero).

**1c. La forma cuadrática de la Laplaciana.**
$\boldsymbol x^\mathsf T\mathbf L\boldsymbol x=\boldsymbol x^\mathsf T\mathbf D\boldsymbol x-\boldsymbol x^\mathsf T\mathbf A\boldsymbol x=\sum_id_ix_i^2-2\sum_{i\sim j}x_ix_j$.
Como cada $x_i^2$ aparece una vez por cada arista que toca a $i$,
$\sum_id_ix_i^2=\sum_{i\sim j}(x_i^2+x_j^2)$, y por lo tanto

$$
\boldsymbol x^\mathsf T\mathbf L\boldsymbol x=\sum_{i\sim j}(x_i^2-2x_ix_j+x_j^2)=\sum_{i\sim j}(x_i-x_j)^2=:\mathrm{SS}_d .
$$

**1d. Resultado.**

$$
p(\boldsymbol x\mid\mu,\tau,\lambda)=(2\pi)^{-P/2}\,|\mathbf Q|^{1/2}\exp\Big\{-\tfrac{\tau}{2}\mathrm{SS}_\mu-\tfrac{\lambda}{2}\mathrm{SS}_d\Big\},
\qquad |\mathbf Q|=\prod_{k=0}^{P-1}(\tau+\lambda w_k).
$$

(El determinante es el producto de los valores propios de $\mathbf Q$, que son
$\tau+\lambda w_k$ porque $\mathbf Q$ y $\mathbf L$ comparten vectores propios.)

### 2.3 Paso 2: la verosimilitud

$$
p(\boldsymbol y\mid\boldsymbol x,\sigma^2)=\prod_i(2\pi\sigma^2)^{-1/2}e^{-(y_i-x_i)^2/(2\sigma^2)}\ \propto\ (\sigma^2)^{-P/2}\exp\Big\{-\frac{\mathrm{RSS}}{2\sigma^2}\Big\},\qquad \mathrm{RSS}=\sum_i(y_i-x_i)^2 .
$$

### 2.4 Paso 3: posterior conjunta

$$
\boxed{\ \begin{aligned}
p(\boldsymbol x,\mu,\tau,\lambda,\sigma^2\mid\boldsymbol y)\ \propto\ &
\underbrace{(\sigma^2)^{-P/2}e^{-\mathrm{RSS}/(2\sigma^2)}}_{\text{verosimilitud}}
\cdot\underbrace{|\mathbf Q|^{1/2}e^{-\frac\tau2\mathrm{SS}_\mu-\frac\lambda2\mathrm{SS}_d}}_{p(\boldsymbol x\mid\mu,\tau,\lambda)}\\
&\cdot\underbrace{(\sigma^2)^{-a_\sigma-1}e^{-b_\sigma/\sigma^2}}_{p(\sigma^2)}
\cdot\underbrace{e^{-(\mu-m_\mu)^2/(2s_\mu^2)}}_{p(\mu)}
\cdot\underbrace{\tau^{a_\tau-1}e^{-b_\tau\tau}}_{p(\tau)}
\cdot\underbrace{\lambda^{a_\lambda-1}e^{-b_\lambda\lambda}}_{p(\lambda)}
\end{aligned}\ }
$$

$(2\pi)^{-P/2}$ se descarta; $|\mathbf Q|^{1/2}$ **no**, porque depende de
$\tau$ y $\lambda$.

> **Verificación.** Coincide con el recuadro de `gmrf_grises.qmd`. ✔

### 2.5 Paso 4: condicional completa de $X_i$

**4a. Factores con $x_i$.** El término $i$ de RSS, el término $i$ de
$\mathrm{SS}_\mu$ y las aristas de $\mathrm{SS}_d$ que tocan a $i$:

$$
\log p(x_i\mid\text{resto})=-\frac{(y_i-x_i)^2}{2\sigma^2}-\frac\tau2(x_i-\mu)^2-\frac\lambda2\sum_{j\in N_i}(x_i-x_j)^2+\text{cte}.
$$

**4b. Desarrollar cada término y quedarse con lo que tiene $x_i$.**

| Término | Parte en $x_i^2$ | Parte en $x_i$ |
|:--|:--|:--|
| $-\frac{(y_i-x_i)^2}{2\sigma^2}$ | $-\frac{1}{2\sigma^2}x_i^2$ | $+\frac{y_i}{\sigma^2}x_i$ |
| $-\frac\tau2(x_i-\mu)^2$ | $-\frac\tau2x_i^2$ | $+\tau\mu\,x_i$ |
| $-\frac\lambda2\sum_{j\in N_i}(x_i-x_j)^2$ | $-\frac{\lambda d_i}{2}x_i^2$ | $+\lambda\big(\sum_{j\in N_i}x_j\big)x_i$ |

(En la última fila hay $d_i$ términos $x_i^2$, uno por vecino.)

**4c. Sumar.**

$$
\log p(x_i\mid\text{resto})=-\tfrac12\underbrace{\Big(\frac1{\sigma^2}+\tau+\lambda d_i\Big)}_{a}x_i^2+\underbrace{\Big(\frac{y_i}{\sigma^2}+\tau\mu+\lambda\sum_{j\in N_i}x_j\Big)}_{b}x_i+\text{cte}.
$$

**4d. Completar el cuadrado (herramienta 4).**

$$
\boxed{\ X_i\mid\text{resto}\sim\textsf N(m_i,v_i),\qquad v_i=\frac1a=\Big(\frac1{\sigma^2}+\tau+\lambda d_i\Big)^{-1},\qquad m_i=\frac ba=v_i\Big(\frac{y_i}{\sigma^2}+\tau\mu+\lambda\sum_{j\in N_i}x_j\Big)\ }
$$

**4e. Lectura como promedio ponderado.** Con $\bar x_{N_i}=\frac1{d_i}\sum_jx_j$:
$m_i=\omega_y y_i+\omega_\mu\mu+\omega_N\bar x_{N_i}$, con
$\omega_y=v_i/\sigma^2$, $\omega_\mu=v_i\tau$ y $\omega_N=v_i\lambda d_i$, que
suman 1. Con las estimaciones ($d_i=4$), $\omega_y=0.95$, 0.59 y 0.22 para
$\sigma_0=0.05$, 0.10 y 0.20.

> **Verificación.** `3.3.R`, función `muestrear_x` (líneas 180–190):
> `v <- 1/(1/sig2 + tau + lambda*d)`, `m <- v*(y/sig2 + tau*mu + lambda*s)` con
> `s` la suma de vecinos, `rnorm(m, sqrt(v))`. Idéntico. Coincide con
> `gmrf_grises.qmd`, `explicacion_completa.qmd` y `main.tex`. ✔

### 2.6 Paso 5: condicional completa de $\sigma^2$

**5a. Factores con $\sigma^2$.** Verosimilitud y previa:

$$
p(\sigma^2\mid\text{resto})\propto(\sigma^2)^{-P/2}e^{-\mathrm{RSS}/(2\sigma^2)}\cdot(\sigma^2)^{-a_\sigma-1}e^{-b_\sigma/\sigma^2}.
$$

**5b. Sumar exponentes.** Potencia: $-P/2-a_\sigma-1=-(a_\sigma+P/2)-1$.
Exponencial: $-\frac{1}{\sigma^2}\big(b_\sigma+\tfrac12\mathrm{RSS}\big)$.

**5c. Reconocer el núcleo** $\theta^{-a-1}e^{-b/\theta}$:

$$
\boxed{\ \sigma^2\mid\text{resto}\sim\textsf{IG}\Big(a_\sigma+\frac P2,\ b_\sigma+\frac12\sum_i(y_i-x_i)^2\Big)\ }
$$

**5d. Muestreo.** Si $G\sim\textsf G(a,b)$ (forma, tasa), $1/G\sim\textsf{IG}(a,b)$.

**5e. Momentos.** $\textsf E(\sigma^2\mid\cdot)=\frac{b_\sigma+\mathrm{RSS}/2}{a_\sigma+P/2-1}\approx\mathrm{RSS}/P$.
Si la imagen latente absorbe parte del ruido, RSS se encoge y $\sigma^2$
también: es el origen de la subestimación.

> **Verificación.** `3.3.R`, `muestrear_sigma2` (líneas 193–195):
> `1/rgamma(shape = a_s + P/2, rate = b_s + 0.5*sum((y - x)^2))`. Idéntico. ✔

### 2.7 Paso 6: condicional completa de $\mu$

**6a. Factores con $\mu$.** En la previa de la imagen, $\mu$ solo aparece en
$\mathrm{SS}_\mu$ (en el paso 1b se vio que se cancela del término espacial, y
$|\mathbf Q|$ no depende de $\mu$). Más su previa:

$$
\log p(\mu\mid\text{resto})=-\frac\tau2\sum_i(x_i-\mu)^2-\frac{(\mu-m_\mu)^2}{2s_\mu^2}+\text{cte}.
$$

**6b. Coeficientes.**

| Término | Parte en $\mu^2$ | Parte en $\mu$ |
|:--|:--|:--|
| $-\frac\tau2\sum_i(x_i-\mu)^2$ | $-\frac{\tau P}{2}\mu^2$ | $+\tau\big(\sum_ix_i\big)\mu$ |
| $-\frac{(\mu-m_\mu)^2}{2s_\mu^2}$ | $-\frac{1}{2s_\mu^2}\mu^2$ | $+\frac{m_\mu}{s_\mu^2}\mu$ |

**6c. Completar el cuadrado.** $a=\tau P+1/s_\mu^2$, $b=\tau\sum_ix_i+m_\mu/s_\mu^2$:

$$
\boxed{\ \mu\mid\text{resto}\sim\textsf N\Big(v_\mu\big(\tau\textstyle\sum_ix_i+m_\mu/s_\mu^2\big),\ v_\mu\Big),\qquad v_\mu=\big(\tau P+1/s_\mu^2\big)^{-1}\ }
$$

**6d. Lectura.** Con $\hat\tau=0.0025$, $\tau P\approx41$ frente a
$1/s_\mu^2=4$: $\bar x$ domina, pero la DE condicional es $\approx0.15$. Como
$\tau$ casi se anula, $\mu$ queda poco identificado (IC [0.06, 0.95]). No afecta
la restauración porque $\omega_\mu\approx10^{-5}$.

> **Verificación.** `3.3.R`, `muestrear_mu` (líneas 198–201):
> `v_mu <- 1/(tau*P + 1/s_mu2)`, `rnorm(v_mu*(tau*sum(x) + m_mu/s_mu2), sqrt(v_mu))`. Idéntico. ✔

### 2.8 Paso 7: condicional conjunta de $(\tau,\lambda)$

**7a. Factores con $\tau$ o $\lambda$.** La previa de la imagen completa
(determinante incluido) y las dos previas:

$$
\boxed{\ p(\tau,\lambda\mid\text{resto})\ \propto\ \tau^{a_\tau-1}e^{-b_\tau\tau}\;\lambda^{a_\lambda-1}e^{-b_\lambda\lambda}\;\prod_k(\tau+\lambda w_k)^{1/2}\;e^{-\frac12(\tau\,\mathrm{SS}_\mu+\lambda\,\mathrm{SS}_d)}\ }
$$

**7b. No es conjugada.** El producto $\prod_k(\tau+\lambda w_k)^{1/2}$ no es
una potencia de $\tau$ ni de $\lambda$, y los acopla.

**7c. Por qué el determinante es indispensable.** Sin él, la condicional de
$\lambda$ sería $\lambda^{a_\lambda-1}e^{-\lambda(b_\lambda+\mathrm{SS}_d/2)}$, es
decir, una $\textsf G(a_\lambda,b_\lambda+\mathrm{SS}_d/2)$, con media
$2a_\lambda/\mathrm{SS}_d\approx0$: no habría suavizado.

**7d. Aproximación que explica el valor de $\lambda$.** Si $\tau\ll\lambda w_k$
para $k\ge1$:

$$
\prod_{k=0}^{P-1}(\tau+\lambda w_k)^{1/2}=\tau^{1/2}\prod_{k\ge1}(\tau+\lambda w_k)^{1/2}\approx\tau^{1/2}\,\lambda^{(P-1)/2}\prod_{k\ge1}w_k^{1/2}.
$$

Sustituyendo en 7a:

$$
\lambda\mid\text{resto}\ \dot\sim\ \textsf G\Big(a_\lambda+\frac{P-1}2,\ b_\lambda+\frac{\mathrm{SS}_d}2\Big),\qquad
\textsf E(\lambda\mid\cdot)\approx\frac{P-1}{\mathrm{SS}_d}.
$$

$\lambda$ es el inverso de la rugosidad media de la imagen latente. A $\tau$ solo
le llega $\tau^{1/2}$ ("medio dato"), por eso está débilmente identificado y
hereda la forma de su previa (moda en 0).

**7e. MH conjunto en escala logarítmica (herramienta 7).** Con
$\eta_1=\log\tau$, $\eta_2=\log\lambda$ y jacobiano $\tau\lambda$:

$$
\log p(\boldsymbol\eta\mid\cdot)=a_\tau\eta_1+a_\lambda\eta_2-b_\tau e^{\eta_1}-b_\lambda e^{\eta_2}+\tfrac12\sum_k\log(e^{\eta_1}+e^{\eta_2}w_k)-\tfrac12\big(e^{\eta_1}\mathrm{SS}_\mu+e^{\eta_2}\mathrm{SS}_d\big)+\text{cte}.
$$

Propuesta simétrica $\boldsymbol\eta^*=\boldsymbol\eta+s\boldsymbol\varepsilon$;
se acepta si $\log U<\log p(\boldsymbol\eta^*)-\log p(\boldsymbol\eta)$.

> **Verificación.** `3.3.R`, `paso_mh_tau_lam` (líneas 212–233):
> `lp <- a_tau*eta1 + a_lam*eta2 - b_tau*exp(eta1) - b_lam*exp(eta2) + 0.5*logdet - 0.5*(tau*SS_mu + lam*SS_dif)`.
> Idéntico a 7e, con el jacobiano incluido. `SS_dif` es `crossprod(x, L %*% x)`
> $=\mathrm{SS}_d$ y `logdet` es $\sum_k\log(\tau+\lambda w_k)$ (validado contra
> Cholesky). ✔
>
> **Detalle (no afecta la validez).** La propuesta usa `chol(Cprop) %*% z`, que
> tiene covarianza $\mathbf R\mathbf R^\mathsf T$ y no $\mathbf C$. Sigue siendo
> simétrica, así que el MH es válido; solo pierde eficiencia. El propio script lo
> documenta.
>
> **Discrepancia de escritura.** `explicacion_completa.qmd` y el encabezado de
> `3.3.R` escriben la densidad objetivo como
> "$p(\tau,\lambda\mid\cdot)\propto\tau^{a_\tau}\lambda^{a_\lambda}\cdots$". Con
> exponentes $a_\tau$ y $a_\lambda$ esa es la densidad de
> $(\log\tau,\log\lambda)$; la de $(\tau,\lambda)$ lleva $a_\tau-1$ y
> $a_\lambda-1$, como en 7a. El código es correcto.
> `gmrf_grises.qmd` lo escribe bien. ✱

### 2.9 Paso 8: posterior de la imagen dados los parámetros

**8a. Juntar verosimilitud y previa en $\boldsymbol x$.**

$$
\log p(\boldsymbol x\mid\boldsymbol y,\theta)=-\frac1{2\sigma^2}\|\boldsymbol y-\boldsymbol x\|^2-\tfrac12(\boldsymbol x-\mu\mathbf 1)^\mathsf T\mathbf Q(\boldsymbol x-\mu\mathbf 1)+\text{cte}.
$$

**8b. Expandir.**

$$
=-\tfrac12\boldsymbol x^\mathsf T(\sigma^{-2}\mathbf I+\mathbf Q)\boldsymbol x+\boldsymbol x^\mathsf T(\sigma^{-2}\boldsymbol y+\mathbf Q\mu\mathbf 1)+\text{cte},
\qquad \mathbf Q\mu\mathbf 1=\tau\mu\mathbf 1 .
$$

**8c. Herramienta 5.**

$$
\boxed{\ \boldsymbol x\mid\boldsymbol y,\theta\sim\textsf N_P\Big((\sigma^{-2}\mathbf I+\mathbf Q)^{-1}(\sigma^{-2}\boldsymbol y+\tau\mu\mathbf 1),\ (\sigma^{-2}\mathbf I+\mathbf Q)^{-1}\Big)\ }
$$

**8d. Filtro de Wiener.** En la base de vectores propios de $\mathbf L$, la
matriz $\sigma^{-2}\mathbf I+\mathbf Q$ es diagonal con entradas
$\sigma^{-2}+\tau+\lambda w_k$. La componente $k$ de la media es
$\frac{\sigma^{-2}\tilde y_k}{\sigma^{-2}+\tau+\lambda w_k}=g_k\tilde y_k$, con
$g_k=\frac1{1+\sigma^2\tau+\sigma^2\lambda w_k}$. La covarianza no depende de
$\boldsymbol y$.

### 2.10 Paso 9: verosimilitud marginal (base del DIC)

$\boldsymbol y=\boldsymbol x+\boldsymbol\varepsilon$ con $\boldsymbol x$ y
$\boldsymbol\varepsilon$ independientes y gaussianos, así que

$$
\boldsymbol y\mid\theta\sim\textsf N_P\big(\mu\mathbf 1,\ \mathbf Q^{-1}+\sigma^2\mathbf I\big),\qquad
\textsf{Var}(\tilde y_k\mid\theta)=\sigma^2+\frac1{\tau+\lambda w_k}.
$$

La posterior reparte la varianza de cada frecuencia entre ruido ($\sigma^2$) y
campo. En $w=8$, $\hat\sigma^2+1/(8\hat\lambda)=0.0029$, 0.0092 y 0.0377, frente
a $\sigma_0^2=0.0025$, 0.01 y 0.04: la suma se conserva, el reparto favorece al
campo.

### 2.11 Resultados posteriores

| $\sigma_0$ | $\textsf E(\lambda\mid y)$ [IC 95 %] | $\textsf E(\sigma^2\mid y)$ [IC 95 %] | $\sigma_0^2$ | $\textsf E(\tau\mid y)$ | $\Pr(\sigma^2<\sigma_0^2)$ |
|--:|:--|:--|--:|--:|--:|
| 0.05 | 46.80 [45.72, 47.90] | 0.00027 [0.00022, 0.00033] | 0.0025 | 0.0022 | 1 |
| 0.10 | 32.25 [30.38, 34.20] | 0.00529 [0.00479, 0.00579] | 0.0100 | 0.0025 | 1 |
| 0.20 | 27.35 [24.56, 30.15] | 0.03309 [0.03168, 0.03447] | 0.0400 | 0.0026 | 1 |

---

## 3. GMRF multivariado (imagen RGB)

### 3.1 Especificación

- $\boldsymbol x_i\in\mathbb R^3$ (R, G, B); $\boldsymbol x=(\boldsymbol x_1^\mathsf T,\dots,\boldsymbol x_P^\mathsf T)^\mathsf T\in\mathbb R^{3P}$.
- **Verosimilitud**: $\boldsymbol Y_i\mid\boldsymbol X_i,\mathbf\Sigma\overset{\text{ind}}{\sim}\textsf N_3(\boldsymbol X_i,\mathbf\Sigma)$.
- **Previa de la imagen**: $\boldsymbol x\sim\textsf N_{3P}(\mathbf 1_P\otimes\boldsymbol\mu,\mathbf Q^{-1})$, $\mathbf Q=(\mathbf I_P+\lambda\mathbf L)\otimes\mathbf\Omega$.
- **Previas**: $\mathbf\Sigma\sim\textsf{IW}_3(6,0.01\mathbf I)$,
  $\boldsymbol\mu\sim\textsf N_3(0.5\cdot\mathbf 1,0.25\mathbf I)$,
  $\mathbf\Omega\sim\textsf W_3(5,0.1\mathbf I)$, $\lambda\sim\textsf G(2,0.1)$.

### 3.2 Paso 1: determinante de $\mathbf Q$

Propiedad de Kronecker: si $\mathbf A$ es $n\times n$ y $\mathbf B$ es
$m\times m$, $|\mathbf A\otimes\mathbf B|=|\mathbf A|^m|\mathbf B|^n$. Con
$\mathbf A=\mathbf I_P+\lambda\mathbf L$ ($n=P$) y $\mathbf B=\mathbf\Omega$ ($m=3$):

$$
|\mathbf Q|=|\mathbf I+\lambda\mathbf L|^3\,|\mathbf\Omega|^P
\quad\Longrightarrow\quad
|\mathbf Q|^{1/2}=\prod_k(1+\lambda w_k)^{3/2}\cdot|\mathbf\Omega|^{P/2}.
$$

### 3.3 Paso 2: forma cuadrática de la previa

**2a. Por bloques.** Con $\boldsymbol u_i=\boldsymbol x_i-\boldsymbol\mu$, el
bloque $(i,j)$ de $\mathbf Q$ es $(\mathbf I+\lambda\mathbf L)_{ij}\mathbf\Omega$:

$$
\boldsymbol u^\mathsf T\mathbf Q\boldsymbol u=\sum_{i,j}(\mathbf I+\lambda\mathbf L)_{ij}\,\boldsymbol u_i^\mathsf T\mathbf\Omega\boldsymbol u_j
=\sum_i\boldsymbol u_i^\mathsf T\mathbf\Omega\boldsymbol u_i+\lambda\sum_{i,j}L_{ij}\,\boldsymbol u_i^\mathsf T\mathbf\Omega\boldsymbol u_j .
$$

**2b. El término de la Laplaciana.** Igual que en 2.2 (1c), con
$\boldsymbol u_i^\mathsf T\mathbf\Omega\boldsymbol u_j$ en lugar de $u_iu_j$:
$\sum_{i,j}L_{ij}\boldsymbol u_i^\mathsf T\mathbf\Omega\boldsymbol u_j=\sum_{i\sim j}(\boldsymbol u_i-\boldsymbol u_j)^\mathsf T\mathbf\Omega(\boldsymbol u_i-\boldsymbol u_j)$,
y $\boldsymbol u_i-\boldsymbol u_j=\boldsymbol x_i-\boldsymbol x_j$ ($\boldsymbol\mu$ se cancela).

**2c. Truco de la traza (herramienta 6).**

$$
\boldsymbol u^\mathsf T\mathbf Q\boldsymbol u=\operatorname{tr}(\mathbf\Omega\mathbf M),\qquad
\mathbf M=\underbrace{\sum_i(\boldsymbol x_i-\boldsymbol\mu)(\boldsymbol x_i-\boldsymbol\mu)^\mathsf T}_{\mathbf M_\mu}+\lambda\underbrace{\sum_{i\sim j}(\boldsymbol x_i-\boldsymbol x_j)(\boldsymbol x_i-\boldsymbol x_j)^\mathsf T}_{\mathbf M_d}.
$$

### 3.4 Paso 3: verosimilitud con el truco de la traza

Con $\boldsymbol r_i=\boldsymbol y_i-\boldsymbol x_i$ y $\mathbf R=\sum_i\boldsymbol r_i\boldsymbol r_i^\mathsf T$:

$$
p(\boldsymbol y\mid\boldsymbol x,\mathbf\Sigma)\propto\prod_i|\mathbf\Sigma|^{-1/2}e^{-\frac12\boldsymbol r_i^\mathsf T\mathbf\Sigma^{-1}\boldsymbol r_i}
=|\mathbf\Sigma|^{-P/2}\exp\Big\{-\tfrac12\operatorname{tr}(\mathbf\Sigma^{-1}\mathbf R)\Big\}.
$$

### 3.5 Paso 4: posterior conjunta

Previas como núcleos (tabla de la sección 0, con $p=3$):
$p(\mathbf\Sigma)\propto|\mathbf\Sigma|^{-(\nu_\varepsilon+4)/2}e^{-\frac12\operatorname{tr}(\mathbf S_\varepsilon\mathbf\Sigma^{-1})}$
y $p(\mathbf\Omega)\propto|\mathbf\Omega|^{(\nu_\Omega-4)/2}e^{-\frac12\operatorname{tr}(\mathbf S_\Omega^{-1}\mathbf\Omega)}$.

$$
\boxed{\ \begin{aligned}
p(\boldsymbol x,\boldsymbol\mu,\mathbf\Omega,\lambda,\mathbf\Sigma\mid\boldsymbol y)\ \propto\ &
|\mathbf\Sigma|^{-P/2}e^{-\frac12\operatorname{tr}(\mathbf\Sigma^{-1}\mathbf R)}
\cdot\prod_k(1+\lambda w_k)^{3/2}\,|\mathbf\Omega|^{P/2}e^{-\frac12\operatorname{tr}(\mathbf\Omega\mathbf M)}\\
&\cdot|\mathbf\Sigma|^{-\frac{\nu_\varepsilon+4}2}e^{-\frac12\operatorname{tr}(\mathbf S_\varepsilon\mathbf\Sigma^{-1})}
\cdot e^{-\frac12(\boldsymbol\mu-\boldsymbol m_\mu)^\mathsf T\mathbf V_\mu^{-1}(\boldsymbol\mu-\boldsymbol m_\mu)}\\
&\cdot|\mathbf\Omega|^{\frac{\nu_\Omega-4}2}e^{-\frac12\operatorname{tr}(\mathbf S_\Omega^{-1}\mathbf\Omega)}
\cdot\lambda^{a_\lambda-1}e^{-b_\lambda\lambda}
\end{aligned}\ }
$$

> **Verificación.** Coincide con el recuadro de `gmrf_rgb.qmd`. ✔

### 3.6 Paso 5: condicional completa de $\boldsymbol X_i$

**5a. Factores con $\boldsymbol x_i$.** El término $i$ de la verosimilitud y,
en la forma cuadrática, el bloque diagonal y los bloques con los vecinos.

**5b. Coeficientes, término por término.**

| Fuente | Parte cuadrática (matriz) | Parte lineal (vector) |
|:--|:--|:--|
| Verosimilitud $-\frac12(\boldsymbol y_i-\boldsymbol x_i)^\mathsf T\mathbf\Sigma^{-1}(\boldsymbol y_i-\boldsymbol x_i)$ | $\mathbf\Sigma^{-1}$ | $\mathbf\Sigma^{-1}\boldsymbol y_i$ |
| Previa, término $-\frac12(\boldsymbol x_i-\boldsymbol\mu)^\mathsf T\mathbf\Omega(\boldsymbol x_i-\boldsymbol\mu)$ | $\mathbf\Omega$ | $\mathbf\Omega\boldsymbol\mu$ |
| Previa, aristas $-\frac\lambda2\sum_{j\in N_i}(\boldsymbol x_i-\boldsymbol x_j)^\mathsf T\mathbf\Omega(\boldsymbol x_i-\boldsymbol x_j)$ | $\lambda d_i\mathbf\Omega$ | $\lambda\mathbf\Omega\sum_{j\in N_i}\boldsymbol x_j$ |

**5c. Sumar.** Matriz: $\boldsymbol\Lambda_i=\mathbf\Sigma^{-1}+(1+\lambda d_i)\mathbf\Omega$.
Vector: $\boldsymbol h_i=\mathbf\Sigma^{-1}\boldsymbol y_i+\mathbf\Omega\big(\boldsymbol\mu+\lambda\sum_{j\in N_i}\boldsymbol x_j\big)$.

**5d. Herramienta 5.**

$$
\boxed{\ \boldsymbol X_i\mid\text{resto}\sim\textsf N_3\big(\boldsymbol\Lambda_i^{-1}\boldsymbol h_i,\ \boldsymbol\Lambda_i^{-1}\big),\qquad
\boldsymbol\Lambda_i=\mathbf\Sigma^{-1}+(1+\lambda d_i)\mathbf\Omega,\qquad
\boldsymbol h_i=\mathbf\Sigma^{-1}\boldsymbol y_i+\mathbf\Omega\Big(\boldsymbol\mu+\lambda\sum_{j\in N_i}\boldsymbol x_j\Big)\ }
$$

**5e. Cómo se muestrea.** Con $\boldsymbol\Lambda_i=\mathbf R^\mathsf T\mathbf R$
(Cholesky): media $\boldsymbol\Lambda_i^{-1}\boldsymbol h_i$ y ruido
$\mathbf R^{-1}\boldsymbol z$, $\boldsymbol z\sim\textsf N_3(\mathbf 0,\mathbf I)$,
cuya covarianza es $\mathbf R^{-1}\mathbf R^{-\mathsf T}=\boldsymbol\Lambda_i^{-1}$.

> **Verificación.** `3.4.R`, `muestrear_X` (líneas 200–224):
> `Lam <- iSigma + (1 + lambda*g)*Omega` para $g\in\{2,3,4\}$;
> `H <- Y %*% iSigma + (mu + lambda*S) %*% Omega` (forma de filas de
> $\boldsymbol h_i^\mathsf T$); media `H %*% chol2inv(R)`; ruido
> `backsolve(R, z)` $=\mathbf R^{-1}\boldsymbol z$. Idéntico. ✔

### 3.7 Paso 6: condicional completa de $\mathbf\Sigma$

**6a. Factores con $\mathbf\Sigma$.** Verosimilitud y previa:

$$
p(\mathbf\Sigma\mid\text{resto})\propto|\mathbf\Sigma|^{-P/2}e^{-\frac12\operatorname{tr}(\mathbf R\mathbf\Sigma^{-1})}\cdot|\mathbf\Sigma|^{-\frac{\nu_\varepsilon+4}{2}}e^{-\frac12\operatorname{tr}(\mathbf S_\varepsilon\mathbf\Sigma^{-1})}.
$$

**6b. Sumar.** Potencia: $-\frac{(\nu_\varepsilon+P)+3+1}{2}$. Traza:
$-\frac12\operatorname{tr}\big((\mathbf S_\varepsilon+\mathbf R)\mathbf\Sigma^{-1}\big)$.

**6c. Reconocer el núcleo** de $\textsf{IW}_3(n,\mathbf S)$ con $n=\nu_\varepsilon+P$:

$$
\boxed{\ \mathbf\Sigma\mid\text{resto}\sim\textsf{IW}_3\Big(\nu_\varepsilon+P,\ \mathbf S_\varepsilon+\sum_i(\boldsymbol y_i-\boldsymbol x_i)(\boldsymbol y_i-\boldsymbol x_i)^\mathsf T\Big)\ }
$$

**6d. Momentos.** $\textsf E(\mathbf\Sigma\mid\cdot)=\frac{\mathbf S_\varepsilon+\mathbf R}{\nu_\varepsilon+P-4}\approx\mathbf R/P$:
la covarianza empírica de los residuos. Si el campo absorbe el ruido de brillo,
los residuos casi no tienen componente $(1,1,1)$, y aparecen covarianzas
negativas.

> **Verificación.** `3.4.R`, `muestrear_Sigma` (líneas 227–230):
> `riwishart(nu_eps + P, S_eps + crossprod(Y - X))`. Idéntico. ✔

### 3.8 Paso 7: condicional completa de $\boldsymbol\mu$

**7a. Factores con $\boldsymbol\mu$.** Solo $\mathbf M_\mu$ (el término espacial
no contiene $\boldsymbol\mu$, paso 2b) y la previa.

**7b. Coeficientes.**

| Término | Matriz cuadrática | Vector lineal |
|:--|:--|:--|
| $-\frac12\sum_i(\boldsymbol x_i-\boldsymbol\mu)^\mathsf T\mathbf\Omega(\boldsymbol x_i-\boldsymbol\mu)$ | $P\mathbf\Omega$ | $\mathbf\Omega\sum_i\boldsymbol x_i$ |
| $-\frac12(\boldsymbol\mu-\boldsymbol m_\mu)^\mathsf T\mathbf V_\mu^{-1}(\boldsymbol\mu-\boldsymbol m_\mu)$ | $\mathbf V_\mu^{-1}$ | $\mathbf V_\mu^{-1}\boldsymbol m_\mu$ |

**7c. Herramienta 5.**

$$
\boxed{\ \boldsymbol\mu\mid\text{resto}\sim\textsf N_3\big(\mathbf V_n\boldsymbol b_n,\ \mathbf V_n\big),\qquad
\mathbf V_n=(\mathbf V_\mu^{-1}+P\mathbf\Omega)^{-1},\qquad
\boldsymbol b_n=\mathbf V_\mu^{-1}\boldsymbol m_\mu+\mathbf\Omega\sum_i\boldsymbol x_i\ }
$$

La media es $\mathbf V_n\boldsymbol b_n$: **$\mathbf V_n$ aparece una sola vez**.

> **Verificación.** `3.4.R`, `muestrear_mu` (líneas 233–238):
> `Vn <- solve(iVmu + P*Omega)`, `mn <- Vn %*% (iVmu %*% m_mu + Omega %*% colSums(X))`,
> y devuelve `mn + t(chol(Vn)) %*% z`. Aquí `mn` **ya es la media**
> $\mathbf V_n\boldsymbol b_n$. El código es correcto. ✔
>
> **Discrepancia de escritura.** El encabezado de `3.4.R` y
> `explicacion_completa.qmd` escriben "$\textsf N_3(\mathbf V_n\boldsymbol m_n,\mathbf V_n)$
> con $\boldsymbol m_n=\mathbf V_n(\cdots)$". Leída literalmente, la media sería
> $\mathbf V_n^2(\cdots)$, lo cual es incorrecto. `gmrf_rgb.qmd` y `main.tex` lo
> escriben bien ($\boldsymbol m_n$ sin $\mathbf V_n$). ✱

### 3.9 Paso 8: condicional completa de $\mathbf\Omega$

**8a. Factores con $\mathbf\Omega$.** De $|\mathbf Q|^{1/2}$ sale
$|\mathbf\Omega|^{P/2}$; de la forma cuadrática,
$e^{-\frac12\operatorname{tr}(\mathbf\Omega\mathbf M)}$; y la previa Wishart:

$$
p(\mathbf\Omega\mid\text{resto})\propto|\mathbf\Omega|^{P/2}e^{-\frac12\operatorname{tr}(\mathbf\Omega\mathbf M)}\cdot|\mathbf\Omega|^{\frac{\nu_\Omega-4}{2}}e^{-\frac12\operatorname{tr}(\mathbf S_\Omega^{-1}\mathbf\Omega)}.
$$

**8b. Sumar.** Potencia: $\frac{(\nu_\Omega+P)-3-1}{2}$. Traza:
$-\frac12\operatorname{tr}\big((\mathbf S_\Omega^{-1}+\mathbf M)\mathbf\Omega\big)$
(se usó $\operatorname{tr}(\mathbf\Omega\mathbf M)=\operatorname{tr}(\mathbf M\mathbf\Omega)$).

**8c. Reconocer** $\textsf W_3(n,\mathbf V)$ con $\mathbf V^{-1}=\mathbf S_\Omega^{-1}+\mathbf M$:

$$
\boxed{\ \mathbf\Omega\mid\text{resto}\sim\textsf W_3\Big(\nu_\Omega+P,\ \big(\mathbf S_\Omega^{-1}+\mathbf M\big)^{-1}\Big),\qquad \mathbf M=\mathbf M_\mu+\lambda\mathbf M_d\ }
$$

**8d. Momentos.** $\textsf E(\mathbf\Omega\mid\cdot)=(\nu_\Omega+P)(\mathbf S_\Omega^{-1}+\mathbf M)^{-1}\approx(\mathbf M/P)^{-1}$.
Como $\mathbf M$ crece con $\lambda$, un $\lambda$ mayor implica un
$\mathbf\Omega$ menor.

> **Verificación.** `3.4.R`, `muestrear_Omega` (líneas 241–247):
> `Mm <- crossprod(X - mu) + lambda*crossprod(D)` con `D` las diferencias por
> arista (cada arista una vez), `V <- solve(solve(S_om) + Mm)`,
> `rwishart(nu_om + P, V)`. Idéntico. ✔

### 3.10 Paso 9: condicional completa de $\lambda$

**9a. Factores con $\lambda$.** $\prod_k(1+\lambda w_k)^{3/2}$, el término
$\lambda$ de $\operatorname{tr}(\mathbf\Omega\mathbf M)$ y la previa. Como
$\operatorname{tr}(\mathbf\Omega\lambda\mathbf M_d)=\lambda\sum_{i\sim j}(\boldsymbol x_i-\boldsymbol x_j)^\mathsf T\mathbf\Omega(\boldsymbol x_i-\boldsymbol x_j)=\lambda q$:

$$
\boxed{\ p(\lambda\mid\text{resto})\propto\lambda^{a_\lambda-1}e^{-b_\lambda\lambda}\prod_k(1+\lambda w_k)^{3/2}e^{-\frac\lambda2q},\qquad q=\sum_{i\sim j}(\boldsymbol x_i-\boldsymbol x_j)^\mathsf T\mathbf\Omega(\boldsymbol x_i-\boldsymbol x_j)\ }
$$

**9b. Aproximación.** Si $\lambda w_k\gg1$ para casi todo $k\ge1$:
$\lambda\mid\cdot\ \dot\sim\ \textsf G\big(a_\lambda+\tfrac{3(P-1)}2,\ b_\lambda+\tfrac q2\big)$.

**9c. MH en $\eta=\log\lambda$ (herramienta 7):**
$\log p(\eta)=a_\lambda\eta-b_\lambda e^\eta+\tfrac32\sum_k\log(1+e^\eta w_k)-\tfrac12e^\eta q$.

> **Verificación.** `3.4.R`, `paso_mh_lambda` (líneas 250–258):
> `lp <- a_l*eta - b_l*exp(eta) + 1.5*logdet - 0.5*exp(eta)*quad`, con
> `quad <- sum((D %*% Omega) * D)` $=q$. Idéntico a 9c. ✔
>
> **Discrepancia de escritura.** El encabezado de `3.4.R` y
> `explicacion_completa.qmd` escriben "$p(\lambda\mid\cdot)\propto\lambda^{a_\lambda}\cdots$".
> Esa es la densidad de $\log\lambda$; la de $\lambda$ lleva $a_\lambda-1$.
> `gmrf_rgb.qmd` y `main.tex` lo escriben bien. ✱

### 3.11 Paso 10: la cresta $(\lambda,\mathbf\Omega)$, consecuencia de 8d y 9b

- De 8d (si domina el término espacial): $\mathbf\Omega\approx P(\lambda\mathbf M_d)^{-1}$.
- De 9b: $\lambda\approx\frac{3P}{q}=\frac{3P}{\operatorname{tr}(\mathbf\Omega\mathbf M_d)}$.

Sustituyendo la primera en la segunda:
$\operatorname{tr}(\mathbf\Omega\mathbf M_d)\approx\operatorname{tr}\big(\tfrac P\lambda\mathbf I_3\big)=\tfrac{3P}{\lambda}$,
y entonces $\lambda\approx\frac{3P}{3P/\lambda}=\lambda$: **una identidad**. Las
dos condiciones se cumplen para cualquier $\lambda$ siempre que
$\lambda\mathbf\Omega\approx P\mathbf M_d^{-1}$. La posterior identifica el
producto $\lambda\mathbf\Omega$, no cada factor. Por eso el Gibbs se mueve
despacio a lo largo de esa curva ($n_{\text{eff}}(\lambda)=13$–26) y la previa de
$\lambda$ fija la posición ($\hat\lambda\approx300$–600).

### 3.12 Muestreo de Wishart y Wishart inversa

- **Wishart**: si $\boldsymbol z_1,\dots,\boldsymbol z_n\overset{\text{iid}}\sim\textsf N_p(\mathbf 0,\mathbf I)$,
  $\mathbf G=\sum_k\boldsymbol z_k\boldsymbol z_k^\mathsf T\sim\textsf W_p(n,\mathbf I)$.
  Con $\mathbf V=\mathbf R^\mathsf T\mathbf R$,
  $\mathbf R^\mathsf T\mathbf G\mathbf R=\sum_k(\mathbf R^\mathsf T\boldsymbol z_k)(\mathbf R^\mathsf T\boldsymbol z_k)^\mathsf T\sim\textsf W_p(n,\mathbf V)$,
  porque $\mathbf R^\mathsf T\boldsymbol z_k\sim\textsf N_p(\mathbf 0,\mathbf V)$.
- **Wishart inversa**: $\mathbf G^{-1}\sim\textsf{IW}_p(n,\mathbf I)$ y, con
  $\mathbf S=\mathbf R^\mathsf T\mathbf R$,
  $\mathbf R^\mathsf T\mathbf G^{-1}\mathbf R\sim\textsf{IW}_p(n,\mathbf S)$.

> **Verificación.** `3.4.R`, `rwishart` y `riwishart` (líneas 159–173)
> implementan exactamente esta construcción, con $n=\nu+P$ entero. ✔
>
> **Discrepancia de terminología.** `explicacion_completa.qmd` lo llama
> "descomposición de Bartlett". Bartlett es otro método (diagonal de $\chi^2$ y
> normales debajo de la diagonal); el código usa la construcción como suma de
> productos externos. Es igualmente exacta. `gmrf_rgb.qmd` lo describe bien;
> `main.tex` ya se corrigió. ✱

### 3.13 Verosimilitud marginal (base del DIC)

$$
\boldsymbol y\mid\theta\sim\textsf N_{3P}\big(\mathbf 1\otimes\boldsymbol\mu,\ \mathbf I\otimes\mathbf\Sigma+(\mathbf I+\lambda\mathbf L)^{-1}\otimes\mathbf\Omega^{-1}\big).
$$

En la base de $\mathbf L$, la frecuencia $k$ tiene covarianza
$\mathbf B_k=\mathbf\Sigma+(1+\lambda w_k)^{-1}\mathbf\Omega^{-1}$ ($3\times3$).
En la dirección de brillo, donde el campo varía mucho, el reparto favorece al
campo y $\mathbf\Sigma$ queda subestimado (valor propio 0.00027 frente a 0.01).

### 3.14 Resultados posteriores ($\sigma_0=0.10$)

| Parámetro | Media | Comentario |
|:--|--:|:--|
| $\mu_R,\mu_G,\mu_B$ | 0.556, 0.417, 0.379 | Las medias de la imagen |
| $\Sigma_{11},\Sigma_{22},\Sigma_{33}$ | 0.0048, 0.0064, 0.0054 | Real: 0.01 |
| $\Sigma_{21},\Sigma_{31},\Sigma_{32}$ | −0.0027, −0.0018, −0.0035 | Real: 0 |
| $\lambda$ | 509 [428, 635] | $n_{\text{eff}}=13$ |
| diag$(\lambda\mathbf\Omega)$ | ≈ (80, 332, 176) | Bien identificada |

---

## 4. Resumen de la verificación

**Lo que se calcula es correcto en los tres modelos.** Todas las condicionales
implementadas en `3.2.R`, `3.3.R` y `3.4.R` coinciden con las derivadas aquí,
incluidos los jacobianos de la escala logarítmica y la cancelación de $Z(\beta)$.

**Discrepancias de escritura (no afectan los resultados):**

| # | Dónde | Qué dice | Qué debería decir |
|:--|:--|:--|:--|
| 1 | `explicacion_completa.qmd` (condicionales del 3.4) y encabezado de `3.4.R` | $\boldsymbol\mu\sim\textsf N_3(\mathbf V_n\boldsymbol m_n,\mathbf V_n)$ con $\boldsymbol m_n=\mathbf V_n(\cdots)$ ($\mathbf V_n$ dos veces) | $\boldsymbol m_n=\mathbf V_\mu^{-1}\boldsymbol m_\mu+\mathbf\Omega\sum_i\boldsymbol x_i$ |
| 2 | `explicacion_completa.qmd` y encabezado de `3.3.R` | $p(\tau,\lambda\mid\cdot)\propto\tau^{a_\tau}\lambda^{a_\lambda}\cdots$ | $\tau^{a_\tau-1}\lambda^{a_\lambda-1}$ (o aclarar que es la densidad de $\log\tau,\log\lambda$) |
| 3 | `explicacion_completa.qmd` y encabezado de `3.4.R` | $p(\lambda\mid\cdot)\propto\lambda^{a_\lambda}\cdots$ | $\lambda^{a_\lambda-1}$ (o aclarar la escala log) |
| 4 | `explicacion_completa.qmd` (3.3) | "$\lvert\mathbf Q\rvert$ crece como $\lambda^{(P-1)/2}$" | $\lvert\mathbf Q\rvert^{1/2}$ (corregido en `main.tex`) |
| 5 | `explicacion_completa.qmd` | "Descomposición de Bartlett" | Construcción como suma de productos externos (corregido en `main.tex`) |
| 6 | Comentario en `3.3.R` y `explicacion_completa.qmd` | Covarianza de la propuesta "normalizada a traza 1" | Normalizada a diagonal promedio 1 (traza 2); corregido en `main.tex` |

`ising.qmd`, `gmrf_grises.qmd` y `gmrf_rgb.qmd` no tienen ninguna de estas
discrepancias.
