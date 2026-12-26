# Geometry of the worst-case problems (bias bound LP and CI limit SOCP)

Toy illustrations of the optimization problems solved in `wc_gen.R`. The real problems have
$NK+N+1$ variables $x=(r,w,s)$; the pictures project them onto three linear summaries, so the
shapes are schematic, but the geometry (convex set, linear objective, optimum on the boundary)
is the same.

## Standard conic form

All problems are written as

$$\min_x\ c^\top x \quad\text{s.t.}\quad Ax=b,\qquad h-Gx\in\mathbb R^l_+\times\mathcal Q^4 ,$$

with $r_{ik}=\tilde p_{ik}/\tilde p_i$, $w_i=1/\tilde p_i$ and $s$ the standard deviation.

| Block | Content | Code (`.wc_conic()`) |
|---|---|---|
| $Ax=b$ | (C2): $K^{-1}\sum_k r_{ik}=1$ for each study | equality block `A`, `b` |
| $h-Gx\in\mathbb R^l_+$ | (C1): $0\le r_{ik}\le w_i$, $w_i\ge1$; (C3#): $N^{-1}\sum_i w_i\le 1/p$; (C4): $w_i\le w_{i+1}$; $s\ge0$ | rows (1)–(6) of `G`, `h` |
| $\mathcal Q^4$ | $\lVert(2s,\,2\bar u,\,\bar v-1)\rVert_2\le\bar v+1 \iff s^2+\bar u^2\le\bar v$ | cone rows, only when `with_cone = TRUE` |
| objective | LP: $\pm\bar u$ (bias bounds); SOCP: $\pm\bar u-\kappa s$, $\kappa=z_{\alpha/2}/\sqrt N$ (CI limits) | `cobj` |

$\bar u$ and $\bar v$ are linear in $r$, so every constraint except the single cone is linear.

## 1. Bias bound: a linear program

![Bias bound LP](wc_lp_3d.png)

Axes: $\bar u$ (the objective), $\bar v$, and the mean weight $\bar w=N^{-1}\sum_i w_i$.

- The grey solid is the set allowed by (C1), (C2), (C4). Its apex at $\bar w=1$ is no selection
  (all $\tilde p_i=1$), where $\bar u=0$.
- (C3#) is the plane $\bar w=1/p$; the feasible set $\mathcal F_p$ (teal) is the part at or below it,
  because (C3#) is the inequality $N^{-1}\sum_i w_i\le 1/p$.
- The objective $\pm\bar u$ is linear, so the minimum and maximum are vertices of $\mathcal F_p$,
  here on the slice $\bar w=1/p$. In this toy, $p=0.6$ gives $\min\bar u=-0.30$ and $\max\bar u=0.30$.
- Lowering $p$ raises the plane; the sets are nested, so the bias range only widens. At $p=1$ the
  feasible set is the apex and the bias is 0.
- Imposing (C3#) with equality gives the same optimal values (Proposition 2(d)), because the
  objective depends on $r$ only and $N^{-1}\sum_i w_i$ can be raised to $1/p$ without changing $r$.

## 2. CI limit: a second-order cone program

![CI limit SOCP](wc_socp_3d.png)

Axes: $\bar u$, $\bar v$ and $s$.

- The linear constraints map to a convex polygon in $(\bar u,\bar v)$ (outline on the floor).
- The cone $s^2+\bar u^2\le\bar v$ is the region under the surface $s=\sqrt{\bar v-\bar u^2}$:
  grey everywhere, teal over the polygon. The feasible set is the solid between the polygon and
  the teal cap.
- The bias-bound LP ignores $s$; its optimum is a polygon vertex at $s=0$ (purple square).
- The CI limit minimizes $\bar u-\kappa s$; its optimum (orange point) is where the level plane
  (orange) first touches the feasible set, on the cap. In this toy, $\kappa=0.6$ gives the optimum at
  $(\bar u,\bar v,s)=(-0.60,1.40,1.02)$, above the LP vertex.
- Because the set is convex and the objective linear, this contact point is the global optimum,
  which is why the solver's answer is exact (Proposition 2). As $\kappa\to0$ the CI problem reduces
  to the bias-bound LP.

The pictures use the unconditional variance $s^2\le\bar v-\bar u^2$; with
`variance = "conditional"` the cap changes shape slightly but the geometry is the same.

*Figures: toy polygon and polytope chosen for illustration, not computed from data.*
