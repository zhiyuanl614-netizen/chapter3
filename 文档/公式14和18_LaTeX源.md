# 式（14）与式（18）的 LaTeX 源

本文件记录当前手稿中这两式及其文字定义的权重；Word 中对应公式保留为可编辑 OMML。权重为文本中定义的简写，不另占公式编号。其他公式的 LaTeX 源未在本次重建，不能据此声称已核对其他公式的源文件。

```latex
w_k^- = \frac{\Delta t_k + \Delta t_s}{2},\qquad
w_k^+ = \frac{\Delta t_k - \Delta t_s}{2},\qquad
\Delta t_s = 1\ \mathrm{s}.
```

## 式（14）

```latex
\begin{aligned}
\min\; J &= c_{\mathrm{shed}}\,\mathrm{ENS}
 + \rho \sum_i \tilde{c}_i E_i,\\
\mathrm{ENS} &= \frac{1}{3600}\sum_{k=0}^{K-1}
 \sum_n\left(w_k^-s_{n,k}+w_k^+s_{n,k+1}\right),\qquad
E_i = \frac{1}{3600}\sum_{k=0}^{K-1}
 \left(w_k^-P_{i,k}+w_k^+P_{i,k+1}\right).
\end{aligned}
```

## 式（18）

```latex
\begin{aligned}
\tilde{q}_{\mathrm{loss}}(P_{F,k}) &= a+b\,P_{F,k},\\
\sum_{k=k_a}^{K_{\mathrm{stop}}-1}
\left(w_k^-\tilde{q}_{\mathrm{loss}}(P_{F,k})
+w_k^+\tilde{q}_{\mathrm{loss}}(P_{F,k+1})\right)
&\leq V(t_a)-V_{\mathrm{prot}},\\
P_{F,k}&=0\qquad(\forall\,t_k\geq t_{\mathrm{stop}}),
\quad t_{\mathrm{stop}}<T.
\end{aligned}
```

注意：代码仅在计划关停早于仿真终点 T 时，对该时刻及以后节点施加受影响机组输出为零的边界；终点恰为 T 的情形不强制末端节点为零。
