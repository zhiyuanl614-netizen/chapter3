# 式（6）与式（7）的 LaTeX 源

下列表达与当前 Word 中对应可编辑公式的数学内容一致；正文另行定义 `x_eff = max(x,10^{-9})`（正流量时）。

## 式（6）

```latex
\begin{aligned}
E &= \frac{\phi_E\,\max(Q_{\mathrm{water}},0)\times 10^6}
 {\rho_w\,L_v(T_{\mathrm{in}})},\qquad
D=\delta\,Q_{\mathrm{cw}},\qquad
B=\max\left\{\frac{E}{\mathrm{CoC}-1}-D,\,0\right\},\\
q_{\mathrm{loss}}&=E+B+D.
\end{aligned}
```

## 式（7）

```latex
NTU=NTU_{\mathrm{design}}\,C_t
\left(\frac{r_{\mathrm{air}}}{x_{\mathrm{eff}}}\right)^m,\qquad
\varepsilon_T=\min\left(0.999,1-e^{-NTU}\right),\qquad
T_{\mathrm{target}}=T_{\mathrm{wb}}+
R_T\frac{1-\varepsilon_T}{\varepsilon_T}.
```

零流量或非负水侧热流为零时的单独分支见第 3.4 节正文；不直接把零代入上述式中的除法。
