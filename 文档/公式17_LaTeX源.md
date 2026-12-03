# 式（17）LaTeX 源

与当前手稿式（17）的数学内容对应。`\mathcal H` 为健康机组集合，`RU_i` 单位为 MW/min，`\Delta t_k` 单位为 s。受影响机组 F 在 LP 中采用额定出力上限；背压能力在后续物理回放中检查。

```latex
\begin{aligned}
0 &\le P_{i,k}\le P_i^{\max},\qquad
0\le P_{i,k}-P_{i,k-1}\le RU_i\frac{\Delta t_k}{60}
\qquad (\forall\, i\in\mathcal H),\\
0 &\le P_{F,k}\le P_F^{\max},\qquad
P_{F,k}\le P_{F,k-1}.
\end{aligned}
```

在计划停机时刻（若其早于仿真终点）及之后，受影响机组上限另外设为零，见式（18）及正文。
