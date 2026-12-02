# Single-edge thresholds for subset sums of edge weights

For all integers \(k\ge2\) and \(n\ge9k\), the sharp fourth-to-squared-second moment ratio for \(k\)-subsets of \(K_n\) is \(1/\binom{n-2}{k-2}\). Among real weightings of positive second moment, precisely the single-edge weightings are extremal. The companion theorem determines the exact global single-edge threshold for each of \(k=4,\ldots,12\).

| Result | English | 中文 |
|---|---|---|
| Uniform linear range | [Proof](uniform-linear-single-edge-en.md) | [任意子集大小的统一线性单边界](任意子集大小的统一线性单边界.md) |
| Nine exact thresholds | [Proof](single-edge-lifting-en.md) | [九种子集大小的单边锐阈值](九种子集大小的单边锐阈值.md) |
| Triangle threshold used for \(k=3\) | [Proof](triple-threshold-en.md) | [三角形单边最优阈值](三角形单边最优阈值.md) |

Run the three exact checkers with standard Python 3 and assertions enabled.

~~~sh
python verify_triple_threshold.py
python verify_single_edge_lift.py
python verify_linear_wedge.py
~~~

The two primary certificates contain 63 rational Gram matrices for the nine thresholds and 45 universal overlap kernels for the linear range. The accompanying Python scripts verify identities, matrix signs and all 401 strict witnesses for the smaller finite parameters. The written arguments justify lifting those finite facts to all indicated integers. [Original question](https://mathoverflow.net/questions/506044)

An independent checker verifies the identities by polarization, reconstructs the 71-class quotient from direct enumeration on 8 to 12 vertices, and tests the universal certificate on a translated interpolation grid. It checks each of the 225 small matrices by its characteristic polynomial. Run `python audit_thresholds.py` with Python 3.11 or later and SymPy 1.14.0. [Independent checker](audit_thresholds.py) · [GitHub verification runs](https://github.com/qingzhumengxiao/mckay-single-edge-thresholds-fourth-moments-mo506044/actions/workflows/verify.yml)

This manuscript covers the stated ranges of Brendan McKay's problem. The companion paper determines every sharp constant for triangles. The papers cite the previous results of Jianxiang21, bobjones523, holoiii and others where used. Prepared in an OpenAI Codex research session for qingzhumengxiao. [Companion paper](https://github.com/qingzhumengxiao/mckay-triangle-edge-sums-sharp-fourth-moments-mo506044)
