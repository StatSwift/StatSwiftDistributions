# 大自由度的 t、F 與貝他尾機率

[中央 t 分配方法卡](https://github.com/usl-stat/USL-lean/blob/5b35a94bb3a51458638396734bfa54c126c70c37/library/methods/01a291b1-a264-770e-a36f-80ec29b20cde.yaml)的統計定義不變。本頁說明 `ContinuousDistribution.tails(at:)` 與 `quantile(_:upperTail:)` 使用的數值計算。

## 失準原因

對正的標準化觀測 $z$，自由度為 $\nu$ 的上尾是 $I_x(\nu/2,1/2)/2$，其中 $x=\nu/(\nu+z^2)$。當 $\nu$ 很大，$x$ 可能捨入為 1。即使小側 $y=1-x$ 已由對數比值分開計算，從捨入後的 $x$ 重建小側仍會失去有效數字。這也影響同一套連分數的 F 分配和形狀相差很大的貝他分配。

以 $z=1.96$、$\nu=10^{15}$ 為例，舊版雙尾機率約 0.0510596，獨立積分約 0.0499958。此例在 5% 水準下會得到不同判定。若曾用極大自由度或高度不對稱的形狀參數算尾機率或反分位數，請用新版重新核對臨界值附近的結果。

## 計算

沿用 [DLMF 8.17.22–23](https://dlmf.nist.gov/8.17#v) 的係數 $d_i$ 和對稱關係。先依大小決定是否對調兩尾，以下的 $a,b,x,y$ 均指對調之後的參數。在 $x\geq 7/8$ 且 $a\geq16$ 的區域，直接使用另一側的資訊，取奇數階的收斂分數。令 $s=a+2k$、$\delta=(a+b)y-b$，第一項及後續分母分別為

$$1+d_1=\frac{\delta+1}{a+1},\qquad
1+d_{2k}+d_{2k+1}=\frac{\delta+1+2k+2kx(b-k)/(s-1)}{s+1}.$$

第 $k$ 個分子為 $-d_{2k-1}d_{2k}$。每個分母乘 $a/\sqrt{\max(1,b)}$，分子乘該因子的平方，最後在對數尺度消掉縮放。中間的乘積拆成比值，避免直接建立 $a^2$。這是同一連分數的等價變形，沒有以常態分配替代有限自由度的 t 分配。

## 重現

在套件根目錄執行。Python 需要 mpmath，僅供重新計算參考值。

```sh
swift test --filter LargeShapeTests
swift run --package-path Validation -c release LargeShapeProbe > large-shape.tsv
python3 Validation/large_shape.py large-shape.tsv
```

[回歸測試](../Tests/StatSwiftDistributionsTests/LargeShapeTests.swift)比對中央 t 的上下尾、位置與尺度、反分位數、遠尾及分支切換，另以 $T_\nu^2\sim F_{1,\nu}$ 與 $I_x(a,2)=x^a[1+a(1-x)]$ 獨立檢查。貝他恆等式以實際傳入的二進位 $x$ 計算。

[高精度核對](../Validation/large_shape.py)採 85 位十進位工作精度積分。6 組自由度各檢查 9 處對數上尾與 1 個 0.975 分位數。對數尾的絕對容許差為 $2\times10^{-13}\max(1,|\log p|)$，分位數的絕對容許差為 $2\times10^{-13}$。這些是所列案例的驗收條件，沒有推論到所有可表示的形狀參數。
