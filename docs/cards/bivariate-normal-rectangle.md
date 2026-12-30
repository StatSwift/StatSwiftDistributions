---
id: 01a2c441-3051-7691-bbf2-35858fcad9da
key: bivariate-normal-rectangle
title: 二元標準常態的對數矩形機率與梯度
implementation:
  package: StatSwiftDistributions
  api: BivariateNormalRectangle.init(lower:upper:correlation:)
  source: Sources/StatSwiftDistributions/Multivariate/BivariateNormalRectangle.swift
  test: Tests/StatSwiftDistributionsTests/OrdinalLikelihoodTests.swift
  test_name: reference
other_implementations:
- package: StatSwiftDistributions
  api: BivariateNormalRectangle.table(rowThresholds:columnThresholds:correlation:)
  source: Sources/StatSwiftDistributions/Multivariate/BivariateNormalRectangle.swift
  test: Tests/StatSwiftDistributionsTests/OrdinalLikelihoodTests.swift
  test_name: ordinalTable
references:
- Plackett（1954），A reduction formula for normal multivariate integrals，Biometrika，41，351–360。
formula_cards: []
---

# 二元標準常態的對數矩形機率與梯度

## 問題和適用條件

兩道序位題各有若干個閾值。假設潛在反應服從二元標準常態，相關係數 ρ 滿足 −1 < ρ < 1。每格是兩個潛在反應分別落在指定區間的機率。上下界可無窮大，零寬度區間的對數梯度未定義，因此不接受。

## 統計規則

設兩個區間為 (a,b] 與 (c,d]，令 s = √((1−ρ)(1+ρ))。給定 X = x，Y 的條件分配為常態，平均 ρx、標準差 s。以 φ、Φ 表示標準常態密度及累積分配函數，定義

$$g(x;c,d)=φ(x) [Φ((d-ρx)/s)-Φ((c-ρx)/s)], \qquad P=\int_a^b g(x;c,d) dx.$$

對 a 與 b 的對數梯度依序為 −g(a;c,d)/P 與 g(b;c,d)/P。對 c 與 d 的梯度交換兩軸即得。設 f 為二元常態密度，Plackett 恆等式給出

$$\frac{∂\log P}{∂ρ}=[f(a,c)-f(a,d)-f(b,c)+f(b,d)]/P.$$

程式以較窄區間為積分軸，從矩形內聯合密度最高點的座標向兩側分段求積，扣掉該處的對數被積函數後再加回。以 7/15 點 Gauss–Kronrod 公式估計誤差，最多 8,192 個子區間、遞迴深度 30。從基準點向兩側最多積分 14 個標準差，遠端對數值低於基準 48 時會縮短區間。這些是數值截尾與細分準則，無嚴格誤差保證。兩個界限很近時用密度積分展開，角落密度的差分以 expm1 重排。若精度不足以區分閾值、求積未收斂或導數超出可表示範圍，會擲出錯誤。

## 使用範例

```swift
import StatSwiftDistributions

let table = try BivariateNormalRectangle.table(
    rowThresholds: [-0.4, 0.8], columnThresholds: [0], correlation: 0.6
)
let cell = table[1][0]
print(cell.logProbability, cell.lowerGradient, cell.upperGradient, cell.correlationGradient)
```

只需給有限且遞增的內部閾值。傳入 m 與 n 個閾值會產生 (m+1) × (n+1) 格，上限一百萬格。梯度陣列的第 0、1 項各對應列、欄。某個閾值同時是前一格的上界與下一格的下界，組合整張表的概似梯度時兩項都要乘上格次數後相加。請直接使用 logProbability，普通機率可能下溢。

## 驗證依據

[測試](../../Tests/StatSwiftDistributionsTests/OrdinalLikelihoodTests.swift)包含 [60 位數 mpmath 條件常態積分](../../Validation/references/ordinal_rectangle.py)、反餘弦象限公式、有限差分、整表邊際與導數守恆。ρ = 0.45，區間 (39,40]、(35,36] 的對數機率約 −959.5967837741467。此時 Double 的普通機率會下溢為 0。
