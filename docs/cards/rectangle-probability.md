---
id: 01a2ac62-8fde-7dd5-b81e-5b94bb56335a
key: rectangle-probability
title: 多元常態與多元 t 的矩形機率
implementation:
  package: StatSwiftDistributions
  api: EllipticalDistribution.rectangleProbability(lower:upper:absoluteTolerance:relativeTolerance:maximumEvaluations:seed:)
  source: Sources/StatSwiftDistributions/Multivariate/RectangleProbability.swift
  test: Tests/StatSwiftDistributionsTests/Vectors/RectangleProbabilityTests.swift
  test_name: lattice
references:
- Genz（1992），Numerical computation of multivariate normal probabilities，Journal of Computational and Graphical Statistics，1，141–149。
- Genz 與 Bretz（2002），Comparison of methods for the computation of multivariate t probabilities，Journal of Computational and Graphical Statistics，11，950–971。
- Wichura（1988），Algorithm AS 241，The percentage points of the normal distribution，Applied Statistics，37，477–484。
formula_cards: []
---

# 多元常態與多元 t 的矩形機率

## 問題和適用條件

多個相關的常態或 t 變數同時落在各自的上下界之間，機率是多少？同時信賴區間、多端點檢定力、多題閾值模型與群集序貫設計都會用到。

平均向量、尺度矩陣與自由度須為已知，矩陣須正定。各座標的上下界可為正負無窮。參數由資料估計時，結果沒有包含估計的不確定性。

## 統計規則

常態的計算對象為

$$P(a\le X\le b),\qquad X\sim N_d(\mu,\Sigma).$$

多元 t 的所有座標共用同一個尺度變數，

$$X=\mu+Z/S,\qquad Z\sim N_d(0,\Sigma),\quad S=\sqrt{\chi^2_\nu/\nu},$$

$$P(a\le X\le b)=E\left[P\{S(a-\mu)\le Z\le S(b-\mu)\mid S\}\right].$$

$\Sigma$ 對 t 是尺度矩陣，ν > 2 時共變異數為 $\nu\Sigma/(\nu-2)$。

兩側皆無界的座標先移除。剩下的維度決定算法：

| 有界座標 | 算法 | `method` |
| --- | --- | --- |
| 1 | 一維尾機率 | `univariate` |
| 常態 2–3，t 2 | 依條件分配逐層求積 | `quadrature` |
| 其餘 | Genz 條件化與隨機平移格點 | `lattice` |

格點法把 $d$ 維機率改寫成單位立方體上的平均：第 i 個座標在前面座標給定下的條件機率相乘，座標則由條件分配的均勻變數產生。條件機率較小的座標排在前面。12 組獨立平移的平均為估計值，3.5 倍標準誤為 `errorEstimate`。

`errorEstimate` 是誤差的估計，實際誤差可能超過它。求值次數用完仍未達容許差時，`converged` 為 `false`，估計值仍會傳回。

## 使用範例

```swift
import StatSwiftDistributions
let law = try EllipticalDistribution.normal(
    mean: [0, 0, 0],
    covariance: [[1, 0.6, 0.3], [0.6, 1, 0.7], [0.3, 0.7, 1]]
)
let r = try law.rectangleProbability(
    lower: [-1.96, -1.96, -1.96], upper: [1.96, 1.96, 1.96]
)
print(r.value, r.errorEstimate, r.converged)   // 三個相關檢定同時不拒絕的機率
```

同樣的種子與參數得到同樣的結果。預設絕對容許差為 10⁻⁵，求值上限為 5,000,000 次。二十維可能需要數秒，或在上限內達不到容許差。機率很小時請設定 `relativeTolerance`，否則絕對容許差可能大於機率本身。

維度不符、下界大於上界或界限為 NaN 時擲出 `ProbabilityError.invalidObservation`。矩陣不正定時，建立分配就會擲出 `ProbabilityError.invalidParameter`。

## 驗證依據

- 五、十、二十維對照[固定節點的馬可夫鏈積分](../../Validation/references/rectangle_probability.py)，差距都在回報的誤差內。
- 二、三維對照同一程式，另用 R mvtnorm 的 `TVPACK` 核對。
- 相關皆為 1/2 的 k 維象限機率為 1/(k+1)，三維象限對照反正弦公式。
- 平移、尺度、座標順序、分割矩形與自由度增大時的常態極限。

[實作](../../Sources/StatSwiftDistributions/Multivariate/RectangleProbability.swift) · [測試](../../Tests/StatSwiftDistributionsTests/Vectors/RectangleProbabilityTests.swift)
