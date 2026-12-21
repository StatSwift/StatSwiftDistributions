---
id: 01a29715-429e-73d3-b101-ea9b1aed0c2d
key: affine-law
title: 連續與整數分配的平移縮放
implementation:
  package: StatSwiftDistributions
  api: AffineContinuous.init
  source: Sources/StatSwiftDistributions/Composite/Affine.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: compositeLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§3.5、例 4.2.4。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 5.2.C。ISBN 0-534-39942-8。
formula_cards: []
---

# 連續與整數分配的平移縮放

## 問題和適用條件

將隨機變數平移與縮放後，如何保留支撐集和左右尾方向？

## 統計規則

令 $Y=a+bX$，b 非零。連續密度為 $f_X((y-a)/b)/|b|$。負尺度時交換兩尾。整數模型只在可反解成整數的格點上有質量。

連續與整數模型使用不同入口。整數反射時要區分嚴格與含端點的界限。原本未定義的動差不會因平移變成有限值。

## 使用範例

```swift
import StatSwiftDistributions
let d = try AffineContinuous(ContinuousDistribution.exponential(rate:3),location:2,scale:-2)
let k = try AffineInteger(FiniteDiscreteDistribution.bernoulli(probability:0.4),location:3,scale:4)
print(try d.cdf(0),try k.probability(of:4))
```

## 驗證依據

負尺度指數分配的左尾以原上尾核對。縮放後整數分配的兩個有效格點為 3、7。

[實作](../../Sources/StatSwiftDistributions/Composite/Affine.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
