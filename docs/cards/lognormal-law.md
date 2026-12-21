---
id: 01a29715-4297-74b5-9d23-6f780aca5560
key: lognormal-law
title: 對數常態分配
implementation:
  package: StatSwiftDistributions
  api: ContinuousDistribution.logNormal
  source: Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: continuousLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§2.1。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 5.3.G。ISBN 0-534-39942-8。
formula_cards: []
---

# 對數常態分配

## 問題和適用條件

已知正值量的自然對數服從常態，如何求原尺度的平均和中位數？

## 統計規則

若 $\log X\sim N(\mu,s^2)$，則中位數為 $\exp(\mu)$，平均為 $\exp(\mu+s^2/2)$。累積機率用對數尺度的常態累積函數。

輸入的是自然對數的平均與標準差。原尺度平均和中位數一般不同。

## 使用範例

```swift
import StatSwiftDistributions
let d = ContinuousDistribution.logNormal(logMean:1,logSD:0.5)
print(try d.quantile(0.5),try d.moments())
```

## 驗證依據

對數平均 1、對數標準差 1/2 時原尺度中位數 e，均值 exp(1.125)。

[實作](../../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
