---
id: 01a29715-429f-777b-8fe7-07b00d1addd6
key: maxwell-law
title: Maxwell 速率分配
implementation:
  package: StatSwiftDistributions
  api: PositiveDistribution.maxwell
  source: Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: additionalLaws
references:
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 4.1.1.A。ISBN 0-534-39942-8。
formula_cards: []
---

# Maxwell 速率分配

## 問題和適用條件

三個獨立、零平均且同尺度的常態分量，其向量長度如何分配？

## 統計規則

長度等於尺度 s 乘上自由度 3 的卡變數，因此平方的期望為 $3s^2$。

尺度是單一分量的標準差，須為正。若三分量不同尺度、相關或具有非零均值，不能直接套用。

## 使用範例

```swift
import StatSwiftDistributions
let d = PositiveDistribution.maxwell(scale:2)
print(try d.moments(),try d.cdf(3))
```

## 驗證依據

以平均平方加變異數驗算尺度 2 時長度平方的期望為 12。

[實作](../../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
