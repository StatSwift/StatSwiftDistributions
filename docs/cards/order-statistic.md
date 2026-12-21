---
id: 01a29715-429f-777a-a78f-2ad0ebfd7995
key: order-statistic
title: 獨立樣本的第 k 小值
implementation:
  package: StatSwiftDistributions
  api: ContinuousOrderStatistic.init
  source: Sources/StatSwiftDistributions/Composite/OrderStatistics.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: compositeLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§5.4。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，§3.7。ISBN 0-534-39942-8。
formula_cards: []
---

# 獨立樣本的第 k 小值

## 問題和適用條件

從同一母體抽取 n 筆後，第 k 個次序統計量的分配為何？

## 統計規則

$P(X_{(k)}\le x)=P(\mathrm{Bin}(n,F(x))\ge k)$。對連續母體，經 F 轉換後為 Beta(k,n+1−k)。

名次從 1 起算。連續版可求密度。整數樣本使用 IntegerOrderStatistic 保留跳點與並列。

## 使用範例

```swift
import StatSwiftDistributions
let median = try ContinuousOrderStatistic(ContinuousDistribution.uniform(),rank:2,sampleSize:3)
print(try median.cdf(0.25),try median.density(at:0.5))
```

## 驗證依據

三筆均勻樣本中位數服從 Beta(2,2)，核對四分之一處的累積率及正中間密度。

[實作](../../Sources/StatSwiftDistributions/Composite/OrderStatistics.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
