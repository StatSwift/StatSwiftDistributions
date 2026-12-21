---
id: 01a29715-429e-73d2-9652-2ffc04d60cb0
key: neyman-type-a-law
title: Neyman A 型複合卜瓦松
implementation:
  package: StatSwiftDistributions
  api: CompoundCountDistribution.neymanTypeA
  source: Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: countLaws
references:
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 4.5.H。ISBN 0-534-39942-8。
formula_cards: []
---

# Neyman A 型複合卜瓦松

## 問題和適用條件

初層項目數與每個項目的產量都服從卜瓦松時，總產量是什麼分配？

## 統計規則

初層率 λ，單項產出平均 μ。總數的機率母函數為 $\exp(\lambda(\exp(\mu(z-1))-1))$。均值為 λμ，變異數為 λμ(1+μ)。

兩層參數的意義不同。給定項目數後各項產出獨立。零總數也可能來自非零的初層數。

## 使用範例

```swift
import StatSwiftDistributions
let d = CompoundCountDistribution.neymanTypeA(rate:3,clusterMean:2)
print(try d.probability(of:0),try d.moments())
```

## 驗證依據

代入 (3,2) 時零機率對數為 3(exp(−2)−1)，變異數為 18。

[實作](../../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
