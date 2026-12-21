---
id: 01a29715-42a1-726e-8b41-c7701aa30316
key: poisson-inversion-table
title: 卜瓦松反演表的建立與重用
implementation:
  package: StatSwiftDistributions
  api: PoissonInversionTable.sample
  source: Sources/StatSwiftDistributions/RandomGeneration/PoissonGeneration.swift
  test: Tests/StatSwiftDistributionsTests/RandomGeneration/PoissonInversionTests.swift
  test_name: preparedPoisson
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，例 5.6.6。ISBN 0-534-24312-6。
- Robert 與 Casella（2004），Monte Carlo Statistical Methods，第 2 版，習題 2.12。
formula_cards: []
---

# 卜瓦松反演表的建立與重用

## 問題和適用條件

重複抽取同率的卜瓦松計數時，如何省去反覆建立機率表的時間？

## 統計規則

從眾數的相對質量 1 開始，利用 $p_{k-1}/p_k=k/\lambda$ 和 $p_{k+1}/p_k=\lambda/(k+1)$ 往兩側遞推。下一項與幾何尾和界小到足以忽略時停止，正規化後以二分搜尋反演。

適用於本套件的均勻亂數格點。每側略去的相對總質量界為 2⁻⁶⁰，沒有把表外的統計尾端機率當成零。完整尾端、分位數或極大率應使用對應的分配或其他生成方法。零率不消耗亂數。超出工作量上限直接回報。

## 使用範例

```swift
import StatSwiftDistributions
let table = try PoissonInversionTable(rate:18.69)
var rng = SimulationRNG(seed:566)
print(table.retainedRange,(0..<13).map { _ in table.sample(using:&rng) })
```

## 驗證依據

八組率逐項比對單次反演、固定亂數流和分位數。另以 65,000 筆的完整結果及下一個亂數核對舊版，見 [可執行比較](../../Validation/PoissonComparison.swift)。

[實作](../../Sources/StatSwiftDistributions/RandomGeneration/PoissonGeneration.swift) · [測試](../../Tests/StatSwiftDistributionsTests/RandomGeneration/PoissonInversionTests.swift)
