---
id: 01a29715-429b-741b-b523-7767a894b170
key: geometric-law
title: 幾何分配的失敗次數
implementation:
  package: StatSwiftDistributions
  api: DiscreteDistribution.geometric
  source: Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: countLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§3.2。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 4.1.B。ISBN 0-534-39942-8。
formula_cards: []
---

# 幾何分配的失敗次數

## 問題和適用條件

每次命中率固定，第一次命中前有幾次未命中？

## 統計規則

$P(X=k)=p(1-p)^k$，其中 k 為非負整數。平均 $(1-p)/p$，嚴格上尾為 $(1-p)^{k+1}$。

p 必須大於零且不超過一。若包含成功那次，應使用 X+1。各次試驗相互獨立。

## 使用範例

```swift
import StatSwiftDistributions
let d = DiscreteDistribution.geometric(probability:0.2)
print(try d.probability(of:0),try d.tails(at:2).upper)
```

## 驗證依據

零次失敗為 1/5，超過兩次失敗為 0.8³。

[實作](../../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
