---
id: 01a29715-429d-7433-97a8-abba692c4192
key: beta-binomial-law
title: 貝他二項分配
implementation:
  package: StatSwiftDistributions
  api: FiniteDiscreteDistribution.betaBinomial
  source: Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: countLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，例 4.4.6、4.4.8。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 3.5.2.E。ISBN 0-534-39942-8。
formula_cards: []
---

# 貝他二項分配

## 問題和適用條件

同一批試驗共用隨機成功率時，總成功次數的機率為何？

## 統計規則

令 $P\sim\mathrm{Beta}(a,b)$，給定 P 後 n 筆為獨立 Bernoulli。消去 P 後的質量為 $\binom nk B(k+a,n-k+b)/B(a,b)$。

a 與 b 皆正。每次重抽成功率會改變邊際模型。變異來源另見 StatSwiftRandomVariables 的 Moments.betaBinomial。

## 使用範例

```swift
import StatSwiftDistributions
let d = FiniteDiscreteDistribution.betaBinomial(trials:8,alpha:1,beta:1)
print(try d.probability(of:4),try d.moments())
```

## 驗證依據

a=b=1 時 0 到 n 的各個整數點等可能，逐點檢查 n=8。

[實作](../../Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
