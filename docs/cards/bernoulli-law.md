---
id: 01a29715-429b-741a-89dc-ed1e0d405dcd
key: bernoulli-law
title: Bernoulli 二點分配
implementation:
  package: StatSwiftDistributions
  api: FiniteDiscreteDistribution.bernoulli
  source: Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: countLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§3.2、例 5.2.12。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 4.2.A。ISBN 0-534-39942-8。
formula_cards: []
---

# Bernoulli 二點分配

## 問題和適用條件

只有零和一兩種觀察值時，如何以同一個機率決定均值與變異數？

## 統計規則

$P(X=1)=p$，$P(X=0)=1-p$。因 $X^2=X$，均值為 p，變異數為 p(1−p)。

允許 p=0 及 1。兩端均為零變異數的退化分配。

## 使用範例

```swift
import StatSwiftDistributions
let b = FiniteDiscreteDistribution.bernoulli(probability:0.3)
print(try b.moments(),try b.cdf(0))
```

## 驗證依據

p=0.3 的成功質量為 0.3，變異數 0.21。

[實作](../../Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
