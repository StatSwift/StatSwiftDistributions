---
id: 01a29715-4296-73c1-9c96-1848cad70011
key: logistic-law
title: 邏輯斯分配
implementation:
  package: StatSwiftDistributions
  api: ContinuousDistribution.logistic
  source: Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: continuousLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§1.5、§3.5。ISBN 0-534-24312-6。
formula_cards: []
---

# 邏輯斯分配

## 問題和適用條件

給定位置與尺度，如何從累積機率反解觀察值？

## 統計規則

令 $z=(x-\mu)/s$，$F(x)=1/(1+\exp(-z))$。分位數是 $\mu+s\log[p/(1-p)]$。

尺度須為正，標準差為 πs/√3。位置為中心亦為中位數。極端分位數可切換為上尾參數。

## 使用範例

```swift
import StatSwiftDistributions
let d = ContinuousDistribution.logistic(location:1,scale:2)
print(try d.cdf(1),try d.quantile(0.8))
```

## 驗證依據

核對中心密度 1/8、中心機率 0.5 及 0.8 分位數 1+2log(4)。

[實作](../../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
