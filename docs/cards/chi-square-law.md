---
id: 01a29715-429a-7508-bbbd-79306b96e699
key: chi-square-law
title: 中心與非中心卡方分配
implementation:
  package: StatSwiftDistributions
  api: ContinuousDistribution.chiSquare
  source: Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: additionalLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§5.3、§10.3。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，第 9 章、第 13 章。ISBN 0-534-39942-8。
formula_cards: []
---

# 中心與非中心卡方分配

## 問題和適用條件

多個獨立常態變數的平方和或大樣本檢定統計量，如何對應卡方參考分配？

## 統計規則

對正自由度 ν、非中心參數 $\lambda\ge0$，平均為 $\nu+\lambda$，變異數為 $2(\nu+2\lambda)$。當 λ=0 時為形狀 ν/2、率 1/2 的 Gamma。

以平方和解讀時各項應獨立且單位變異，非中心參數為各均值平方和。檢定使用的自由度與近似前提由各模型決定。

## 使用範例

```swift
import StatSwiftDistributions
let d = ContinuousDistribution.chiSquare(degreesOfFreedom:2)
print(try d.tails(at:2).upper)
```

## 驗證依據

自由度 2 的中心卡方在 2 的上尾為 exp(−1)。

[實作](../../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
