---
id: 01a29715-4295-71a6-a554-f7b34996527a
key: uniform-law
title: 連續均勻分配
implementation:
  package: StatSwiftDistributions
  api: ContinuousDistribution.uniform
  source: Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: continuousLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§3.3、§5.4。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 4.2.C。ISBN 0-534-39942-8。
formula_cards: []
---

# 連續均勻分配

## 問題和適用條件

在一段有限區間中，每個等長子區間機率相等時，如何求機率和分位數？

## 統計規則

若 $a<b$，區間內密度為 $1/(b-a)$，累積機率為 $(x-a)/(b-a)$。分位數為 $a+p(b-a)$，變異數為 $(b-a)^2/12$。

兩端及寬度須有限。靠近較短一側先算距離與寬度的比值，若小於最小正規浮點數才以對數差保留尾端。

## 使用範例

```swift
import StatSwiftDistributions
let d = ContinuousDistribution.uniform(lower:-4,upper:6)
print(try d.cdf(1),try d.quantile(0.9))
```

## 驗證依據

對稱區間跨 10⁻³⁰⁰ 至 10³⁰⁰ 仍在中點回傳 1/2。機率 10⁻⁶⁰⁰ 在一般尺度下溢時仍保留有限對數。

[實作](../../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
