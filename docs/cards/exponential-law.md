---
id: 01a29715-4296-73c0-a96d-b4597d28f8bc
key: exponential-law
title: 指數分配
implementation:
  package: StatSwiftDistributions
  api: ContinuousDistribution.exponential
  source: Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: continuousLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§3.3、例 5.1.2。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，§2.2、例 4.1.E。ISBN 0-534-39942-8。
formula_cards: []
---

# 指數分配

## 問題和適用條件

以固定發生率描述等待時間時，如何區分尺度與率？

## 統計規則

率 $\lambda>0$，$P(X>x)=e^{-\lambda x}$ 對非負 x 成立。平均為 $1/\lambda$，中位數為 $\log(2)/\lambda$。

Swift 以 rate 輸入率。書中若用尺度 β，要傳入 1/β。需要起點或不同尺度時可以使用 AffineContinuous。

## 使用範例

```swift
import StatSwiftDistributions
let d = ContinuousDistribution.exponential(rate:2)
print(try d.quantile(0.5),try d.tails(at:400).logUpper)
```

## 驗證依據

率 2 時，中位數等於 log(2)/2，400 的對數存活機率為 −800。

[實作](../../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
