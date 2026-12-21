---
id: 01a29715-4298-70cb-8094-cfd0e963db27
key: cauchy-law
title: 柯西分配
implementation:
  package: StatSwiftDistributions
  api: ContinuousDistribution.cauchy
  source: Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: continuousLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，例 4.3.6、5.2.10。ISBN 0-534-24312-6。
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 4.1.G。ISBN 0-534-39942-8。
formula_cards: []
---

# 柯西分配

## 問題和適用條件

對稱厚尾分配的中心與平均有何差異？

## 統計規則

位置 m、尺度 $s>0$ 的柯西分配有 $F(x)=1/2+\arctan((x-m)/s)/\pi$。中位數為 m，沒有有限的一階絕對動差和變異數。

moments() 的 mean 與 variance 皆為 nil。對稱主值不能當作期望。獨立同分配的柯西樣本平均仍服從原分配。

## 使用範例

```swift
import StatSwiftDistributions
let d = ContinuousDistribution.cauchy(location:-2,scale:3)
print(try d.cdf(1),try d.moments())
```

## 驗證依據

在位置加尺度處累積值 3/4，檢查缺少有限期望的表示。

[實作](../../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
