---
id: 01a29715-429f-7779-a4d9-4013e799a6a4
key: mixed-atom
title: 單點質量與連續密度的混合分配
implementation:
  package: StatSwiftDistributions
  api: MixedDistribution.spikeAndSlab
  source: Sources/StatSwiftDistributions/Composite/MixedDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: compositeLaws
references:
- Casella 與 Berger（2002），Statistical Inference，第 2 版，§1.5。ISBN 0-534-24312-6。
formula_cards: []
---

# 單點質量與連續密度的混合分配

## 問題和適用條件

儀器有機會直接記為零，其餘輸出為連續值，要如何分辨讀值機率與密度？

## 統計規則

以機率 p 固定輸出 a，其餘服從 F，則累積值為 $pI(x\ge a)+(1-p)F(x)$。單點質量與連續密度分開計算。

不得把原子質量和連續密度直接加在一起當作同一種密度。量測若有進位或區間設限，應用區間機率。

## 使用範例

```swift
import StatSwiftDistributions
let d = try MixedDistribution.spikeAndSlab(probability:0.2,slab:ContinuousDistribution.normal())
print(try d.probability(of:0),try d.cdf(0),try d.quantile(0.5))
```

## 驗證依據

以標準常態加零點 0.2 的質量核對零處累積值 0.6、中位數 0。

[實作](../../Sources/StatSwiftDistributions/Composite/MixedDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
