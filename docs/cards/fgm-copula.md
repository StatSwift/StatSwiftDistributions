---
id: 01a29715-42a0-7737-8521-474704064f76
key: fgm-copula
title: Farlie–Gumbel–Morgenstern 連接函數
implementation:
  package: StatSwiftDistributions
  api: BivariateCopula.farlieGumbelMorgenstern
  source: Sources/StatSwiftDistributions/Vectors/BivariateCopula.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: additionalLaws
references:
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 3.3.C、4.3.A、4.3.D。ISBN 0-534-39942-8。
formula_cards: []
---

# Farlie–Gumbel–Morgenstern 連接函數

## 問題和適用條件

如何保持兩個邊際均勻，同時以單一參數改變相依性？

## 統計規則

連接函數為 $C(u,v)=uv[1+\theta(1-u)(1-v)]$，聯合密度為 $1+\theta(1-2u)(1-2v)$。當邊際為單位均勻時相關為 θ/3。

θ 限於 [−1,1]，只能表達有限程度的相依性。一般邊際時要先做累積機率轉換。

## 使用範例

```swift
import StatSwiftDistributions
let c = try BivariateCopula.farlieGumbelMorgenstern(theta:-1)
print(try c.cdf([0.5,0.5]),try c.conditionalCDF(0.4,givenFirst:0.2))
```

## 驗證依據

參數 −1 時，中央累積機率為 3/16，另一軸取 1 時還原第一邊際。

[實作](../../Sources/StatSwiftDistributions/Vectors/BivariateCopula.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
