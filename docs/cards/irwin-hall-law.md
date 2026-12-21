---
id: 01a29715-42a0-7736-bcc6-eabc25668612
key: irwin-hall-law
title: Irwin–Hall 單位均勻和分配
implementation:
  package: StatSwiftDistributions
  api: BoundedDistribution.irwinHall
  source: Sources/StatSwiftDistributions/Real/BoundedDistribution.swift
  test: Tests/StatSwiftDistributionsTests/TextbookIdentities.swift
  test_name: additionalLaws
references:
- Rice（2007），Mathematical Statistics and Data Analysis，第 3 版，例 5.3.C。ISBN 0-534-39942-8。
- Casella 與 Berger（2002），Statistical Inference，第 2 版，附錄例 A.0.6。ISBN 0-534-24312-6。
formula_cards: []
---

# Irwin–Hall 單位均勻和分配

## 問題和適用條件

在以均勻和近似常態前，如何先計算均勻和本來的分配？

## 統計規則

n 個獨立單位均勻變數之和支撐在 [0,n]，平均 n/2，變異數 n/12。分布以分段多項式遞迴計算，利用中點對稱性處理較小一尾。

支援正整數 n 至 512。連續累積分配在兩端分別為 0 和 1。平移與縮放後仍可保留有限支撐。

## 使用範例

```swift
import StatSwiftDistributions
let d = BoundedDistribution.irwinHall(count:12)
print(try d.cdf(7),try d.moments())
```

## 驗證依據

兩項和服從對稱三角分配，核對 1/2 處累積值 1/8 與中央密度 1。

[實作](../../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) · [測試](../../Tests/StatSwiftDistributionsTests/TextbookIdentities.swift)
