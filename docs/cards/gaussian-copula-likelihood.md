---
id: 01a2c441-3051-7174-aa5d-3b3937600ef3
key: gaussian-copula-likelihood
title: 二元高斯 copula 的離散與混合邊際概似
implementation:
  package: StatSwiftDistributions
  api: EllipticalCopula.logProbability(of:marginals:)
  source: Sources/StatSwiftDistributions/Vectors/GaussianCopulaLikelihood.swift
  test: Tests/StatSwiftDistributionsTests/OrdinalLikelihoodTests.swift
  test_name: copula
other_implementations:
- package: StatSwiftDistributions
  api: EllipticalCopula.logDensity(continuous:discrete:continuousMarginal:discreteMarginal:)
  source: Sources/StatSwiftDistributions/Vectors/GaussianCopulaLikelihood.swift
  test: Tests/StatSwiftDistributionsTests/OrdinalLikelihoodTests.swift
  test_name: boundaries
references:
- Nelsen（2006），An Introduction to Copulas，第二版，Springer。
formula_cards: []
---

# 二元高斯 copula 的離散與混合邊際概似

## 問題和適用條件

兩個整數變項或一個連續變項搭配一個整數變項，如何計算同一筆觀測的聯合概似？這裡指定二元高斯 copula，允許各邊際使用不同的分配。ρ 是兩個潛在標準常態的相關，通常不等於觀測值的 Pearson 相關。離散資料的一組聯合分配無法唯一決定整個 copula。

## 統計規則

整數觀測 k 對應的常態區間為 (a,b]，其中 a = Φ⁻¹(F(k−1))，b = Φ⁻¹(F(k))。兩個整數變項採用兩區間的[常態矩形機率](bivariate-normal-rectangle.md)。

若 X 連續，令 z = Φ⁻¹(Fₓ(x))，s = √(1−ρ²)。相對於勒貝格測度乘計數測度，聯合密度為

$$f_X(x) [Φ((b-ρz)/s)-Φ((a-ρz)/s)].$$

程式直接反解較小一尾的對數機率，避免極端值轉回一般機率後捨入到端點。整數觀測若質量為零，聯合對數機率為負無窮大。質量為正但兩閾值因浮點精度重合時，回報數值錯誤。連續邊際端點的密度只在幾乎處處意義下定義。ρ 非零且離散事件非必然時，採用端點密度為零的版本。只支援二元高斯 copula，傳入多於兩維或 t copula 時擲錯。

## 使用範例

```swift
import StatSwiftDistributions

let law = try EllipticalCopula.gaussian(correlation: [[1, 0.5], [0.5, 1]])
let coin = FiniteDiscreteDistribution.bernoulli(probability: 0.5)
let lp = try law.logProbability(of: [1, 1], marginals: [coin, coin])
let ll = try law.logLikelihood(
    [(0.4, 1), (-1.2, 0)], continuousMarginal: ContinuousDistribution.normal(),
    discreteMarginal: coin
)
print(lp, ll)
```

批次概似假設各筆觀測相互獨立。成對觀測內可以相依。

## 驗證依據

[測試](../../Tests/StatSwiftDistributionsTests/OrdinalLikelihoodTests.swift)核對獨立時的分解、兩個成功機率各為 0.5 且 ρ = 0.5 時同為 1 的機率 1/3，以及將離散座標加總後還原連續邊際，包括標準常態 x = 40 的情況。
