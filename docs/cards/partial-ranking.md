---
id: 01a2c441-3052-792b-85c1-1dc492b241fd
key: partial-ranking
title: Plackett–Luce 前 k 名、候選子集與 Bradley–Terry 成對選擇
implementation:
  package: StatSwiftDistributions
  api: PlackettLuceDistribution.logProbability(ofPrefix:among:)
  source: Sources/StatSwiftDistributions/Vectors/PartialRanking.swift
  test: Tests/StatSwiftDistributionsTests/ConditionalRankTests.swift
  test_name: partialRanking
other_implementations:
- package: StatSwiftDistributions
  api: PlackettLuceDistribution.probability(ofWinner:over:)
  source: Sources/StatSwiftDistributions/Vectors/PartialRanking.swift
  test: Tests/StatSwiftDistributionsTests/ConditionalRankTests.swift
  test_name: partialRanking
references:
- Bradley 與 Terry（1952），Rank analysis of incomplete block designs I. The method of paired comparisons，Biometrika，39，324–345。
- Plackett（1975），The analysis of permutations，Applied Statistics，24，193–202。
formula_cards: []
---

# Plackett–Luce 前 k 名、候選子集與 Bradley–Terry 成對選擇

## 問題和適用條件

受試者看到一組候選項目，只依序列出最喜歡的前幾個。哪些項目有出現在候選集合中，會影響每一階段的分母。預設每個項目的權重正且有限，順序不含並列名次。未出現在候選集合中的項目完全不參與競爭。

## 統計規則

在候選集合 A 中，依序選出 i₁,…,iₖ。令 Aₕ 為第 h 次選擇前尚未選走的項目，則

$$P(i_1,\ldots,i_k\mid A)=\prod_{h=1}^{k}\frac{w_{i_h}}{\sum_{j\in A_h} w_j}.$$

未列出的其餘候選者可以任意排列。程式由後往前累積剩餘權重的對數，避免從大數反覆相減。只比較 i 與 j 時，i 勝出的機率是 wᵢ/(wᵢ+wⱼ)。同一份完整排序衍生出的多場比較彼此相依，不能直接當作獨立試驗相乘。

## 使用範例

```swift
import StatSwiftDistributions

let model = try PlackettLuceDistribution(weights: [1, 2, 3, 4])
let p = try model.probability(ofPrefix: [1, 2])                     // 2/10 × 3/8
let q = try model.probability(ofPrefix: [1, 2], among: [1, 2, 3])  // 2/9 × 3/7
let win = try model.probability(ofWinner: 2, over: 1)              // 3/5
print(p, q, win)
```

索引從 0 起算，傳入候選子集時沿用原始編號。空前綴機率為 1，前綴重複或包含候選集之外的項目時機率為零。候選集合空白、重複、索引越界或成對比較兩端相同時擲錯。極小機率請直接取 logProbability。

## 驗證依據

[測試](../../Tests/StatSwiftDistributionsTests/ConditionalRankTests.swift)加總所有相容的完整排列，並核對二選一、指定候選子集與極端權重比。
