---
id: 01a2c441-3051-78ff-8439-061817bb6395
key: conditional-rank
title: 同秩下的 Mann–Whitney U 與 Wilcoxon 正秩和條件分配
implementation:
  package: StatSwiftDistributions
  api: ConditionalRankDistribution.mannWhitney(first:second:)
  source: Sources/StatSwiftDistributions/Discrete/ConditionalRankDistribution.swift
  test: Tests/StatSwiftDistributionsTests/ConditionalRankTests.swift
  test_name: enumerateGroups
other_implementations:
- package: StatSwiftDistributions
  api: ConditionalRankDistribution.wilcoxonSignedRank(differences:zeroRule:)
  source: Sources/StatSwiftDistributions/Discrete/ConditionalRankDistribution.swift
  test: Tests/StatSwiftDistributionsTests/ConditionalRankTests.swift
  test_name: zeroRules
references:
- Mann 與 Whitney（1947），On a test of whether one of two random variables is stochastically larger than the other，Annals of Mathematical Statistics，18，50–60。
- Wilcoxon（1945），Individual comparisons by ranking methods，Biometrics Bulletin，1，80–83。
- Pratt（1959），Remarks on zeros and ties in the Wilcoxon signed rank procedures，Journal of the American Statistical Association，54，655–667。
formula_cards: []
---

# 同秩下的 Mann–Whitney U 與 Wilcoxon 正秩和條件分配

## 問題和適用條件

量表分數常有許多人同分。固定已觀察到的分數及兩組組別人數，Mann–Whitney 檢定的條件虛無假設要求組別標籤可交換。Wilcoxon 符號秩檢定則要求給定絕對差之後，每個非零差的正負號獨立且等機率。單憑兩組中位數相等，無法保證這些條件。

## 統計規則

相同值採平均秩。令 rᵢ 為平均秩的兩倍，所有遞推都在整數座標進行。精確指枚舉的虛無分配，機率仍以浮點數對數加總。

- Mann–Whitney 的 U 為第一組超過第二組的配對數，同分計半分。在合併資料上，取第一組大小 m，以選到 j 人、兩倍秩和 s 的組合數為狀態。每讀入一筆，可以不選，也可以從 (j−1,s−rᵢ) 轉入 (j,s)。最後以 2U = s−m(m+1) 平移。若第一組較大，先選第二組，再用兩方向 U 之和等於兩組人數的乘積還原。
- Wilcoxon 以絕對差排秩，2W⁺ 是正差對應的 rᵢ 總和。每個非零差選入或略過各一種。預設 .drop 在排秩前去除零差，.pratt 保留零差的位置，但不改變其正負號。全部為零時，W⁺ 的機率質量集中在 0。

logLowerInclusive 與 logUpperInclusive 都包含觀測點。doubledMinimumPValue 為較小單尾的兩倍，最高為 1。這個雙尾定義在離散分配上可與按機率大小排序的定義不同。原始資料須為有限數。同秩以精確相等判定，量測若有固定精度，請先依量測尺度處理數值。

## 使用範例

```swift
import StatSwiftDistributions

let u = try ConditionalRankDistribution.mannWhitney(first: [1, 1], second: [2, 2])
print(u.statistic, u.doubledMinimumPValue)   // 0、約 1/3
print(u.doubledDistribution.support)        // [0, 4, 8] 是兩倍 U
let w = try ConditionalRankDistribution.wilcoxonSignedRank(
    differences: [0, -1, 1, 2], zeroRule: .pratt
)
print(w.statistic)                         // 6.5
```

無效樣本或超過既有離散表的大小、工作量上限時會擲錯。計算前用表寬與迴圈次數的乘積估計工作量，採保守上界，不自動改用常態近似。

## 驗證依據

[測試](../../Tests/StatSwiftDistributionsTests/ConditionalRankTests.swift)逐一枚舉七人資料的不同分組及配對差值的每種符號。上例兩組分數有六種標籤配置，U = 0、2、4 的條件機率為 1/6、4/6、1/6。無同秩時與原有的兩種精確機率表對照。
