---
id: 01a2ac2d-7cd8-7439-b31a-2d488a8d40ca
key: dunnett-maximum
title: 多對一比較的最大 t 統計量（Dunnett 分配）
implementation:
  package: StatSwiftDistributions
  api: TestStatisticDistribution.dunnettTwoSided
  source: Sources/StatSwiftDistributions/Noncentral/Dunnett.swift
  test: Tests/StatSwiftDistributionsTests/Noncentral/DunnettTests.swift
  test_name: reference
other_implementations:
- package: StatSwiftDistributions
  api: TestStatisticDistribution.dunnettOneSided
  source: Sources/StatSwiftDistributions/Noncentral/Dunnett.swift
  test: Tests/StatSwiftDistributionsTests/Noncentral/DunnettTests.swift
  test_name: recovery
references:
- Dunnett（1955），A multiple comparison procedure for comparing several treatments with a control，Journal of the American Statistical Association，50，1096–1121。
- Dunnett 與 Sobel（1955），Approximations to the probability integral and certain percentage points of a multivariate analogue of Student's t-distribution，Biometrika，42，258–260。
formula_cards: []
---

# 多對一比較的最大 t 統計量（Dunnett 分配）

## 問題和適用條件

k 個處理組各自與同一對照組比較時，所有虛無假設都成立下，最大的 t 統計量服從什麼分配？它用來計算同時控制整體型一錯誤的臨界值與單步調整 p 值。

各組觀測獨立、服從常態且變異數相同，分母使用合併變異數。自由度 ν 為總樣本數減去組數，組數含對照組。變異數已知時 ν 為正無窮。變異數不等、配對或區集設計的統計量相關結構可能不同，相關係數不能寫成 λᵢλⱼ 時不適用。這裡只有虛無分配，不能直接計算檢定力。

## 統計規則

設 Z₀, Z₁, …, Zₖ 為獨立標準常態，V 為獨立的卡方，自由度 ν，

$$T_i=\frac{\sqrt{1-\lambda_i^2}\,Z_i+\lambda_i Z_0}{\sqrt{V/\nu}},\qquad \mathrm{Corr}(T_i,T_j)=\lambda_i\lambda_j,\quad -1<\lambda_i<1.$$

相關係數指分子的相關。單因子設計取 $\lambda_i=\sqrt{n_i/(n_i+n_0)}$，各組樣本數相同時相關係數為 1/2。

- 單尾 `dunnettOneSided` 是 $\max_i T_i$ 的分配，$T_i$ 為處理組減對照組。對立假設為處理組小於對照組時，先將 t 統計量變號。
- 雙尾 `dunnettTwoSided` 是 $\max_i|T_i|$ 的分配。
- 第 i 項的調整 p 值為 $P(\max_j T_j>t_i)$ 或 $P(\max_j|T_j|>|t_i|)$。
- 雙尾且所有 λ 為 0 時，是學生化最大模數。

令 $c_i=\sqrt{1-\lambda_i^2}$，s 為 $\sqrt{V/\nu}$ 的值，單尾累積機率為

$$P(\max_i T_i\le x)=E_s\int\varphi(z)\prod_i\Phi\left(\frac{xs-\lambda_i z}{c_i}\right)dz.$$

雙尾將每一項換成 $\Phi((xs-\lambda_i z)/c_i)-\Phi((-xs-\lambda_i z)/c_i)$。平均數與變異數分別在 ν > 1、ν > 2 時存在。

## 使用範例

對照組 20 人，三個處理組各有 3、3、15 人，合併變異數的自由度為 37。

```swift
import StatSwiftDistributions
let law = try TestStatisticDistribution.dunnett(controlSize: 20, treatmentSizes: [3, 3, 15], degreesOfFreedom: 37)
let critical = try law.quantile(0.05, upperTail: true)
let adjusted = try [1.330, 4.656, 1.884].map { try law.tails(at: $0).upper }
print(critical, adjusted)   // 臨界值約 2.488，調整 p 值約 0.456、0.0001、0.182
```

p 值小於顯著水準時，拒絕該處理組與對照組平均相同的假設。沒有處理組、|λ| ≥ 1、樣本數或自由度不為正時丟出 `ProbabilityError.invalidParameter`。

## 驗證依據

- 八組密度與雙尾對照[固定節點高斯積分](../../Validation/references/dunnett.py)，涵蓋不等組樣本數、負的 λ 與無窮自由度，對數值的容許差為 10⁻¹²。
- 上例的臨界值與 p 值對照 R multcomp 隨附的 [recovery 範例輸出](https://gannet.fish.washington.edu/kdurkin1/ravenbackups/R/x86_64-pc-linux-gnu-library/4.2/multcomp/MCMT/MCMT.Rout.save)，容許差 10⁻³。multcomp 以隨機化積分求值。
- 解析特例包括單一比較、獨立常態、單尾象限機率 1/(k+1)、兩個相關常態最大值的動差，以及兩端的極限。

[實作](../../Sources/StatSwiftDistributions/Noncentral/Dunnett.swift) · [測試](../../Tests/StatSwiftDistributionsTests/Noncentral/DunnettTests.swift)
