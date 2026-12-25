---
id: 01a2ac40-ae13-7207-bd14-5b43ab4302c7
key: weighted-chi-square
title: 卡方加權和（常態二次型）
implementation:
  package: StatSwiftDistributions
  api: WeightedChiSquareDistribution.init
  source: Sources/StatSwiftDistributions/Noncentral/WeightedChiSquare.swift
  test: Tests/StatSwiftDistributionsTests/Noncentral/QuadraticFormTests.swift
  test_name: reference
references:
- Imhof（1961），Computing the distribution of quadratic forms in normal variables，Biometrika，48，419–426。
- Davies（1980），Algorithm AS 155，The distribution of a linear combination of χ² random variables，Applied Statistics，29，323–333。
- Rice（1980），Distribution of quadratic forms in normal random variables，evaluation by numerical integration，SIAM Journal on Scientific and Statistical Computing，1，438–448。
formula_cards: []
---

# 卡方加權和（常態二次型）

## 問題和適用條件

互相獨立的卡方變數乘上各自的權重後相加，總和的分配為何？常態變數的二次型、模型誤設時的概似比，以及變異數成分檢定的虛無分配都可寫成這個形式。

各項須互相獨立，權重為事先已知的有限實數。權重由資料估計時，結果只是代入估計值的近似分配。這個入口不計算矩陣特徵值，由呼叫端提供權重。

## 統計規則

$$Q=\sum_i w_i\,\chi^2_{\nu_i}(\delta_i)+\sigma Z,\qquad \nu_i>0,\ \delta_i\ge 0,\ \sigma\ge 0.$$

非中央參數 $\delta_i$ 是位移平方和，與 R 的 `ncp` 相同。Z 是獨立標準常態。省略自由度時各項為 1，省略非中央參數時為 0。

$$E(Q)=\sum_i w_i(\nu_i+\delta_i),\qquad \mathrm{Var}(Q)=2\sum_i w_i^2(\nu_i+2\delta_i)+\sigma^2.$$

對 X ~ N(μ, Σ) 的二次型 $X^\top AX$，權重是 $\Sigma^{1/2}A\Sigma^{1/2}$ 的特徵值，$\delta_i$ 是 $\Sigma^{-1/2}\mu$ 在對應特徵向量上的投影平方。

上尾由動差母函數 $M(s)=E(e^{sQ})$ 反演，C 與實軸交於 $c>0$，下尾取 $c<0$ 並變號：

$$P(Q>x)=\frac{1}{2\pi i}\int_C \frac{M(s)e^{-sx}}{s}\,ds.$$

## 使用範例

```swift
import StatSwiftDistributions
let weights = [0.6, 0.3, 0.1]
let law = try WeightedChiSquareDistribution(weights: weights)
let p = try law.tails(at: 2).upper

// Satterthwaite 近似只配合平均數與變異數。
let sum = weights.reduce(0, +), squares = weights.map { $0 * $0 }.reduce(0, +)
let approximate = try ContinuousDistribution.chiSquare(degreesOfFreedom: sum * sum / squares).tails(at: 2 * sum / squares).upper
print(p, approximate)   // 數值反演約 0.12396，Satterthwaite 近似約 0.13102
```

權重個數不符、沒有非零權重也沒有常態項、自由度不為正或非中央參數為負時，丟出 `ProbabilityError.invalidParameter`。積分未收斂或相消過多時丟出錯誤，不改用近似值。

## 驗證依據

- 七組密度與雙尾對照[獨立計算](../../Validation/references/weighted_chi_square.py)。正權重使用 Ruben 的中央卡方級數，正負並存時再對負權重部分積分。前三組的參數取自 [CompQuadForm 文件](https://search.r-project.org/CRAN/refmans/CompQuadForm/html/imhof.html)所列的 Imhof 表 1 算例。
- 單一項、相同權重、指數變數之差，以及兩個一自由度卡方之差的貝索函數密度，均有解析對照。
- 上例的近似值與 R survey 的 `pchisqsum(method = "satterthwaite")` 相同。

[實作](../../Sources/StatSwiftDistributions/Noncentral/WeightedChiSquare.swift) · [測試](../../Tests/StatSwiftDistributionsTests/Noncentral/QuadraticFormTests.swift)
