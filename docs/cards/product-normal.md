---
id: 01a2ac40-ae15-7b0c-9253-8b4a045edf20
key: product-normal
title: 兩個相關常態的乘積
implementation:
  package: StatSwiftDistributions
  api: ProductNormalDistribution.init
  source: Sources/StatSwiftDistributions/Noncentral/ProductNormal.swift
  test: Tests/StatSwiftDistributionsTests/Noncentral/QuadraticFormTests.swift
  test_name: productReference
references:
- Craig（1936），On the frequency function of xy，Annals of Mathematical Statistics，7，1–15。
- MacKinnon、Fritz、Williams 與 Lockwood（2007），Distribution of the product confidence limits for the indirect effect，Behavior Research Methods，39，384–389。
formula_cards: []
---

# 兩個相關常態的乘積

## 問題和適用條件

兩個聯合常態變數的乘積服從什麼分配？中介分析的間接效果 a·b 是常見用途，乘積的分配通常偏斜，以常態近似計算界限會有偏差。

(X, Y) 須服從二元常態，標準差為正，−1 < ρ < 1。用於中介效果時，把估計值當平均數、標準誤當標準差，並假設兩個估計量的抽樣分配近似常態。標準誤本身的不確定性不在計算之內。

## 統計規則

設 X、Y 的平均數為 $\mu_x,\mu_y$，標準差為 $\sigma_x,\sigma_y$，相關係數為 ρ。令 $a=\mu_x/\sigma_x$、$b=\mu_y/\sigma_y$，

$$XY\ \sim\ \sigma_x\sigma_y\left[\frac{1+\rho}{2}\chi^2_1\left(\frac{(a+b)^2}{2(1+\rho)}\right)-\frac{1-\rho}{2}\chi^2_1\left(\frac{(a-b)^2}{2(1-\rho)}\right)\right],$$

兩個卡方獨立。這個表示法直接使用[卡方加權和](weighted-chi-square.md)的計算。

$$E(XY)=\mu_x\mu_y+\rho\sigma_x\sigma_y,$$

$$\mathrm{Var}(XY)=\mu_y^2\sigma_x^2+\mu_x^2\sigma_y^2+2\rho\mu_x\mu_y\sigma_x\sigma_y+(1+\rho^2)\sigma_x^2\sigma_y^2.$$

密度在原點發散，但可積，`logDensity(at: 0)` 傳回正無窮。平均數皆為 0 且獨立時，密度為 $K_0(|z|/(\sigma_x\sigma_y))/(\pi\sigma_x\sigma_y)$。

## 使用範例

間接效果的兩條路徑估計值為 0.39、0.42，標準誤為 0.11、0.15。兩個估計量獨立時，

```swift
import StatSwiftDistributions
let effect = try ProductNormalDistribution(means: (0.39, 0.42), standardDeviations: (0.11, 0.15))
let limits = try (effect.quantile(0.025), effect.quantile(0.025, upperTail: true))
print(limits)   // 95% 界限約 0.0378 與 0.3341
```

界限不含 0，表示在上述假設下間接效果與 0 有差異。兩個估計量相關時，須提供 `correlation`。標準差不為正或相關係數超出範圍時丟出 `ProbabilityError.invalidParameter`。

## 驗證依據

- 六組密度與雙尾對照[條件常態的一維積分](../../Validation/references/product_normal.py)，含正負相關係數與遠尾。
- 獨立零平均情形的密度對照貝索函數。
- 兩個分位數對照 [RMediation 文件](https://data-wise.github.io/rmediation/reference/qprodnormal.html)列出的輸出。該文件的例子為 ρ = 0。

[實作](../../Sources/StatSwiftDistributions/Noncentral/ProductNormal.swift) · [測試](../../Tests/StatSwiftDistributionsTests/Noncentral/QuadraticFormTests.swift)
