# 分配索引

共 241 個具名分配入口與 18 種組合方式。按公開 Swift 入口計數。部分分配互為特例，中央與非中央卡方共用一個入口。請用中文名稱或 Swift 型別搜尋。各節附參數慣例、數值限制與可重現測試。

以 [JSON](distributions.json) 保存對照。書卡連到 Robert 與 Casella 附錄 A 的分配族，同一張卡可涵蓋單變量和多變量特例。

| 類別 | 入口數 | 用法 |
| --- | ---: | --- |
| [基礎連續、計數與多元分配](#group-base) | 23 | [說明](../README.md) |
| [正值、壽命與可靠度](#group-positive) | 43 | [說明](Positive.md) |
| [實軸、有限區間與圓形](#group-real) | 48 | [說明](Real.md) |
| [整數、次序與等候時間](#group-discrete) | 58 | [說明](Discrete.md) |
| [向量、矩陣、聯合計數與排名](#group-vectors) | 51 | [說明](Vectors.md) |
| [非中央分配與檢定統計量](#group-noncentral) | 18 | [說明](Noncentral.md) |
| [混合、截斷、設限與其餘組合](#group-composite) | 18 | [說明](Composite.md) |

<a id="group-base"></a>

## 基礎連續、計數與多元分配

[使用方式與限制](../README.md)

| 分配 | Swift 入口與實作 | 參數與支撐集 | 驗證 |
| --- | --- | --- | --- |
| 常態 | [`ContinuousDistribution.normal`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 平均 μ、標準差 σ > 0，實數全域 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-770b-85af-4db48b661e72.yaml) |
| 伽瑪 | [`ContinuousDistribution.gamma`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 形狀 α > 0、率 β > 0，非負實數 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-770c-8c43-9368d3af68f3.yaml) |
| 貝他 | [`ContinuousDistribution.beta`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 形狀 α、β 均為正，區間 [0, 1] | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-770d-bd25-5a2633c111d7.yaml) |
| Student t | [`ContinuousDistribution.studentT`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 自由度 ν > 0、位置 μ、尺度 σ > 0，實數全域 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-770e-a36f-80ec29b20cde.yaml) |
| F | [`ContinuousDistribution.fisherF`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 分子、分母自由度均為正，非負實數 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-770f-9eba-ec7a4403eeed.yaml) |
| 逆伽瑪 | [`ContinuousDistribution.inverseGamma`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 形狀與尺度均為正，正實數 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7710-bdf2-36a58e191070.yaml) |
| 中央及非中央卡方 | [`ContinuousDistribution.chiSquare`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 自由度 ν > 0、非中央參數 λ ≥ 0，非負實數，預設 λ = 0 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7711-9dd2-1a6a9417cdc7.yaml) |
| Pareto | [`ContinuousDistribution.pareto`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 下限 m > 0、形狀 α > 0，區間 [m, ∞) | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7713-8b99-e7dbfe1ec934.yaml) |
| 均勻 | [`ContinuousDistribution.uniform`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 上下界 a &lt; b，區間 [a, b] | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) |
| 指數 | [`ContinuousDistribution.exponential`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 率 λ > 0，非負實數 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) |
| Weibull | [`ContinuousDistribution.weibull`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 形狀與尺度均為正，非負實數 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) |
| 對數常態 | [`ContinuousDistribution.logNormal`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 對數值的平均 μ、標準差 σ > 0，正實數 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) |
| 邏輯斯 | [`ContinuousDistribution.logistic`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 位置 μ、尺度 σ > 0，實數全域 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) |
| 柯西 | [`ContinuousDistribution.cauchy`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 位置 μ、尺度 σ > 0，實數全域 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) |
| Laplace | [`ContinuousDistribution.laplace`](../Sources/StatSwiftDistributions/Probability/ContinuousDistribution.swift) | 位置 μ、尺度 b > 0，實數全域 | [測試](../Tests/StatSwiftDistributionsTests/ContinuousDistributionTests.swift) |
| 二項 | [`CountDistribution.binomial`](../Sources/StatSwiftDistributions/Probability/CountDistribution.swift) | n ≥ 0 次試驗，成功率 p ∈ [0, 1]，成功次數 0 至 n | [測試](../Tests/StatSwiftDistributionsTests/CountDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7714-9a14-2f3f396de06a.yaml) |
| 卜瓦松 | [`CountDistribution.poisson`](../Sources/StatSwiftDistributions/Probability/CountDistribution.swift) | 率 λ ≥ 0，非負整數，λ = 0 時集中於 0 | [測試](../Tests/StatSwiftDistributionsTests/CountDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7716-a7e9-b6c64c5941e9.yaml) |
| 負二項 | [`CountDistribution.negativeBinomial`](../Sources/StatSwiftDistributions/Probability/CountDistribution.swift) | 形狀 r > 0、成功率 p ∈ (0, 1]，非負整數。整數 r 時為第 r 次成功前的失敗數 | [測試](../Tests/StatSwiftDistributionsTests/CountDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7717-89a1-fd8d51a37bcc.yaml) |
| 超幾何 | [`CountDistribution.hypergeometric`](../Sources/StatSwiftDistributions/Probability/CountDistribution.swift) | 母體 N 中有 M 個標記，不放回抽 n 個，命中數 max(0, n + M − N) 至 min(n, M) | [測試](../Tests/StatSwiftDistributionsTests/CountDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7718-919b-e19a9e645b18.yaml) |
| 多元常態 | [`EllipticalDistribution.normal`](../Sources/StatSwiftDistributions/Multivariate/EllipticalDistribution.swift) | 平均向量 μ 與正定共變異數矩陣 Σ，實數向量 | [測試](../Tests/StatSwiftDistributionsTests/VectorDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-770b-85af-4db48b661e72.yaml) |
| 多元 t | [`EllipticalDistribution.studentT`](../Sources/StatSwiftDistributions/Multivariate/EllipticalDistribution.swift) | 自由度 ν > 0、位置向量 μ 與正定尺度矩陣 S，實數向量 | [測試](../Tests/StatSwiftDistributionsTests/VectorDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-770e-a36f-80ec29b20cde.yaml) |
| Dirichlet | [`DirichletDistribution.init`](../Sources/StatSwiftDistributions/Multivariate/SimplexDistributions.swift) | 至少兩個正形狀參數，各座標非負且總和為一 | [測試](../Tests/StatSwiftDistributionsTests/VectorDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7712-a81b-d14f94223775.yaml) |
| 多項 | [`MultinomialDistribution.init`](../Sources/StatSwiftDistributions/Multivariate/SimplexDistributions.swift) | 試驗數 n、機率向量 p，各座標為非負整數且總和為 n | [測試](../Tests/StatSwiftDistributionsTests/VectorDistributionTests.swift) · [書卡](https://github.com/StatSwift/StatSwift-lean/blob/feature/robert-casella-cards/library/methods/01a291b1-a264-7715-a1e3-4ff27831ec86.yaml) |

<a id="group-positive"></a>

## 正值、壽命與可靠度

[使用方式與限制](Positive.md)

| 分配 | Swift 入口與實作 | 參數與支撐集 | 驗證 |
| --- | --- | --- | --- |
| 柯爾莫哥洛夫極限分配 | [`PositiveDistribution.kolmogorov`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | 無參數，雙尾 KS 統計量 √n Dₙ 的極限，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 瑞利分配（Rayleigh） | [`PositiveDistribution.rayleigh`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | scale: s，s √(2G(1))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| χ 分配 | [`PositiveDistribution.chi`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | degreesOfFreedom: ν, scale: s，s √(2G(ν/2))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 馬克士威分配（Maxwell） | [`PositiveDistribution.maxwell`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | scale: s，s √(2G(3/2))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 萊斯分配（Rice） | [`PositiveDistribution.rice`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | noncentrality: d, scale: s，s √((Z₁+d)²+Z₂²)，d ≥ 0，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 非中央 χ 分配 | [`PositiveDistribution.noncentralChi`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | degreesOfFreedom: ν, noncentrality: d, scale: s，X²/s² 為自由度 ν、非中央參數 d² 的卡方，d ≥ 0，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Nakagami 分配 | [`PositiveDistribution.nakagami`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | shape: m, spread: Ω，√(Ω G(m)/m)，m ≥ 1/2，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Hoyt 分配 | [`PositiveDistribution.hoyt`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | shape: q, spread: Ω，√(Ω (Z₁²+q²Z₂²)/(1+q²))，0 ≤ q ≤ 1，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 廣義伽瑪分配 | [`PositiveDistribution.generalizedGamma`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | shape: a, power: p, scale: s，s G(a)^(1/p)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 逆廣義伽瑪分配 | [`PositiveDistribution.inverseGeneralizedGamma`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | shape: a, power: p, scale: s，s G(a)^(−1/p)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 逆卡方分配 | [`PositiveDistribution.inverseChiSquare`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | degreesOfFreedom: ν, scale: s，s/(2G(ν/2))，尺度未乘自由度，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Lévy 分配 | [`PositiveDistribution.levy`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | scale: s，s/(2G(1/2))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 半常態分配 | [`PositiveDistribution.halfNormal`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | scale: s，s abs(Z)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 半廣義常態分配 | [`PositiveDistribution.halfGeneralizedNormal`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | shape: a, scale: s，s G(1/a)^(1/a)，a = 2 時半常態尺度為 s/√2，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 半 Student t 分配 | [`PositiveDistribution.halfStudentT`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | degreesOfFreedom: ν, scale: s，s √(ν B′(1/2,ν/2))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 半柯西分配 | [`PositiveDistribution.halfCauchy`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | scale: s，s abs(C)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 半邏輯斯分配 | [`PositiveDistribution.halfLogistic`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | scale: s，F(x) = tanh(x/(2s))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 摺疊常態分配 | [`PositiveDistribution.foldedNormal`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | mean: m, sd: σ，abs(m+σZ)，m 為任意有限實數，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 摺疊柯西分配 | [`PositiveDistribution.foldedCauchy`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | location: m, scale: s，abs(m+sC)，m 為任意有限實數，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 第二類貝他分配（Beta prime） | [`PositiveDistribution.betaPrime`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | alpha: a, beta: b, scale: s，s B′(a,b)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 廣義第二類貝他分配（GB2） | [`PositiveDistribution.generalizedBetaPrime`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | alpha: a, beta: b, power: p, scale: s，s B′(a,b)^(1/p)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 對數邏輯斯分配 | [`PositiveDistribution.logLogistic`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | shape: a, scale: s，s B′(1,1)^(1/a)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Burr 第十二型分配 | [`PositiveDistribution.burrXII`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | shape: a, tail: b, scale: s，S(x) = (1+(x/s)^a)^(−b)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Dagum 分配 | [`PositiveDistribution.dagum`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | shape: a, power: b, scale: s，F(x) = (1+(x/s)^(−a))^(−b)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 雙 Pareto 分配 | [`PositiveDistribution.doublePareto`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | upperShape: a, lowerShape: b, scale: s，s exp(D(a,b))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 雙 Pareto 對數常態分配 | [`PositiveDistribution.doubleParetoLogNormal`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | logMean: m, logSD: σ, upperShape: a, lowerShape: b，exp(m+σZ+D(a,b))，m 為任意有限實數，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 冪次對數常態分配 | [`PositiveDistribution.powerLogNormal`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | power: p, logMean: m, logSD: σ，S(x) = Φ((m−log x)/σ)^p，m 為任意有限實數，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 逆高斯分配 | [`PositiveDistribution.inverseGaussian`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | mean: μ, shape: λ，f(x) = √(λ/(2πx³)) exp(−λ(x−μ)²/(2μ²x))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 逆高斯倒數分配 | [`PositiveDistribution.reciprocalInverseGaussian`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | mean: μ, shape: λ，逆高斯 IG(μ,λ) 的倒數，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 廣義逆高斯分配 | [`PositiveDistribution.generalizedInverseGaussian`](../Sources/StatSwiftDistributions/Positive/PositiveDistribution.swift) | order: p, concentration: b, scale: s，y = x/s，f 正比於 y^(p−1) exp(−b(y+1/y)/2)，p 為任意有限實數，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Lomax 分配 | [`LifetimeDistribution.lomax`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | shape: a, scale: s，S(x) = (1+x/s)^(−a)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 廣義 Pareto 分配 | [`LifetimeDistribution.generalizedPareto`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | shape: ξ, scale: s，S(x) = (1+ξx/s)^(−1/ξ)，ξ 為任意有限實數，ξ = 0 取指數極限，ξ &lt; 0 時 [0,−s/ξ]，否則 [0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Fréchet 分配 | [`LifetimeDistribution.frechet`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | shape: a, scale: s，F(x) = exp(−(x/s)^(−a))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Birnbaum–Saunders 疲勞壽命分配 | [`LifetimeDistribution.birnbaumSaunders`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | shape: a, scale: s，s exp(2 asinh(aZ/2))，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Gompertz 分配 | [`LifetimeDistribution.gompertz`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | rate: r, growth: g，h(x) = r exp(gx)，g ≥ 0，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Gompertz–Makeham 分配 | [`LifetimeDistribution.gompertzMakeham`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | rate: r, growth: g, constant: c，h(x) = c+r exp(gx)，r、g、c 非負，r+c > 0，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 線性失效率分配 | [`LifetimeDistribution.linearFailureRate`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | rate: r, slope: b，h(x) = r+bx，r、b 非負，r+b > 0，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 廣義指數分配 | [`LifetimeDistribution.generalizedExponential`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | rate: r, increment: b, speed: c，h(x) = r+b(1−exp(−cx))，三者非負，r+bc > 0，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 冪次 Weibull 分配 | [`LifetimeDistribution.exponentiatedWeibull`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | shape: a, power: b, scale: s，F(x) = (1−exp(−(x/s)^a))^b，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Chen 分配 | [`LifetimeDistribution.chen`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | shape: a, rate: r，H(x) = r(exp(x^a)−1)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| Lindley 分配 | [`LifetimeDistribution.lindley`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | rate: r，S(x) = (1+rx/(1+r)) exp(−rx)，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 冪次 Lindley 分配 | [`LifetimeDistribution.powerLindley`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | shape: a, rate: r，X^a 服從率 r 的 Lindley，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |
| 串聯指數分配 | [`LifetimeDistribution.hypoexponential`](../Sources/StatSwiftDistributions/Positive/LifetimeDistribution.swift) | rates: [r₁,…,rₙ]，n ≥ 1 個獨立指數等待時間之和，率可重複，[0,∞) | [測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) |

<a id="group-real"></a>

## 實軸、有限區間與圓形

[使用方式與限制](Real.md)

| 分配 | Swift 入口與實作 | 參數與支撐集 | 驗證 |
| --- | --- | --- | --- |
| Gumbel 最大值分配 | [`RealDistribution.gumbelMax`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | location、scale，支撐集為 ℝ。標準下尾為 exp(−exp(−z)) | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| Gumbel 最小值分配 | [`RealDistribution.gumbelMin`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | location、scale，支撐集為 ℝ。標準上尾為 exp(−exp(z)) | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 廣義極值分配 | [`RealDistribution.generalizedExtremeValue`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | shape = ξ，1 + ξz > 0，含有限端點。ξ = 0 時為 Gumbel 最大值 | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 廣義常態分配 | [`RealDistribution.generalizedNormal`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | shape = β > 0，支撐集為 ℝ。密度正比於 exp(−abs(z)^β) | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 雙曲正割分配 | [`RealDistribution.hyperbolicSecant`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | location、scale，支撐集為 ℝ。標準密度為 1/(π cosh z) | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| Moyal 分配 | [`RealDistribution.moyal`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | location、scale，支撐集為 ℝ。標準變數等於 −log(Z²)，Z 為標準常態 | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 對數伽瑪分配 | [`RealDistribution.logGamma`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | shape > 0，支撐集為 ℝ。先取單位率伽瑪的自然對數 | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 對數勝算貝他分配 | [`RealDistribution.logitBeta`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | alpha、beta 皆為正，支撐集為 ℝ。對貝他變數取 logit | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 雙側伽瑪分配 | [`RealDistribution.doubleGamma`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | shape > 0，支撐集為 ℝ。單位率伽瑪乘上等機率正負號 | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 雙側 Weibull 分配 | [`RealDistribution.doubleWeibull`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | shape > 0，支撐集為 ℝ。單位尺度 Weibull 乘上等機率正負號 | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 廣義 slash 分配 | [`RealDistribution.slash`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | shape = ν > 0，預設 1，支撐集為 ℝ。標準變數為 Z / U^(1/ν) | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 雙側尺度常態分配 | [`RealDistribution.splitNormal`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | location 為接合點，leftScale、rightScale 皆為正，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 雙側尺度 Student t 分配 | [`RealDistribution.splitStudentT`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | degreesOfFreedom > 0，接合點兩側用 leftScale、rightScale，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 雙側尺度邏輯斯分配 | [`RealDistribution.splitLogistic`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | location 為接合點，leftScale、rightScale 皆為正，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 非對稱 Laplace 分配 | [`RealDistribution.asymmetricLaplace`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | 兩側指數衰減採尺度 leftScale、rightScale，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 雙側冪次指數分配 | [`RealDistribution.twoPiecePower`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | leftShape、rightShape 為兩側正冪次，另設兩側尺度，接合點密度連續，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| McDonald–Newey 廣義 t 分配 | [`RealDistribution.generalizedT`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | power = p > 0，shape = q > 0，密度正比於 (1 + abs(z)^p/q)^(−q−1/p)，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| Jones–Faddy 偏斜 t 分配 | [`RealDistribution.jonesFaddyT`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | alpha = a、beta = b 皆為正，兩側厚尾指數分別為 2a、2b，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 偏斜常態分配 | [`RealDistribution.skewNormal`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | shape = α 可正可負，標準密度為 2φ(z)Φ(αz)，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| Azzalini–Capitanio 偏斜 t 分配 | [`RealDistribution.skewT`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | degreesOfFreedom = ν > 0，shape = α 為偏斜參數，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 指數修正常態分配 | [`RealDistribution.exGaussian`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | 常態項用 mean、sd，另加率為 rate 的獨立指數變數，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 常態與 Laplace 摺積分配 | [`RealDistribution.normalLaplace`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | 常態項用 mean、sd，另加右側指數項並減左側指數項，率為 rightRate、leftRate，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| Johnson SU 分配 | [`RealDistribution.johnsonSU`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | gamma = γ，delta = δ > 0，γ + δ asinh(z) 服從標準常態，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 雙曲正弦與反雙曲正弦分配 | [`RealDistribution.sinhArcsinh`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | skewness = ε，tailweight = δ > 0，sinh(δ asinh(z) − ε) 服從標準常態，支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| Tukey λ 分配 | [`RealDistribution.tukeyLambda`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | shape = λ，λ > 0 時 z 在 [−1/λ, 1/λ]，λ ≤ 0 時支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| Tukey g 與 h 分配 | [`RealDistribution.tukeyGH`](../Sources/StatSwiftDistributions/Real/RealDistribution.swift) | g 為偏斜參數，h ≥ 0。h = 0 且 g ≠ 0 時 1 + gz ≥ 0，其餘支撐集為 ℝ | [測試](../Tests/StatSwiftDistributionsTests/Real/RealDistributionTests.swift) |
| 反正弦分配 | [`BoundedDistribution.arcsine`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | [lower, upper]，預設 [0, 1]，兩端密度為正無窮 | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| Kumaraswamy 分配 | [`BoundedDistribution.kumaraswamy`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | alpha = a、beta = b 皆為正，[lower, upper]，上尾為 (1 − t^a)^b | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| 三角分配 | [`BoundedDistribution.triangular`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | lower ≤ mode ≤ upper，支撐集為 [lower, upper] | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| 梯形分配 | [`BoundedDistribution.trapezoidal`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | lower ≤ plateauStart ≤ plateauEnd ≤ upper，支撐集為 [lower, upper] | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| PERT 分配 | [`BoundedDistribution.pert`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | [lower, upper]，mode 指定眾數，weight ≥ 0，預設權重 4 | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| Wigner 半圓分配 | [`BoundedDistribution.wignerSemicircle`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | center 為圓心，radius > 0，支撐集為 [center − radius, center + radius] | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| 冪函數分配 | [`BoundedDistribution.powerFunction`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | shape = a > 0，支撐集為 [lower, upper]，下尾為 t^a | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| 雙側冪次分配 | [`BoundedDistribution.twoSidedPower`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | shape > 0，在 [lower, upper] 內以 mode 為接合點。形狀小於 1 時接合點為谷底 | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| 對數勝算常態分配（Johnson SB） | [`BoundedDistribution.logitNormal`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | [lower, upper]，logit(t) 的平均數與標準差為 logitMean、logitSD，另提供 johnsonSB(gamma:delta:lower:upper:) | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| 升餘弦分配 | [`BoundedDistribution.raisedCosine`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | center 為中心，halfWidth > 0，支撐集為 [center − halfWidth, center + halfWidth]，預設 [−π, π] | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| 正弦分配 | [`BoundedDistribution.sine`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | [lower, upper]，預設 [0, π]，密度正比於 sin(πt) | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| U 形二次分配 | [`BoundedDistribution.uQuadratic`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | [lower, upper]，密度正比於 (t − 1/2)² | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| 對數均勻分配 | [`BoundedDistribution.logUniform`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | 0 &lt; lower &lt; upper，支撐集為 [lower, upper]，log(X) 服從均勻分配 | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| Irwin–Hall 分配 | [`BoundedDistribution.irwinHall`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | count 個獨立 U(0,1) 的和，1 ≤ count ≤ 512，支撐集為 [0, count] | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| ARGUS 分配 | [`BoundedDistribution.argus`](../Sources/StatSwiftDistributions/Real/BoundedDistribution.swift) | shape = χ > 0，支撐集為 [lower, upper]，預設 [0, 1] | [測試](../Tests/StatSwiftDistributionsTests/Real/BoundedDistributionTests.swift) |
| von Mises 分配 | [`CircularDistribution.vonMises`](../Sources/StatSwiftDistributions/Real/CircularDistribution.swift) | concentration = κ ≥ 0，密度正比於 exp(κ cos(θ − μ))，支撐集為 [μ − π, μ + π] | [測試](../Tests/StatSwiftDistributionsTests/Real/CircularDistributionTests.swift) |
| 纏繞柯西分配 | [`CircularDistribution.wrappedCauchy`](../Sources/StatSwiftDistributions/Real/CircularDistribution.swift) | concentration = ρ 為平均合向量長度，0 ≤ ρ &lt; 1，支撐集為 [μ − π, μ + π] | [測試](../Tests/StatSwiftDistributionsTests/Real/CircularDistributionTests.swift) |
| 心形分配 | [`CircularDistribution.cardioid`](../Sources/StatSwiftDistributions/Real/CircularDistribution.swift) | 0 ≤ concentration = ρ ≤ 1/2，密度正比於 1 + 2ρ cos(θ − μ)，支撐集為 [μ − π, μ + π] | [測試](../Tests/StatSwiftDistributionsTests/Real/CircularDistributionTests.swift) |
| 纏繞常態分配 | [`CircularDistribution.wrappedNormal`](../Sources/StatSwiftDistributions/Real/CircularDistribution.swift) | sd > 0 為纏繞前常態標準差，支撐集為 [μ − π, μ + π] | [測試](../Tests/StatSwiftDistributionsTests/Real/CircularDistributionTests.swift) |
| 纏繞 Laplace 分配 | [`CircularDistribution.wrappedLaplace`](../Sources/StatSwiftDistributions/Real/CircularDistribution.swift) | scale > 0 為纏繞前 Laplace 尺度，支撐集為 [μ − π, μ + π] | [測試](../Tests/StatSwiftDistributionsTests/Real/CircularDistributionTests.swift) |
| 餘弦冪次分配 | [`CircularDistribution.powerCosine`](../Sources/StatSwiftDistributions/Real/CircularDistribution.swift) | shape = a ≥ 0，密度正比於 (1 + cos(θ − μ))^a，支撐集為 [μ − π, μ + π] | [測試](../Tests/StatSwiftDistributionsTests/Real/CircularDistributionTests.swift) |
| 纏繞指數分配 | [`CircularDistribution.wrappedExponential`](../Sources/StatSwiftDistributions/Real/CircularDistribution.swift) | rate > 0 為纏繞前指數率，支撐集為 [origin, origin + 2π] | [測試](../Tests/StatSwiftDistributionsTests/Real/CircularDistributionTests.swift) |

<a id="group-discrete"></a>

## 整數、次序與等候時間

[使用方式與限制](Discrete.md)

| 分配 | Swift 入口與實作 | 參數與支撐集 | 驗證 |
| --- | --- | --- | --- |
| 點質量 | [`FiniteDiscreteDistribution.pointMass`](../Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift) | 集中於任意一個 Int 值 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/FiniteDiscreteTests.swift) |
| 伯努利 | [`FiniteDiscreteDistribution.bernoulli`](../Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift) | 成功率 p ∈ [0,1]，失敗為 0、成功為 1 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/FiniteDiscreteTests.swift) |
| 離散均勻 | [`FiniteDiscreteDistribution.uniform`](../Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift) | 從 lower 到 upper 的整數等機率，包含兩端，可涵蓋整個 Int 範圍 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/FiniteDiscreteTests.swift) |
| 負超幾何 | [`FiniteDiscreteDistribution.negativeHypergeometric`](../Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift) | N 個物件中有 M 個標記，不放回抽至第 r 個標記前的未標記數，0…N−M。r = 0 時為 0 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/FiniteDiscreteTests.swift) |
| 貝他－二項 | [`FiniteDiscreteDistribution.betaBinomial`](../Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift) | n 次試驗共用一次 Beta(α,β) 成功率，α、β > 0，成功數為 0…n | [測試](../Tests/StatSwiftDistributionsTests/Discrete/FiniteDiscreteTests.swift) |
| 類別分配 | [`DiscreteMassTable.categorical`](../Sources/StatSwiftDistributions/Discrete/DiscreteMassTable.swift) | 任意整數與非負有限權重，合併重複值，只保留正權重的整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| Benford 首位數 | [`DiscreteMassTable.benford`](../Sources/StatSwiftDistributions/Discrete/DiscreteMassTable.swift) | 基數 b ≥ 2，首位有效數字為 1…b−1，質量為 log(1+1/k) / log b | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| 有限 Zipf–Mandelbrot | [`DiscreteMassTable.zipf`](../Sources/StatSwiftDistributions/Discrete/DiscreteMassTable.swift) | k 為 1…maximum，權重 (k+offset)⁻ˢ，s ≥ 0、offset > −1 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| 卜瓦松二項 | [`DiscreteMassTable.poissonBinomial`](../Sources/StatSwiftDistributions/Discrete/SamplingTables.swift) | 獨立且成功率可相異的伯努利成功數，0…試驗數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| Ewens 相異類別數 | [`DiscreteMassTable.ewens`](../Sources/StatSwiftDistributions/Discrete/SamplingTables.swift) | 第 i+1 次出現新類別的機率為 θ/(θ+i)，θ > 0，非空樣本取 1…n，空樣本取 0 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| 佔用格數 | [`DiscreteMassTable.occupiedCategories`](../Sources/StatSwiftDistributions/Discrete/SamplingTables.swift) | n 次等機率有放回抽樣中相異類別數，1…min(n,類別數)，n = 0 時為 0 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| 首次重複抽取次數 | [`DiscreteMassTable.firstRepeat`](../Sources/StatSwiftDistributions/Discrete/SamplingTables.swift) | 等機率有放回抽取，計入首次重複那一次，2…類別數+1 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| 離散均勻次序統計量 | [`DiscreteMassTable.uniformOrderStatistic`](../Sources/StatSwiftDistributions/Discrete/SamplingTables.swift) | 獨立均勻抽取 1…maximum，取由小到大第 rank 個觀測，重複值分開排序 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| Fisher 非中央超幾何 | [`DiscreteMassTable.fisherNoncentralHypergeometric`](../Sources/StatSwiftDistributions/Discrete/SamplingTables.swift) | 一次取出 d 個，標記數 k 的超幾何權重乘 oddsᵏ，odds > 0，max(0,d+M−N)…min(d,M) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| Wallenius 非中央超幾何 | [`DiscreteMassTable.walleniusNoncentralHypergeometric`](../Sources/StatSwiftDistributions/Discrete/SamplingTables.swift) | 逐次不放回，每個剩餘標記的相對權重為 odds > 0，標記數為 max(0,d+M−N)…min(d,M) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift) |
| Wilcoxon 符號秩和 | [`DiscreteMassTable.wilcoxonSignedRank`](../Sources/StatSwiftDistributions/Discrete/RankTables.swift) | 無零差、無同秩，獨立等機率正負號下的正秩和，0…n(n+1)/2 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/RankTableTests.swift) |
| Mann–Whitney U | [`DiscreteMassTable.mannWhitney`](../Sources/StatSwiftDistributions/Discrete/RankTables.swift) | 無同秩且組別可交換，第一組秩和減最小秩和，0…mn | [測試](../Tests/StatSwiftDistributionsTests/Discrete/RankTableTests.swift) |
| 二元游程數 | [`DiscreteMassTable.runs`](../Sources/StatSwiftDistributions/Discrete/RankTables.swift) | 固定兩類數目 a、b 隨機排列，兩類皆有時取 2…min(a+b,2 min(a,b)+1)，單類取 1，空樣本取 0 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/RankTableTests.swift) |
| 隨機排列固定點數 | [`DiscreteMassTable.fixedPoints`](../Sources/StatSwiftDistributions/Discrete/RankTables.swift) | n 個相異元素均勻排列，0…n 內可達的固定點數，不可能恰為 n−1 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/RankTableTests.swift) |
| 隨機排列逆序數 | [`DiscreteMassTable.inversions`](../Sources/StatSwiftDistributions/Discrete/RankTables.swift) | n 個相異元素均勻排列，逆序對數為 0…n(n−1)/2 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/RankTableTests.swift) |
| 公平骰子總和 | [`DiscreteMassTable.diceSum`](../Sources/StatSwiftDistributions/Discrete/RankTables.swift) | n 顆各取 1…s 的獨立公平骰子，總點數為 n…n×s | [測試](../Tests/StatSwiftDistributionsTests/Discrete/RankTableTests.swift) |
| 離散三角 | [`DiscreteMassTable.triangular`](../Sources/StatSwiftDistributions/Discrete/SequenceTables.swift) | lower…upper，眾數權重為 1，兩側線性遞減至範圍外相鄰點的 0 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/SequenceTableTests.swift) |
| Conway–Maxwell–二項 | [`DiscreteMassTable.conwayMaxwellBinomial`](../Sources/StatSwiftDistributions/Discrete/SequenceTables.swift) | 0…n，權重 C(n,k)^v p^k (1−p)^(n−k)，v 為有限實數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/SequenceTableTests.swift) |
| 馬可夫二項 | [`DiscreteMassTable.markovBinomial`](../Sources/StatSwiftDistributions/Discrete/SequenceTables.swift) | 首輪及上輪失敗、成功後的成功率分別指定，成功數 0…n | [測試](../Tests/StatSwiftDistributionsTests/Discrete/SequenceTableTests.swift) |
| 最長連續成功次數 | [`DiscreteMassTable.longestSuccessRun`](../Sources/StatSwiftDistributions/Discrete/SequenceTables.swift) | n 次獨立伯努利試驗中最長的連續成功次數，0…n | [測試](../Tests/StatSwiftDistributionsTests/Discrete/SequenceTableTests.swift) |
| 伯努利樣式出現次數 | [`DiscreteMassTable.patternCount`](../Sources/StatSwiftDistributions/Discrete/SequenceTables.swift) | 長度 m 的布林樣式在 n 次試驗中出現的次數，含重疊，取 0…max(0,n−m+1) 中可達的整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/SequenceTableTests.swift) |
| Spearman 平方秩差總和 | [`DiscreteMassTable.spearmanSquaredDistance`](../Sources/StatSwiftDistributions/Discrete/SequenceTables.swift) | 無同秩且排列等機率，Σ(i−π(i))²，取 0…n(n²−1)/3 中可達的偶數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/SequenceTableTests.swift) |
| 兩樣本 Kolmogorov–Smirnov 統計量（整數化） | [`DiscreteMassTable.kolmogorovSmirnov`](../Sources/StatSwiftDistributions/Discrete/SequenceTables.swift) | 連續同分配虛無假設下的雙尾統計量 D 乘兩樣本數之積 mn，取 1…mn 中可達的整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/SequenceTableTests.swift) |
| 幾何 | [`DiscreteDistribution.geometric`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 成功率 p ∈ (0,1]，首次成功前的失敗數，從 0 起算 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| 貝他－負二項 | [`DiscreteDistribution.betaNegativeBinomial`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 一次 Beta(α,β) 成功率，取得 r 個成功前的失敗數，r 為正整數，從 0 起算 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| 對數級數 | [`DiscreteDistribution.logarithmicSeries`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 0 &lt; p &lt; 1，正整數 k 的質量正比於 pᵏ/k | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| Yule–Simon | [`DiscreteDistribution.yuleSimon`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | ρ > 0，正整數 k 的質量為 ρ B(k,ρ+1) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| Sibuya | [`DiscreteDistribution.sibuya`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 0 &lt; α ≤ 1，正整數 k 的機率為 (−1)ᵏ⁺¹ C(α,k) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| Gauss–Kuzmin | [`DiscreteDistribution.gaussKuzmin`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 正整數 k 的上尾為 log₂(1+1/(k+1)) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| ζ（無限 Zipf–Mandelbrot） | [`DiscreteDistribution.zeta`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | s > 1、offset > −1，正整數 k 的權重為 (k+offset)⁻ˢ | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| 離散 Laplace | [`DiscreteDistribution.discreteLaplace`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 整數中心，向右與向左的相鄰質量比分別為 decay 與 leftDecay，皆在 (0,1)，預設相同，取全體整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| 離散 Weibull | [`DiscreteDistribution.discreteWeibull`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 正形狀與尺度，非負整數 k 的上尾為 exp(−((k+1)/scale)^shape) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| 離散 Lomax | [`DiscreteDistribution.discreteLomax`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 正形狀與尺度，非負整數 k 的上尾為 (1+(k+1)/scale)^(−shape) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| 離散邏輯斯 | [`DiscreteDistribution.discreteLogistic`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 位置與正尺度，連續邏輯斯向下取整，取全體整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| 離散對數常態 | [`DiscreteDistribution.discreteLogNormal`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) | 對數尺度的平均與正標準差，連續對數常態向下取整，取非負整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) |
| Conway–Maxwell–Poisson | [`LatticeDistribution.conwayMaxwellPoisson`](../Sources/StatSwiftDistributions/Discrete/LatticeDistribution.swift) | 非負整數 k，權重 λ^k/(k!)^v，λ、v ≥ 0，v = 0 時 λ &lt; 1 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/LatticeDistributionTests.swift) |
| 超卜瓦松 | [`LatticeDistribution.hyperPoisson`](../Sources/StatSwiftDistributions/Discrete/LatticeDistribution.swift) | 兩參數皆正，非負整數 k 的權重為 λᵏ/Γ(k+shape) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/LatticeDistributionTests.swift) |
| Bessel | [`LatticeDistribution.bessel`](../Sources/StatSwiftDistributions/Discrete/LatticeDistribution.swift) | 階數 ν > −1、尺度 s > 0，非負整數 k 的權重為 (s/2)^(2k) / (k! Γ(k+ν+1)) | [測試](../Tests/StatSwiftDistributionsTests/Discrete/LatticeDistributionTests.swift) |
| 離散常態 | [`LatticeDistribution.discreteNormal`](../Sources/StatSwiftDistributions/Discrete/LatticeDistribution.swift) | 全體整數上的權重為原常態密度值，指定原密度的位置和正標準差 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/LatticeDistributionTests.swift) |
| Borel–Tanner（含 Borel） | [`BranchingDistribution.borel`](../Sources/StatSwiftDistributions/Discrete/BranchingDistribution.swift) | 每個個體平均子代數在 [0,1]，從 m 個祖先起算的總個體數為 m 以上整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/BranchingDistributionTests.swift) |
| 一般化卜瓦松 | [`BranchingDistribution.generalizedPoisson`](../Sources/StatSwiftDistributions/Discrete/BranchingDistribution.swift) | 初代數服從平均 λ ≥ 0 的卜瓦松，每個個體平均子代數 θ ∈ [0,1]，總個體數從 0 起算 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/BranchingDistributionTests.swift) |
| Skellam | [`CompoundCountDistribution.skellam`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) | 兩獨立卜瓦松計數之差，兩率皆正時取全體整數，一率為 0 時為單側或點質量 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift) |
| Hermite | [`CompoundCountDistribution.hermite`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) | 單次卜瓦松事件數加上整數群大小 m ≥ 2 乘獨立卜瓦松群數，非負整數，單次率為 0 時只取 m 的倍數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift) |
| Delaporte | [`CompoundCountDistribution.delaporte`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) | 獨立卜瓦松與負二項失敗數之和，成功形狀可為正實數，取非負整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift) |
| Pólya–Aeppli | [`CompoundCountDistribution.polyaAeppli`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) | 卜瓦松群數，每群為從 1 起算的幾何，0 &lt; p ≤ 1，總數取非負整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift) |
| Neyman A 型 | [`CompoundCountDistribution.neymanTypeA`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) | 卜瓦松群數，每群大小亦為卜瓦松，兩率皆非負，總數取非負整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift) |
| 卜瓦松－Lindley | [`CompoundCountDistribution.poissonLindley`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) | 用正參數 θ 的 Lindley 分配混合卜瓦松率，取非負整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift) |
| 卜瓦松－逆高斯 | [`CompoundCountDistribution.poissonInverseGaussian`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) | 混合率服從平均 μ > 0、形狀 λ > 0 的逆高斯，計數變異數為 μ+μ³/λ，取非負整數 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift) |
| 複合卜瓦松 | [`CompoundCountDistribution.compoundPoisson`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) | 卜瓦松事件數，單次非負整數損失額由 DiscreteMassTable 指定，取 0 或可達的損失額總和 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift) |
| 集滿類別等候時間 | [`WaitingTimeDistribution.couponCollector`](../Sources/StatSwiftDistributions/Discrete/WaitingTimeDistribution.swift) | 每次等機率抽取 n 類之一，集滿指定 r 類為止，從 r 起算，預設集滿全部 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/WaitingTimeTests.swift) |
| 伯努利樣式首次出現時間 | [`WaitingTimeDistribution.pattern`](../Sources/StatSwiftDistributions/Discrete/WaitingTimeDistribution.swift) | 以 true 表示成功，計入首次出現指定布林樣式的最後一次，從樣式長度起算 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/WaitingTimeTests.swift) |
| 賭徒破產吸收時間 | [`WaitingTimeDistribution.gamblerRuin`](../Sources/StatSwiftDistributions/Discrete/WaitingTimeDistribution.swift) | 從 0 與 goal 之間的整數資本出發，每次增減 1，首次碰到任一端點的可達正整數時間 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/WaitingTimeTests.swift) |
| 離散相位型 | [`WaitingTimeDistribution.phaseType`](../Sources/StatSwiftDistributions/Discrete/WaitingTimeDistribution.swift) | n 個暫態的起始機率與 n×(n+1) 轉移矩陣，最後一欄為吸收機率，取可達的正整數時間 | [測試](../Tests/StatSwiftDistributionsTests/Discrete/WaitingTimeTests.swift) |

<a id="group-vectors"></a>

## 向量、矩陣、聯合計數與排名

[使用方式與限制](Vectors.md)

| 分配 | Swift 入口與實作 | 參數與支撐集 | 驗證 |
| --- | --- | --- | --- |
| Wishart 分配 | [`WishartDistribution.wishart`](../Sources/StatSwiftDistributions/Vectors/WishartDistribution.swift) | ν > p−1，尺度 V 正定，p 階正定矩陣，平均 νV | [測試](../Tests/StatSwiftDistributionsTests/Vectors/MatrixLawTests.swift) |
| 逆 Wishart 分配 | [`WishartDistribution.inverseWishart`](../Sources/StatSwiftDistributions/Vectors/WishartDistribution.swift) | ν > p−1，尺度 V 正定，X⁻¹ 為 Wishart(ν,V⁻¹) | [測試](../Tests/StatSwiftDistributionsTests/Vectors/MatrixLawTests.swift) |
| 矩陣常態分配 | [`MatrixVariateDistribution.normal`](../Sources/StatSwiftDistributions/Vectors/MatrixVariateDistribution.swift) | 位置 M，正定列與欄共變異數 R、C，所有實數矩形矩陣 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/MatrixLawTests.swift) |
| 矩陣 t 分配 | [`MatrixVariateDistribution.studentT`](../Sources/StatSwiftDistributions/Vectors/MatrixVariateDistribution.swift) | ν > 0，位置 M，正定列與欄尺度 R、C，元素邊際為 tν | [測試](../Tests/StatSwiftDistributionsTests/Vectors/MatrixLawTests.swift) |
| 第一類矩陣貝他分配 | [`MatrixBetaDistribution.typeI`](../Sources/StatSwiftDistributions/Vectors/MatrixBetaDistribution.swift) | α、β > (p−1)/2，X 與 I−X 皆為 p 階正定矩陣 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/MatrixLawTests.swift) |
| 第二類矩陣貝他分配 | [`MatrixBetaDistribution.typeII`](../Sources/StatSwiftDistributions/Vectors/MatrixBetaDistribution.swift) | α、β > (p−1)/2，X 為 p 階正定矩陣 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/MatrixLawTests.swift) |
| LKJ 相關矩陣分配 | [`LKJDistribution.init`](../Sources/StatSwiftDistributions/Vectors/LKJDistribution.swift) | p ≥ 2，η > 0，正定相關矩陣，密度與行列式的 η−1 次方成正比 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/MatrixLawTests.swift) |
| 多元對數常態分配 | [`MultivariateLogNormalDistribution.init`](../Sources/StatSwiftDistributions/Vectors/TransformedNormals.swift) | 逐座標取對數後的平均與正定共變異數，正象限 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CompositionTests.swift) |
| 邏輯斯常態分配 | [`LogisticNormalDistribution.init`](../Sources/StatSwiftDistributions/Vectors/TransformedNormals.swift) | 對最後一類取對數比後的平均與共變異數，開單純形 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CompositionTests.swift) |
| 廣義 Dirichlet 分配 | [`GeneralizedDirichletDistribution.init`](../Sources/StatSwiftDistributions/Vectors/CompositionDistributions.swift) | 各段獨立貝他形狀 αᵢ、βᵢ > 0，開單純形 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CompositionTests.swift) |
| 貝他 Liouville 分配 | [`BetaLiouvilleDistribution.init`](../Sources/StatSwiftDistributions/Vectors/CompositionDistributions.swift) | 正的 Dirichlet 濃度及貝他徑向形狀，正向量且總和小於 1 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CompositionTests.swift) |
| 反 Dirichlet 分配 | [`InvertedDirichletDistribution.init`](../Sources/StatSwiftDistributions/Vectors/CompositionDistributions.swift) | 分子及共用分母的伽瑪形狀皆正，正象限 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CompositionTests.swift) |
| Dirichlet–多項分配 | [`DirichletMultinomialDistribution.init`](../Sources/StatSwiftDistributions/Vectors/CompoundMultinomial.swift) | 試驗次數 n ≥ 0，各類正濃度，非負整數向量總和為 n | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| 廣義 Dirichlet–多項分配 | [`GeneralizedDirichletMultinomialDistribution.init`](../Sources/StatSwiftDistributions/Vectors/CompoundMultinomial.swift) | 試驗次數 n ≥ 0，逐段貝他形狀皆正，各類計數總和為 n | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| 多元超幾何分配 | [`MultivariateHypergeometricDistribution.init`](../Sources/StatSwiftDistributions/Vectors/HypergeometricVectors.swift) | 各類母體數 mᵢ，無放回抽取 n 件，0 ≤ xᵢ ≤ mᵢ 且總和為 n | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| 多元負超幾何分配 | [`MultivariateNegativeHypergeometricDistribution.init`](../Sources/StatSwiftDistributions/Vectors/HypergeometricVectors.swift) | 達到指定標記數即停止，未標記各類計數介於 0 和其母體數之間 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| Fisher 多元非中央超幾何分配 | [`FisherMultivariateHypergeometricDistribution.init`](../Sources/StatSwiftDistributions/Vectors/FisherMultivariateHypergeometric.swift) | 各類母體數與正勝算，計數不超過母體且總和為抽取數 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| 負多項分配 | [`NegativeMultinomialDistribution.init`](../Sources/StatSwiftDistributions/Vectors/NegativeMultinomial.swift) | 成功目標 r > 0，成功率 p₀ > 0，計達標前各類非負失敗次數 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| Dirichlet–負多項分配 | [`DirichletNegativeMultinomialDistribution.init`](../Sources/StatSwiftDistributions/Vectors/NegativeMultinomial.swift) | 成功目標 r > 0，成功與失敗各類濃度皆正，非負整數向量 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| 卜瓦松多項分配 | [`PoissonMultinomialDistribution.init`](../Sources/StatSwiftDistributions/Vectors/PoissonVectors.swift) | 每列為一次類別試驗的機率，非負整數向量總和為列數 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| 共用成分多元卜瓦松分配 | [`MultivariatePoissonDistribution.init`](../Sources/StatSwiftDistributions/Vectors/PoissonVectors.swift) | 個別速率與共用速率皆非負，各計數為個別與共用之和 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| Ewens 抽樣分配 | [`EwensDistribution.init`](../Sources/StatSwiftDistributions/Vectors/EwensDistribution.swift) | 樣本數 n ≥ 1，θ > 0，大小 i 的群數 aᵢ 滿足 Σ i aᵢ = n | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CountVectorTests.swift) |
| 球面均勻分配 | [`UniformSphereDistribution.init`](../Sources/StatSwiftDistributions/Vectors/UniformGeometry.swift) | 維度 d ≥ 1，半徑 r > 0，原點為中心，向量長度為 r | [測試](../Tests/StatSwiftDistributionsTests/Vectors/DirectionalTests.swift) |
| 球體均勻分配 | [`UniformBallDistribution.init`](../Sources/StatSwiftDistributions/Vectors/UniformGeometry.swift) | 維度 d ≥ 1，半徑 r > 0，原點為中心，向量長度不超過 r | [測試](../Tests/StatSwiftDistributionsTests/Vectors/DirectionalTests.swift) |
| Stiefel 流形均勻分配 | [`UniformStiefelDistribution.init`](../Sources/StatSwiftDistributions/Vectors/UniformGeometry.swift) | p ≥ q ≥ 1，p 列 q 欄實數矩陣且欄向量為正交單位向量 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/DirectionalTests.swift) |
| 角中央高斯分配 | [`AngularCentralGaussianDistribution.init`](../Sources/StatSwiftDistributions/Vectors/UniformGeometry.swift) | 正定尺度矩陣，零均值多元常態在單位球面的方向 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/DirectionalTests.swift) |
| von Mises–Fisher 分配 | [`VonMisesFisherDistribution.init`](../Sources/StatSwiftDistributions/Vectors/PolarDistributions.swift) | 單位平均方向 μ，κ ≥ 0，單位球面，對數密度含 κμᵀx | [測試](../Tests/StatSwiftDistributionsTests/Vectors/DirectionalTests.swift) |
| 球面冪次分配 | [`PowerSphericalDistribution.init`](../Sources/StatSwiftDistributions/Vectors/PolarDistributions.swift) | 單位平均方向 μ，κ ≥ 0，單位球面，密度與 (1+μᵀx) 的 κ 次方成正比 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/DirectionalTests.swift) |
| Bingham 軸向分配 | [`BinghamDistribution.init`](../Sources/StatSwiftDistributions/Vectors/BinghamDistribution.swift) | 正交單位軸、各軸集中度全距 ≤ 500，單位球面且對蹠對稱 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/DirectionalTests.swift) |
| 高斯連接函數 | [`EllipticalCopula.gaussian`](../Sources/StatSwiftDistributions/Vectors/CopulaLaw.swift) | 正定相關矩陣，開單位超立方體，各邊際為均勻分配 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| t 連接函數 | [`EllipticalCopula.studentT`](../Sources/StatSwiftDistributions/Vectors/CopulaLaw.swift) | 自由度 ν > 0 與正定相關矩陣，開單位超立方體 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Clayton 連接函數 | [`ArchimedeanCopula.clayton`](../Sources/StatSwiftDistributions/Vectors/ArchimedeanCopula.swift) | 2 至 256 維，0 ≤ θ ≤ 10⁶，開單位超立方體 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Gumbel 連接函數 | [`ArchimedeanCopula.gumbel`](../Sources/StatSwiftDistributions/Vectors/ArchimedeanCopula.swift) | 2 至 256 維，1 ≤ θ ≤ 10⁴，開單位超立方體 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Frank 連接函數 | [`ArchimedeanCopula.frank`](../Sources/StatSwiftDistributions/Vectors/ArchimedeanCopula.swift) | 2 至 256 維，0 ≤ θ ≤ 30，開單位超立方體 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Farlie–Gumbel–Morgenstern 連接函數 | [`BivariateCopula.farlieGumbelMorgenstern`](../Sources/StatSwiftDistributions/Vectors/BivariateCopula.swift) | −1 ≤ θ ≤ 1，開單位正方形 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Ali–Mikhail–Haq 連接函數 | [`BivariateCopula.aliMikhailHaq`](../Sources/StatSwiftDistributions/Vectors/BivariateCopula.swift) | −1 ≤ θ ≤ 1，開單位正方形 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Plackett 連接函數 | [`BivariateCopula.plackett`](../Sources/StatSwiftDistributions/Vectors/BivariateCopula.swift) | 勝算比介於 10⁻¹⁰ 和 10¹⁰，開單位正方形 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Joe 連接函數 | [`BivariateCopula.joe`](../Sources/StatSwiftDistributions/Vectors/BivariateCopula.swift) | 1 ≤ θ ≤ 10⁴，開單位正方形 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Galambos 連接函數 | [`BivariateCopula.galambos`](../Sources/StatSwiftDistributions/Vectors/BivariateCopula.swift) | 0 ≤ θ ≤ 10⁴，開單位正方形 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| Hüsler–Reiss 連接函數 | [`BivariateCopula.huslerReiss`](../Sources/StatSwiftDistributions/Vectors/BivariateCopula.swift) | 10⁻⁶ ≤ λ ≤ 10⁴，使用 λ + log(x/y)/(2λ)，開單位正方形 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CopulaTests.swift) |
| 多元偏態常態分配 | [`SkewEllipticalDistribution.normal`](../Sources/StatSwiftDistributions/Vectors/SkewEllipticalDistribution.swift) | 位置、正定尺度與逐座標標準化後的偏態係數，實數向量 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/RealVectorTests.swift) |
| 多元偏態 t 分配 | [`SkewEllipticalDistribution.studentT`](../Sources/StatSwiftDistributions/Vectors/SkewEllipticalDistribution.swift) | ν > 0，位置、正定尺度與偏態係數，實數向量 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/RealVectorTests.swift) |
| 多元冪指數分配 | [`RadialDistribution.powerExponential`](../Sources/StatSwiftDistributions/Vectors/RadialDistribution.swift) | 位置、正定尺度、冪次 p > 0，白化半徑 r 的密度因子為 exp(−rᵖ/2) | [測試](../Tests/StatSwiftDistributionsTests/Vectors/RealVectorTests.swift) |
| 多元 Pearson 第二類分配 | [`RadialDistribution.pearsonII`](../Sources/StatSwiftDistributions/Vectors/RadialDistribution.swift) | 位置、正定尺度、形狀 a > 0，白化半徑 r &lt; 1 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/RealVectorTests.swift) |
| 多元 slash 分配 | [`RadialDistribution.slash`](../Sources/StatSwiftDistributions/Vectors/RadialDistribution.swift) | 位置、正定尺度、形狀 a > 0，標準常態向量除以 U^(1/a) 後做仿射變換 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/RealVectorTests.swift) |
| Marshall–Olkin 二元指數分配 | [`MarshallOlkinExponentialDistribution.init`](../Sources/StatSwiftDistributions/Vectors/MarshallOlkinExponential.swift) | 個別與共同衝擊率非負，兩個邊際速率皆正，非負平面含對角奇異成分 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/RealVectorTests.swift) |
| 二元編碼 Ising 分配 | [`BinaryIsingDistribution.init`](../Sources/StatSwiftDistributions/Vectors/BinaryVectors.swift) | 外場、對稱且對角為零的交互作用矩陣，1 至 18 個 0 或 1 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CombinatorialTests.swift) |
| 有限行列式點過程 | [`DeterminantalPointProcessDistribution.init`](../Sources/StatSwiftDistributions/Vectors/BinaryVectors.swift) | 正定 L 或特徵矩陣 F 令 L = FFᵀ，子集合的 0、1 指標向量 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CombinatorialTests.swift) |
| Plackett–Luce 排名分配 | [`PlackettLuceDistribution.init`](../Sources/StatSwiftDistributions/Vectors/RankingDistributions.swift) | 各物件正權重，編號從 0 起的完整排列 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CombinatorialTests.swift) |
| Mallows 排列分配 | [`MallowsDistribution.init`](../Sources/StatSwiftDistributions/Vectors/RankingDistributions.swift) | 中心排列與非負離散度，以 Kendall 逆序對數為距離的完整排列 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CombinatorialTests.swift) |
| 固定邊際列聯表分配 | [`ContingencyTableDistribution.init`](../Sources/StatSwiftDistributions/Vectors/ContingencyTableDistribution.swift) | 列、欄各自總和指定且全表總和相同並為正，非負整數矩陣 | [測試](../Tests/StatSwiftDistributionsTests/Vectors/CombinatorialTests.swift) |

<a id="group-noncentral"></a>

## 非中央分配與檢定統計量

[使用方式與限制](Noncentral.md)

| 分配 | Swift 入口與實作 | 參數與支撐集 | 驗證 |
| --- | --- | --- | --- |
| 非中央 t 分配 | [`NoncentralDistribution.studentT`](../Sources/StatSwiftDistributions/Noncentral/NoncentralT.swift) | 自由度 ν > 0、帶正負號的常態位移 δ，實數全域 | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/NoncentralDistributionTests.swift) |
| 非中央 F 分配 | [`NoncentralDistribution.fisherF`](../Sources/StatSwiftDistributions/Noncentral/NoncentralRatio.swift) | 分子與分母自由度皆正，分子非中央參數 λ ≥ 0，[0, ∞) | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/NoncentralDistributionTests.swift) |
| 非中央貝他分配 | [`NoncentralDistribution.beta`](../Sources/StatSwiftDistributions/Noncentral/NoncentralRatio.swift) | 形狀 α、β > 0，分子非中央參數 λ ≥ 0，[0, 1] | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/NoncentralDistributionTests.swift) |
| 雙非中央 F 分配 | [`NoncentralDistribution.doublyNoncentralF`](../Sources/StatSwiftDistributions/Noncentral/NoncentralRatio.swift) | 分子與分母自由度皆正，各有非負非中央參數，[0, ∞) | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/NoncentralDistributionTests.swift) |
| 雙非中央貝他分配 | [`NoncentralDistribution.doublyNoncentralBeta`](../Sources/StatSwiftDistributions/Noncentral/NoncentralRatio.swift) | 形狀 α、β > 0，兩個卡方各有非負非中央參數，[0, 1] | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/NoncentralDistributionTests.swift) |
| 卡方加權和（常態二次型） | [`WeightedChiSquareDistribution.init`](../Sources/StatSwiftDistributions/Noncentral/WeightedChiSquare.swift) | 權重 wᵢ 可正可負，自由度 νᵢ > 0，非中央參數 δᵢ ≥ 0，常態標準差 σ ≥ 0。權重皆正且 σ = 0 時為 [0, ∞)，皆負時為 (−∞, 0]，其餘為實數全域 | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/QuadraticFormTests.swift) |
| 兩個相關常態的乘積 | [`ProductNormalDistribution.init`](../Sources/StatSwiftDistributions/Noncentral/ProductNormal.swift) | 兩個平均數、兩個正標準差，相關係數 −1 &lt; ρ &lt; 1，實數全域，原點密度發散 | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/QuadraticFormTests.swift) |
| 學生化全距分配 | [`TestStatisticDistribution.studentizedRange`](../Sources/StatSwiftDistributions/Noncentral/StudentizedRange.swift) | 組數 k ≥ 2，ν > 0 或正無窮，[0, ∞) | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/StudentizedRangeTests.swift) |
| 多對一比較的最大 t 統計量（Dunnett 單尾） | [`TestStatisticDistribution.dunnettOneSided`](../Sources/StatSwiftDistributions/Noncentral/Dunnett.swift) | −1 &lt; λᵢ &lt; 1，相關係數 λᵢλⱼ，ν > 0 或正無窮，實數全域 | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/DunnettTests.swift) |
| 多對一比較的最大絕對 t 統計量（Dunnett 雙尾），含學生化最大模數 | [`TestStatisticDistribution.dunnettTwoSided`](../Sources/StatSwiftDistributions/Noncentral/Dunnett.swift) | −1 &lt; λᵢ &lt; 1，相關係數 λᵢλⱼ，ν > 0 或正無窮，[0, ∞) | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/DunnettTests.swift) |
| 有限樣本單側 Kolmogorov–Smirnov 分配 | [`TestStatisticDistribution.kolmogorovSmirnovOneSided`](../Sources/StatSwiftDistributions/Noncentral/FiniteKS.swift) | 1 ≤ n ≤ 100,000，未乘 √n 的 D⁺ 或 D⁻，[0, 1] | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/FiniteKSTests.swift) |
| 有限樣本雙側 Kolmogorov–Smirnov 分配 | [`TestStatisticDistribution.kolmogorovSmirnovTwoSided`](../Sources/StatSwiftDistributions/Noncentral/FiniteKS.swift) | 1 ≤ n ≤ 512，未乘 √n 的 D，[1/(2n), 1] | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/FiniteKSTests.swift) |
| Cramér–von Mises 極限分配 | [`TestStatisticDistribution.cramerVonMisesLimit`](../Sources/StatSwiftDistributions/Noncentral/BridgeStatistic.swift) | 虛無分配完全指定，統計量 W²，[0, ∞) | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/BridgeStatisticTests.swift) |
| Anderson–Darling 極限分配 | [`TestStatisticDistribution.andersonDarlingLimit`](../Sources/StatSwiftDistributions/Noncentral/BridgeStatistic.swift) | 虛無分配完全指定，統計量 A²，[0, ∞) | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/BridgeStatisticTests.swift) |
| Kuiper 極限分配 | [`TestStatisticDistribution.kuiperLimit`](../Sources/StatSwiftDistributions/Noncentral/BridgeStatistic.swift) | 統計量 √n (D⁺ + D⁻)，[0, ∞) | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/BridgeStatisticTests.swift) |
| Watson U² 極限分配 | [`TestStatisticDistribution.watsonU2Limit`](../Sources/StatSwiftDistributions/Noncentral/BridgeStatistic.swift) | 扣除平均差後的平方積分，[0, ∞) | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/BridgeStatisticTests.swift) |
| Pearson 樣本相關係數分配 | [`TestStatisticDistribution.pearsonCorrelation`](../Sources/StatSwiftDistributions/Noncentral/SampleCorrelation.swift) | 二元常態，n ≥ 3，母體相關 −1 &lt; ρ &lt; 1，[−1, 1] | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/CorrelationDistributionTests.swift) |
| 樣本複相關係數平方分配 | [`TestStatisticDistribution.multipleRSquared`](../Sources/StatSwiftDistributions/Noncentral/SampleRSquared.swift) | 隨機預測變數 k ≥ 1，n ≥ k + 2，母體 R² ∈ [0, 1)，[0, 1] | [測試](../Tests/StatSwiftDistributionsTests/Noncentral/CorrelationDistributionTests.swift) |

<a id="group-composite"></a>

## 混合、截斷、設限與其餘組合

[使用方式與限制](Composite.md)

| 分配 | Swift 入口與實作 | 參數與支撐集 | 驗證 |
| --- | --- | --- | --- |
| 連續有限混合分配 | [`ContinuousMixture.init(components:weights:)`](../Sources/StatSwiftDistributions/Composite/FiniteMixtures.swift) | 異質連續成分的非負相對權重或 logWeights，支撐集為正權重成分的聯集 | [測試](../Tests/StatSwiftDistributionsTests/Composite/MixtureTests.swift) |
| 整數有限混合分配 | [`IntegerMixture.init(components:weights:)`](../Sources/StatSwiftDistributions/Composite/FiniteMixtures.swift) | 異質整數成分的非負相對權重或 logWeights，支撐集可含負數與間隔 | [測試](../Tests/StatSwiftDistributionsTests/Composite/MixtureTests.swift) |
| 原子與連續混合分配 | [`MixedDistribution.init(components:weights:)`](../Sources/StatSwiftDistributions/Composite/MixedDistribution.swift) | 原子、連續與混合成分的加權聯集，單一原子可用 MixedDistribution.spikeAndSlab | [測試](../Tests/StatSwiftDistributionsTests/Composite/MixtureTests.swift) |
| Tweedie 複合卜瓦松–伽瑪分配 | [`TweedieDistribution.init(mean:dispersion:power:)`](../Sources/StatSwiftDistributions/Composite/Tweedie.swift) | 平均數 μ > 0，離散參數 φ > 0，冪次 1 &lt; p &lt; 2，變異數 φμᵖ，在 0 有原子，其餘為 (0, ∞) 的連續部分 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TweedieTests.swift) |
| 區間截斷連續分配 | [`TruncatedContinuous.init(_:lower:upper:)`](../Sources/StatSwiftDistributions/Composite/TruncatedContinuous.swift) | 給定 a ≤ X ≤ b，要求 a &lt; b 且區間機率為正，允許單側無界 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TruncationTests.swift) |
| 區間截斷整數分配 | [`TruncatedInteger.init(_:lower:upper:)`](../Sources/StatSwiftDistributions/Composite/TruncatedInteger.swift) | 保留含兩端的整數區間，nil 表示該側無限制，保留率須為正 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TruncationTests.swift) |
| 設限連續分配 | [`CensoredContinuous.init(_:lower:upper:)`](../Sources/StatSwiftDistributions/Composite/Censored.swift) | Y = min(max(X,a),b)，內部為原連續密度，有限界限可含原子 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TruncationTests.swift) |
| 設限整數分配 | [`CensoredInteger.init(_:lower:upper:)`](../Sources/StatSwiftDistributions/Composite/Censored.swift) | Y = min(max(X,a),b)，整數端點集中對應含等號的尾機率，nil 省略單側 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TruncationTests.swift) |
| 零膨脹計數分配 | [`ZeroModifiedCount.zeroInflated`](../Sources/StatSwiftDistributions/Composite/ZeroModifiedCount.swift) | 額外零權重 w ∈ [0,1]，其餘從非負整數原分配抽取 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TransformationTests.swift) |
| 門檻計數分配 | [`ZeroModifiedCount.hurdle`](../Sources/StatSwiftDistributions/Composite/ZeroModifiedCount.swift) | 總零機率 w ∈ [0,1]，其餘取非負整數分配條件於 X > 0 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TransformationTests.swift) |
| 仿射連續分配 | [`AffineContinuous.init(_:location:scale:)`](../Sources/StatSwiftDistributions/Composite/Affine.swift) | 位置與非零尺度均有限，原支撐集經 y = location + scale × x 映射 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TransformationTests.swift) |
| 仿射整數分配 | [`AffineInteger.init(_:location:scale:)`](../Sources/StatSwiftDistributions/Composite/Affine.swift) | 整數位置與非零整數尺度，支撐集為變換後的整數格點 | [測試](../Tests/StatSwiftDistributionsTests/Composite/TransformationTests.swift) |
| 連續次序統計量分配 | [`ContinuousOrderStatistic.init(_:rank:sampleSize:)`](../Sources/StatSwiftDistributions/Composite/OrderStatistics.swift) | n 次獨立同分配樣本的第 k 小值，1 ≤ k ≤ n，沿用原支撐集 | [測試](../Tests/StatSwiftDistributionsTests/Composite/OrderStatisticTests.swift) |
| 整數次序統計量分配 | [`IntegerOrderStatistic.init(_:rank:sampleSize:)`](../Sources/StatSwiftDistributions/Composite/OrderStatistics.swift) | 第 k 小整數值，同值各佔一個名次，1 ≤ k ≤ n，沿用原支撐集 | [測試](../Tests/StatSwiftDistributionsTests/Composite/OrderStatisticTests.swift) |
| 獨立連續變數最小值分配 | [`ContinuousExtremum.init(minimumOf:)`](../Sources/StatSwiftDistributions/Composite/IndependentExtrema.swift) | 非空獨立成分，可異質，支撐集上下端分別取各自最小值 | [測試](../Tests/StatSwiftDistributionsTests/Composite/OrderStatisticTests.swift) |
| 獨立連續變數最大值分配 | [`ContinuousExtremum.init(maximumOf:)`](../Sources/StatSwiftDistributions/Composite/IndependentExtrema.swift) | 非空獨立成分，可異質，支撐集上下端分別取各自最大值 | [測試](../Tests/StatSwiftDistributionsTests/Composite/OrderStatisticTests.swift) |
| 獨立整數變數最小值分配 | [`IntegerExtremum.init(minimumOf:)`](../Sources/StatSwiftDistributions/Composite/IndependentExtrema.swift) | 非空獨立整數成分，所有可能的最小值，同值質量只計一次 | [測試](../Tests/StatSwiftDistributionsTests/Composite/OrderStatisticTests.swift) |
| 獨立整數變數最大值分配 | [`IntegerExtremum.init(maximumOf:)`](../Sources/StatSwiftDistributions/Composite/IndependentExtrema.swift) | 非空獨立整數成分，所有可能的最大值，同值質量只計一次 | [測試](../Tests/StatSwiftDistributionsTests/Composite/OrderStatisticTests.swift) |
