---
id: 01a2ac51-02b8-775c-8c62-4698a079ee0d
key: tweedie
title: Tweedie 複合卜瓦松–伽瑪分配
implementation:
  package: StatSwiftDistributions
  api: TweedieDistribution.init(mean:dispersion:power:)
  source: Sources/StatSwiftDistributions/Composite/Tweedie.swift
  test: Tests/StatSwiftDistributionsTests/Composite/TweedieTests.swift
  test_name: reference
references:
- Jørgensen（1987），Exponential dispersion models，Journal of the Royal Statistical Society Series B，49，127–162。
- Dunn 與 Smyth（2005），Series evaluation of Tweedie exponential dispersion model densities，Statistics and Computing，15，267–280。
- Dunn 與 Smyth（2008），Evaluation of Tweedie exponential dispersion model densities by Fourier inversion，Statistics and Computing，18，73–86。
formula_cards: []
---

# Tweedie 複合卜瓦松–伽瑪分配

## 問題和適用條件

保險理賠總額、每日降雨量這類資料常有許多剛好為零的觀測，其餘為正的連續值。這個分配以同一組參數描述零的比例與正值的大小。

資料可視為卜瓦松次事件的金額總和，金額互相獨立且服從同一伽瑪分配，次數與金額獨立。零的比例由 μ、φ、p 決定，不能另外設定。零的比例和正值需要各自的參數時，請用 `MixedDistribution`。

## 統計規則

$$X=\sum_{j=1}^{N}Y_j,\qquad N\sim\mathrm{Poisson}(\lambda),\quad Y_j\sim\mathrm{Gamma}(\text{形狀 }\alpha,\text{尺度 }\theta),$$

$$\lambda=\frac{\mu^{2-p}}{\phi(2-p)},\qquad \alpha=\frac{2-p}{p-1},\qquad \theta=\phi(p-1)\mu^{p-1},\qquad 1<p<2.$$

$$E(X)=\mu,\qquad \mathrm{Var}(X)=\phi\mu^p,\qquad P(X=0)=e^{-\lambda}.$$

$x>0$ 時的密度與機率為

$$f(x)=\sum_{n\ge1}\frac{e^{-\lambda}\lambda^n}{n!}\,g_{n\alpha,\theta}(x),\qquad P(X\le x)=e^{-\lambda}+\sum_{n\ge1}\frac{e^{-\lambda}\lambda^n}{n!}\,G_{n\alpha,\theta}(x),$$

$g$、$G$ 是伽瑪的密度與累積機率。概似對零使用原子機率，對正值使用密度，所以相同資料才能比較概似值。

## 使用範例

```swift
import StatSwiftDistributions
let rain = try TweedieDistribution(mean: 2, dispersion: 1, power: 1.5)
let dry = try rain.probability(of: 0)
let heavy = try rain.tails(at: 5).upper
let fit = try rain.logLikelihood([0, 0, 1.3, 4.2])
print(dry, heavy, fit)   // 零的機率為 exp(−2√2)，約 0.0591
```

平均數或離散參數不為正，或冪次不在 1 與 2 之間時，擲出 `ProbabilityError.invalidParameter`。級數或積分未收斂時擲出 `ProbabilityError.didNotConverge`。

## 驗證依據

- 九組密度與雙尾對照[四十位數級數](../../Validation/references/tweedie.py)，含 p 接近 1 與 2、遠尾，以及級數與反演切換點的兩側。
- 原子機率、變異數、p = 3/2 時的原點密度有解析對照。
- 離散參數極小時對照常態極限，並以固定種子抽樣核對平均數、零的比例與上尾比例。

[實作](../../Sources/StatSwiftDistributions/Composite/Tweedie.swift) · [測試](../../Tests/StatSwiftDistributionsTests/Composite/TweedieTests.swift)
