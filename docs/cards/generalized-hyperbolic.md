---
id: 01a2ac59-3342-751e-8431-b4fbdfaa6bc0
key: generalized-hyperbolic
title: 廣義雙曲分配
implementation:
  package: StatSwiftDistributions
  api: GeneralizedHyperbolicDistribution.init
  source: Sources/StatSwiftDistributions/Real/GeneralizedHyperbolic.swift
  test: Tests/StatSwiftDistributionsTests/Real/GeneralizedHyperbolicTests.swift
  test_name: reference
other_implementations:
- package: StatSwiftDistributions
  api: GeneralizedHyperbolicDistribution.normalInverseGaussian
  source: Sources/StatSwiftDistributions/Real/GeneralizedHyperbolic.swift
  test: Tests/StatSwiftDistributionsTests/Real/GeneralizedHyperbolicTests.swift
  test_name: inverseGaussian
- package: StatSwiftDistributions
  api: GeneralizedHyperbolicDistribution.varianceGamma
  source: Sources/StatSwiftDistributions/Real/GeneralizedHyperbolic.swift
  test: Tests/StatSwiftDistributionsTests/Real/GeneralizedHyperbolicTests.swift
  test_name: varianceGamma
references:
- Barndorff-Nielsen（1977），Exponentially decreasing distributions for the logarithm of particle size，Proceedings of the Royal Society of London A，353，401–419。
- Barndorff-Nielsen（1997），Normal inverse Gaussian distributions and stochastic volatility modelling，Scandinavian Journal of Statistics，24，1–13。
- Madan、Carr 與 Chang（1998），The variance gamma process and option pricing，European Finance Review，2，79–105。
formula_cards: []
---

# 廣義雙曲分配

## 問題和適用條件

報酬率或測量誤差的尾端比常態厚、左右又不對稱時，可用這個分配描述單一連續變數。常態逆高斯與變異伽瑪是其中兩個常用特例。

尾端大致以指數速率衰減，所有次方的動差都有限。資料有冪次尾時改用 t 類分配。這個入口只計算已知參數的分配，不估計參數。不同 λ、α、δ 可能給出很接近的密度，由資料估計全部參數時常不穩定。

## 統計規則

混合表示法為

$$X\mid W\sim N(\mu+\beta W,\ W),\qquad f_W(w)\propto w^{\lambda-1}\exp\{-(\delta^2/w+\gamma^2w)/2\},\qquad \gamma=\sqrt{\alpha^2-\beta^2}.$$

令 $q=\sqrt{\delta^2+(x-\mu)^2}$，密度為

$$f(x)=\frac{(\gamma/\delta)^\lambda}{\sqrt{2\pi}\,K_\lambda(\delta\gamma)}\left(\frac{q}{\alpha}\right)^{\lambda-1/2}K_{\lambda-1/2}(\alpha q)\,e^{\beta(x-\mu)}.$$

| 分配 | 條件 | 入口 |
| --- | --- | --- |
| 雙曲 | λ = 1 | `init` |
| 常態逆高斯 | λ = −1/2 | `normalInverseGaussian` |
| 變異伽瑪 | δ = 0，λ > 0 | `varianceGamma` |

變異伽瑪入口使用 $X=\mu+\theta G+\sigma\sqrt G Z$，G 的平均為 1、變異數為 ν。換算為 $\lambda=1/\nu$、$\beta=\theta/\sigma^2$、$\gamma^2=2/(\nu\sigma^2)$。

$$E(X)=\mu+\beta E(W),\qquad \mathrm{Var}(X)=E(W)+\beta^2\,\mathrm{Var}(W).$$

上尾由 $P(X>x)=E[\Phi((\mu+\beta W-x)/\sqrt W)]$ 計算。

## 使用範例

```swift
import StatSwiftDistributions
let returns = try GeneralizedHyperbolicDistribution.normalInverseGaussian(
    steepness: 60, asymmetry: -5, scale: 0.012, location: 0.001
)
let m = try returns.moments()
let loss = try returns.quantile(0.01)
let normal = try ContinuousDistribution.normal(mean: m.mean!, sd: m.variance!.squareRoot()).quantile(0.01)
print(loss, normal)   // 相同平均數與變異數下，前者的第 1 百分位數較低
```

α 不大於 |β|、δ 為負，或 δ = 0 而 λ 不為正時，擲出 `ProbabilityError.invalidParameter`。變異伽瑪在 λ ≤ 1/2 時，位置點的密度為正無窮。

## 驗證依據

- 十一組密度與雙尾對照[直接對密度積分](../../Validation/references/generalized_hyperbolic.py)，貝索函數由 mpmath 計算，和實作的混合積分不同。
- λ = 1、δ = 0 對照非對稱拉普拉斯的解析密度與尾機率，含深尾。
- λ = 1/2、δ = 0 對照兩個獨立標準常態的乘積，λ = −1/2 對照動差公式與尺度變換。
- 參數增大時對照常態極限，並以固定種子抽樣核對分位數。

[實作](../../Sources/StatSwiftDistributions/Real/GeneralizedHyperbolic.swift) · [測試](../../Tests/StatSwiftDistributionsTests/Real/GeneralizedHyperbolicTests.swift)
