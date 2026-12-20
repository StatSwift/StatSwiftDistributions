# StatSwiftDistributions

Swift 的機率分配與可重現抽樣。用分配本身表達參數和支撐集，模型、估計規則與數值求解各自由使用端指定。套件可單獨使用，沒有其他 Swift 套件相依。Swift 6.0 以上，macOS 14 以上。

```swift
import StatSwiftDistributions

let posterior = ContinuousDistribution.beta(alpha: 3, beta: 9)
let pr = try posterior.tails(at: 0.3)
let interval = try (posterior.quantile(0.025), posterior.quantile(0.025, upperTail: true))
var rng = SimulationRNG(seed: 4815)
let sample = try posterior.sample(count: 1_000, using: &rng)
print(pr.upper, interval, sample.count)

let arrivals = CountDistribution.poisson(rate: 2)
let probability = try arrivals.probability(of: 4)
let logLikelihood = try arrivals.logLikelihood([1, 4, 0, 3])
print(probability, logLikelihood)
```

## 分配介面

- `ContinuousLaw` 提供 `density(at:)` 與 `logDensity(at:)`。基礎型別 `ContinuousDistribution` 包含常態、伽瑪、貝他、Student t、F、逆伽瑪、中央與非中央卡方、Pareto、均勻、指數、Weibull、對數常態、邏輯斯、柯西和 Laplace。
- `IntegerLaw` 提供 `probability(of:)` 與 `logProbability(of:)`。基礎型別 `CountDistribution` 包含二項、卜瓦松、負二項與超幾何。
- 一維分配都能查詢 `cdf`、`tails(at:)`、`quantile`、`moments`，依同一分配計算獨立觀測的 `logLikelihood`，或用 `sample(using:)` 抽樣。下尾包含指定值，上尾為嚴格大於。可直接傳入上尾機率，避免低於機器精度時被 1 減掉。對數尾機率在一般機率已下溢時仍可能有限。
- `EllipticalDistribution` 在多元常態與 t 上提供密度、對觀測值的對數密度梯度、Mahalanobis 距離平方與抽樣。`DirichletDistribution` 和 `MultinomialDistribution` 提供聯合密度或質量、平均向量、共變異數與抽樣。多元分配沒有一維分位數介面。

伽瑪使用形狀和率，逆伽瑪使用形狀和尺度。Weibull 分配物件用尺度，舊有亂數函式的 `rate` 等於尺度的負形狀次方。負二項計算達到指定成功次數前的失敗數。不存在有限動差時 `mean` 或 `variance` 為 `nil`。端點密度採單側極限。不可積、參數不合法、超出可表示範圍和級數沒有收斂會分別回報錯誤。

## 實作與驗證

[亂數產生、包絡與第 2 章演算法](docs/RandomGeneration.md) 對照 Robert 與 Casella 第二版的 A.3 至 A.18 及附錄 A。參考 [NIST DLMF 的不完全貝他函數](https://dlmf.nist.gov/8.17#v)、[伽瑪級數](https://dlmf.nist.gov/8.7)、[伽瑪連分數](https://dlmf.nist.gov/8.9)和[互補誤差函數](https://dlmf.nist.gov/7.12#i)。

執行 `swift test` 或 `swift test -c release`。測試含固定種子、R 的獨立數值、有限母體完整列舉、端點及極小尾機率。一般建置與使用均不需要 R。
