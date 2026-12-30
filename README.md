# StatSwiftDistributions

Swift 的機率分配與可重現抽樣。用分配本身表達參數和支撐集，模型、估計規則與數值求解各自由使用端指定。套件可單獨使用，沒有其他 Swift 套件相依。Swift 6.0 以上，macOS 14 以上。

[分配索引](docs/DistributionIndex.md)可用中文名稱或 Swift 型別查詢 246 個具名入口與 18 種組合方式。每筆都列出參數、支撐集、實作與測試。部分分配互為特例。若要匯入自己的文件或分析工具，可直接讀取 [JSON 目錄](docs/distributions.json)。

| 想解決的問題 | 選擇分配 |
| --- | --- |
| 失效時間、超額損失、振幅 | [正值、壽命與可靠度](docs/Positive.md) |
| 極值、偏態、比例、角度 | [實軸、有限區間與圓形](docs/Real.md) |
| 非等機率計數、排列、首次到達 | [離散分配](docs/Discrete.md) |
| 相關矩陣、聯合計數、方向、排名 | [多元與矩陣分配](docs/Vectors.md) |
| 檢定力、多重比較、相關係數與適合度 | [非中央分配與統計量](docs/Noncentral.md) |
| 零膨脹、觀測界限、成分混合、最大值 | [組合分配](docs/Composite.md) |

[大自由度的尾機率與分位數](docs/LargeShapeTails.md)說明中央 t、F 和貝他分配共用的補數運算、何時須重算，以及 60 組高精度核對。

## 序位、混合與比較資料

- [二元標準常態的對數矩形機率](docs/cards/bivariate-normal-rectangle.md)可直接建立序位列聯表，同時取得各格對上下界及相關係數的對數梯度。
- [高斯 copula 聯合概似](docs/cards/gaussian-copula-likelihood.md)支援兩個整數邊際，或連續與整數各一個邊際。
- [條件秩分配](docs/cards/conditional-rank.md)處理 Mann–Whitney 與 Wilcoxon 的同秩，並可指定零差處理方式。
- [部分排名與成對選擇](docs/cards/partial-ranking.md)依給定的候選集合計算前 k 名或兩個項目間的勝負機率。

## 快速開始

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

[教材方法卡](docs/cards)整理常用分配的定義、支撐集和可重現的數值對照。相同率的卜瓦松計數可先建立[反演表](docs/cards/poisson-inversion-table.md)，把重複建表改為一次準備、多次二分搜尋。

```swift
import StatSwiftDistributions

let table = try PoissonInversionTable(rate: 18.69)
var rng = SimulationRNG(seed: 566)
let sample = (0..<13).map { _ in table.sample(using: &rng) }
print(sample)
```

由套件根目錄執行 `swift run --package-path Validation -c release PoissonComparison` 可在自己的電腦比較。每輪 65,000 筆，共 12 輪交錯順序，初始準備計入總時間。測試逐一比較輸出、下一個亂數、平均和變異數。量測資料的每一列分別記錄時間、種子、抽樣筆數和平均的蒙地卡羅標準誤。重播同一條路徑不會增加有效樣本數。計算完整尾端機率仍應使用 `CountDistribution.poisson`。

- `ContinuousLaw` 提供 `density(at:)` 與 `logDensity(at:)`。基礎型別 `ContinuousDistribution` 包含常態、伽瑪、貝他、Student t、F、逆伽瑪、中央與非中央卡方、Pareto、均勻、指數、Weibull、對數常態、邏輯斯、柯西和 Laplace。
- `IntegerLaw` 提供 `probability(of:)` 與 `logProbability(of:)`。基礎型別 `CountDistribution` 包含二項、卜瓦松、負二項與超幾何。
- 一維分配都能查詢 `cdf`、`tails(at:)`、`quantile`、`moments`，依同一分配計算獨立觀測的 `logLikelihood`，或用 `sample(using:)` 抽樣。下尾包含指定值，上尾為嚴格大於。可直接傳入上尾機率，避免低於機器精度時被 1 減掉。對數尾機率在一般機率已下溢時仍可能有限。
- `EllipticalDistribution` 在多元常態與 t 上提供密度、對觀測值的對數密度梯度、Mahalanobis 距離平方與抽樣。`DirichletDistribution` 和 `MultinomialDistribution` 提供聯合密度或質量、平均向量、共變異數與抽樣。多元分配沒有一維分位數介面。

伽瑪使用形狀和率，逆伽瑪使用形狀和尺度。Weibull 分配物件用尺度，舊有亂數函式的 `rate` 等於尺度的負形狀次方。負二項計算達到指定成功次數前的失敗數。不存在有限動差時 `mean` 或 `variance` 為 `nil`。端點密度採單側極限。不可積、參數不合法、超出可表示範圍和級數沒有收斂會分別回報錯誤。

## 實作與驗證

[亂數產生、包絡與第 2 章演算法](docs/RandomGeneration.md) 對照 Robert 與 Casella 第二版的 A.3 至 A.18 及附錄 A。參考 [NIST DLMF 的不完全貝他函數](https://dlmf.nist.gov/8.17#v)、[伽瑪級數](https://dlmf.nist.gov/8.7)、[伽瑪連分數](https://dlmf.nist.gov/8.9)和[互補誤差函數](https://dlmf.nist.gov/7.12#i)。

執行 `swift test` 或 `swift test -c release`。測試含固定種子、R 的獨立數值、有限母體完整列舉、端點及極小尾機率。一般建置與使用均不需要 R。

維護目錄時請先更新 `docs/distributions.json`，再執行 `python3 Tools/distribution_index.py`。加上 `--check` 可比對索引內容及實作、測試路徑，保留原檔。
