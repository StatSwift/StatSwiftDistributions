# 一維組合分配

下尾為 P(X ≤ x)，上尾為 P(X > x)。分位數取最左側符合條件的支撐點。要求極小上尾時直接傳入 `upperTail: true`，可避免先計算 1 − p 而遺失尾端。各型別皆可查 `tails(at:)`、`cdf`、`quantile`、`moments()`、`logLikelihood`，並以 `SimulationRNG` 抽樣。建構時會檢查參數。

| 使用情境 | 連續分配 | 整數分配 | 同時含原子與連續部分 |
|---|---|---|---|
| 先選成分再抽樣 | `ContinuousMixture` | `IntegerMixture` | `MixedDistribution` |
| 已知變數落在某區間 | `TruncatedContinuous` | `TruncatedInteger` | |
| 儀器把超過量測範圍的值記在端點 | | `CensoredInteger` | `CensoredContinuous` |
| 改變原點或單位 | `AffineContinuous` | `AffineInteger` | |
| 調整零的比例 | | `ZeroModifiedCount` | `MixedDistribution.spikeAndSlab` |
| 同一分配獨立抽樣後的第 k 小值 | `ContinuousOrderStatistic` | `IntegerOrderStatistic` | |
| 多個獨立變數的最小值或最大值 | `ContinuousExtremum` | `IntegerExtremum` | |

## 有限混合與成分機率

```swift
import StatSwiftDistributions

let baseline = ContinuousDistribution.normal(mean: -1, sd: 2)
let delay = ContinuousDistribution.exponential(rate: 0.7)
let mixture = try ContinuousMixture(components: [baseline, delay], weights: [2, 3])
let membership = try mixture.componentProbabilities(at: 1.2)
let high = try mixture.quantile(1e-250, upperTail: true)
var rng = SimulationRNG(seed: 1021)
let draw = try mixture.sampleWithComponent(using: &rng)
print(membership, high, draw.component, draw.value)
```

兩個成分的先驗機率為 0.4 與 0.6。觀測 1.2 後，第一個成分的條件機率約 0.193742。成分可以有不同型別。例如把其中一項換成 `TruncatedContinuous`，仍可用同一介面查詢。

- `weights:` 接受非負有限相對權重。`logWeights:` 接受有限對數權重或代表零的負無窮大。成分與權重須等長且至少一項權重為正。公開屬性 `logWeights` 已正規化。
- 零權重成分不參與計算。抽樣結果的 `component` 仍為原陣列從 0 起算的索引。`componentProbabilities(at:)` 依原順序回傳條件機率。觀測的總密度或質量為零、密度無限時，成分條件機率無法直接正規化，會擲出錯誤。
- 密度、質量與雙尾在對數尺度相加。動差由加權平均、組內變異數和組間變異數得到。任何正權重成分缺少有限動差，都會影響整個混合分配。抽樣使用可重複查詢的 `DiscreteSampler`。

## 原子與連續分配

```swift
import StatSwiftDistributions

let slab = ContinuousDistribution.normal()
let prior = try MixedDistribution.spikeAndSlab(probability: 0.4, slab: slab)
let point = try prior.probability(of: 0)
let continuous = try prior.density(at: 0)
let ll = try prior.logLikelihood([0, 0.8])
print(point, continuous, ll)
```

`MixedLaw` 的 `probability(of:)` 是單點機率，`density(at:)` 是已乘上混合權重的連續密度。上例的原子在 0，質量為 0.4，連續部分在同一位置的密度為 0.6 倍標準常態密度。`logLikelihood` 對恰好落在原子的值使用對數質量，其他值使用對數密度。原子以數值相等判斷。資料若經四捨五入，可用區間機率描述量測精度。比較不同模型的概似時，需用相同的參考量度與原子集合。

`MixedDistribution(components:weights:)` 或 `init(components:logWeights:)` 可以混合 `.atom(x)`、`.continuous(law)` 與 `.mixed(law)`。原子位置須有限。位於同一點的原子質量相加，分位數保留累積機率的跳躍。

## 截斷、設限與觀測概似

```swift
import StatSwiftDistributions

let x = ContinuousDistribution.normal()
let tail = try TruncatedContinuous(x, lower: 40)
let stats = try tail.moments(relativeTolerance: 1e-9, maxEvaluations: 131_072)
let recorded = try CensoredContinuous(x, lower: -1, upper: 2)
let ll = try recorded.logLikelihood([-1, 0, 2])
let events: [CensoredObservation<Double>] = [
    .left(through: -1), .exact(0), .right(after: 2), .interval(after: 40, through: 41)
]
let eventLL = try x.logLikelihood(censored: events)
print(tail.logNormalization, stats, ll, eventLL)
```

**截斷**只保留 [a, b] 中的樣本。區間外的機率為零，區間內的原密度或質量除以保留率 Z。`logNormalization` 是 log Z。標準常態保留 X ≥ 40 的 log Z 約 −804.608442，此時 Z 已無法用一般 `Double` 機率表示。條件平均數約 40.024969，變異數約 0.0006226684。

連續截斷預設兩端為負無窮與正無窮，須 a < b。整數截斷的 `lower`、`upper` 預設為 `nil`，可只給一邊或指定同一支撐點。兩者都拒絕保留率為零的區間。先混合再截斷時，成分權重依各自保留率重新正規化。即使某個成分的機率小到在一般加總中消失，仍有機會被選為條件分配。抽樣直接反解條件分配的雙尾。

**設限**把原始值記成 min(max(X, a), b)。連續觀測在 a、b 的質量各為 F(a)、1 − F(b)，開區間內的密度維持原值。整數資料的上端點質量為 P(X ≥ b)，須包含 b。兩端相同時，質量 1 全部集中於該點。僅指定一側也能使用。

**逐筆設限**適用於各筆不同的觀察期限。當設限機制對待估參數不提供額外資訊時，`logLikelihood(censored:)` 可累加下列觀測的對數貢獻。若設限和待估參數有關，需由模型另行處理。

| 觀測 | 概似貢獻 |
|---|---|
| `.exact(x)` | 質量或密度，依分配與原子位置決定 |
| `.left(through: a)` | P(X ≤ a) |
| `.right(after: b)` | P(X > b) |
| `.interval(after: a, through: b)` | P(a < X ≤ b) |

單筆區間可用 `probability(after:through:)`、`logProbability(after:through:)`。兩端相同是空事件。請留意整數觀測的區間排除下界，`TruncatedInteger` 的保留區間包含下界。

## 零膨脹與門檻模型

```swift
import StatSwiftDistributions

let arrivals = CountDistribution.poisson(rate: 1.3)
let inflated = try ZeroModifiedCount.zeroInflated(arrivals, probability: 0.35)
let hurdle = try ZeroModifiedCount.hurdle(arrivals, probability: 0.35)
print(try inflated.probability(of: 0), try hurdle.probability(of: 0))
```

令原始非負整數分配的零機率為 p₀，額外權重為 w，0 ≤ w ≤ 1。

- 零膨脹模型先以 w 抽到零，其餘從原分配抽樣。總零機率為 w + (1 − w)p₀，上例約為 0.527146。
- 門檻模型（hurdle）將總零機率固定為 w，上例為 0.35。其餘從 X | X > 0 抽樣。若 w < 1，原分配須有正值機率。即使正值非常罕見也可用條件分位數抽樣。

## 非零仿射變換、次序統計量與獨立極值

兩個仿射型別都表示 Y = location + scale × X，預設位置 0、尺度 1。連續密度除以尺度的絕對值。負尺度會反轉大小順序。整數支撐集只保留變換後的格點，嚴格上尾在格點須排除該點。整數乘積保留高位，加入位移後仍超出 `Int` 才回報錯誤。

```swift
import StatSwiftDistributions

let x = ContinuousDistribution.exponential(rate: 2)
let y = ContinuousDistribution.exponential(rate: 5)
let firstFailure = try ContinuousExtremum(minimumOf: [x, y])
let third = try ContinuousOrderStatistic(x, rank: 3, sampleSize: 7)
let reflected = try AffineContinuous(third, location: 3, scale: -4)
print(try firstFailure.cdf(0.5), try reflected.quantile(0.5))
```

`rank` 從 1 開始，須滿足 1 ≤ k ≤ n ≤ 9,007,199,254,740,990。第 k 小值的累積機率為 Beta(k, n − k + 1) 在 F(x) 的累積機率。連續分配使用鏈鎖律計算密度。整數分配在 F(k − 1) 至 F(k) 間取貝他機率，重複值各佔一個名次。抽樣以兩個伽瑪變數產生貝他分位機率，再反解原分配。

`minimumOf:`、`maximumOf:` 接受非空的獨立分配陣列。最小值的上尾與最大值的下尾為各成分同側尾機率的乘積。另一尾依第一個超出界限的成分分割事件。整數極值的同值事件只計一次。

## Tweedie 複合卜瓦松–伽瑪

```swift
import StatSwiftDistributions

let claims = try TweedieDistribution(mean: 200, dispersion: 60, power: 1.6)
print(try claims.probability(of: 0), try claims.quantile(0.99))
```

`TweedieDistribution` 是卜瓦松個獨立伽瑪金額的總和，零的機率為 exp(−λ)。冪次限 1 < p < 2。p 為 1、2、3 時分別是卜瓦松、伽瑪與逆高斯，請使用原有入口。參數換算見[方法卡](cards/tweedie.md)。

- 密度與雙尾由次數最可能的項往兩側加總，至多 2,000,000 項。卜瓦松平均與該項次數都超過 1,000，而且超過伽瑪形狀 10 倍時，改為反演動差母函數。
- p 很接近 1 時金額幾乎固定，密度有格點狀的起伏，仍使用級數。項數超過上限時擲出 `ProbabilityError.didNotConverge`。

## 精度與限制

- 分位數以較小側的對數機率比較。無界支撐集先將搜尋步幅加倍，再用二分法。實數以浮點數序位二分，最多 64 步抵達相鄰浮點數。無法用 `Int` 表示的無窮分位數會擲出 `ProbabilityError.numerical`。使用端提供的分配須遵守原介面的雙尾、端點與分位數慣例。
- 區間機率使用兩個下尾或兩個上尾之差，選相對間距較大的一組。在兩者太接近時，連續區間以 8 點、16 點 Gauss–Legendre 公式對照並細分，對數差容許值取 10⁻¹¹ 與 32 個浮點末位中較大者，最多求值 8,192 次。整數區間可逐項加總至 131,072 項。
- 截斷的均勻分配、只有下界的指數與 Pareto 分配可直接算動差。非負整數只去除零時，若相減精度足夠，直接從原有一、二次動差扣除零的影響。其餘數值動差以中位數為中心。對單側非負位移 D，平均位移為上尾積分，二次動差為 2t 乘上尾的積分。整數對應權重為 1 與 2j + 1。極窄連續區間會先縮放至 [0, 1]。
- 可用 `moments(relativeTolerance:maxEvaluations:)` 控制計算，預設 10⁻⁹ 與 131,072 次。相對容許誤差至少為 16 倍 `Double.ulpOfOne` 且小於 1。計算次數為每個數值動差問題的積分節點數或尾和項數，左右合計。預先取得的分位數、尾機率內部運算與其他混合成分各自計算。超出上限會擲出 `ProbabilityError.didNotConverge`。
- 連續積分逐段比較兩套公式，優先細分相對差異最大的區段。有限整數尾和可用最遠距離 M 的 r 次方乘最後尾機率，界定剩餘 r 次動差的上限。無界情形以倍距區段檢查收斂，須連續三段的貢獻各不超過前段九成，且不大於累計值乘相對容許誤差的 1/16。這些數值判準無法為任意分配保證最終動差的相對誤差。極窄峰、相距很遠的成分或衰減非常慢的尾端需要特別留意。
- `nil` 表示已知沒有有限動差，例如單側保留的柯西分配。可辨認的冪次尾依次序統計量及獨立極值修正尾端次方。自訂分配若沒有足夠資訊，可能在動差積分或端點密度極限回報數值錯誤。先完成的密度、質量或機率查詢仍可單獨使用。
- 連續分配若含多段不相連的支撐集，直接使用 `ContinuousMixture` 可讓截斷逐一處理成分。對自訂分配，端點只能由原分位數與截斷界限推得。所有運算仍受原分配精度、`Double` 間距與亂數解析度限制。極小正權重可保有有限對數值，但可能小於抽樣所用均勻亂數的間距。

## 來源與驗證

Robert 與 Casella（2004）《Monte Carlo Statistical Methods》第 2 版例 1.1、1.2（頁 2–4）、第 2 章反函數法（頁 39–41）、例 2.11 與式 (2.5)（頁 44–46）、例 2.20（頁 52–53）及例 5.14（頁 174–175）分別說明設限、有限混合、次序統計量與觀測概似。這裡另將混合與截斷推廣至使用端提供的分配。

`Tests/StatSwiftDistributionsTests/Composite` 以 R 的密度、雙尾、反函數與積分結果、110 位精度的常態尾端與卜瓦松級數、整數完整列舉及固定種子驗證。執行測試不需 R 或 Python。
