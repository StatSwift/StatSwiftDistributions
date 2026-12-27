# 實軸、有限區間與圓形分配

這三組分配都實作 `ContinuousLaw`。可查詢密度、兩個對數尾機率、上下尾分位數、平均數、變異數和獨立樣本的對數概似。抽樣使用呼叫端提供的 `SimulationRNG`。

```swift
import StatSwiftDistributions

let extremes = RealDistribution.generalizedExtremeValue(shape: 0.2, location: 10, scale: 2)
let threshold = try extremes.quantile(1e-20, upperTail: true)
let logRisk = try extremes.tails(at: threshold).logUpper

let duration = BoundedDistribution.pert(lower: 2, mode: 4, upper: 9)
var rng = SimulationRNG(seed: 4815)
let days = try duration.sample(count: 1000, using: &rng)

let bearing = CircularDistribution.vonMises(direction: 0.3, concentration: 8)
let linear = try bearing.moments()
let circular = try bearing.circularMoments()
let periodic = try bearing.periodicDensity(at: 0.3 + 2 * .pi)
```

## 實軸與極值分配

`RealDistribution` 的位置與尺度預設為 0 和 1。下表的 z = (x − location)/scale。Z 表示標準常態，U 表示獨立的標準均勻變數。所有位置與形狀參數都須有限，尺度、率與標準差須為有限正數。有限端點的密度採支撐集內側的單側極限。

| 分配 | 建構器 | 參數與支撐集 |
| --- | --- | --- |
| Gumbel 最大值分配 | `gumbelMax` | location、scale，支撐集為 ℝ。標準下尾為 exp(−exp(−z)) |
| Gumbel 最小值分配 | `gumbelMin` | location、scale，支撐集為 ℝ。標準上尾為 exp(−exp(z)) |
| 廣義極值分配 | `generalizedExtremeValue` | shape = ξ，1 + ξz > 0，含有限端點。ξ = 0 時為 Gumbel 最大值 |
| 廣義常態分配 | `generalizedNormal` | shape = β > 0，支撐集為 ℝ。密度正比於 exp(−\|z\|^β) |
| 雙曲正割分配 | `hyperbolicSecant` | location、scale，支撐集為 ℝ。標準密度為 1/(π cosh z) |
| Moyal 分配 | `moyal` | location、scale，支撐集為 ℝ。標準變數等於 −log(Z²)，Z 為標準常態 |
| 對數伽瑪分配 | `logGamma` | shape > 0，支撐集為 ℝ。先取單位率伽瑪的自然對數 |
| 對數勝算貝他分配 | `logitBeta` | alpha、beta 皆為正，支撐集為 ℝ。對貝他變數取 logit |
| 雙側伽瑪分配 | `doubleGamma` | shape > 0，支撐集為 ℝ。單位率伽瑪乘上等機率正負號 |
| 雙側 Weibull 分配 | `doubleWeibull` | shape > 0，支撐集為 ℝ。單位尺度 Weibull 乘上等機率正負號 |
| 廣義 slash 分配 | `slash` | shape = ν > 0，預設 1，支撐集為 ℝ。標準變數為 Z / U^(1/ν) |
| 雙側尺度常態分配 | `splitNormal` | location 為接合點，leftScale、rightScale 皆為正，支撐集為 ℝ |
| 雙側尺度 Student t 分配 | `splitStudentT` | degreesOfFreedom > 0，接合點兩側用 leftScale、rightScale，支撐集為 ℝ |
| 雙側尺度邏輯斯分配 | `splitLogistic` | location 為接合點，leftScale、rightScale 皆為正，支撐集為 ℝ |
| 非對稱 Laplace 分配 | `asymmetricLaplace` | 兩側指數衰減採尺度 leftScale、rightScale，支撐集為 ℝ |
| 雙側冪次指數分配 | `twoPiecePower` | leftShape、rightShape 為兩側正冪次，另設兩側尺度，接合點密度連續，支撐集為 ℝ |
| McDonald–Newey 廣義 t 分配 | `generalizedT` | power = p > 0，shape = q > 0，密度正比於 (1 + \|z\|^p/q)^(−q−1/p)，支撐集為 ℝ |
| Jones–Faddy 偏斜 t 分配 | `jonesFaddyT` | alpha = a、beta = b 皆為正，兩側厚尾指數分別為 2a、2b，支撐集為 ℝ |
| 偏斜常態分配 | `skewNormal` | shape = α 可正可負，標準密度為 2φ(z)Φ(αz)，支撐集為 ℝ |
| Azzalini–Capitanio 偏斜 t 分配 | `skewT` | degreesOfFreedom = ν > 0，shape = α 為偏斜參數，支撐集為 ℝ |
| 指數修正常態分配 | `exGaussian` | 常態項用 mean、sd，另加率為 rate 的獨立指數變數，支撐集為 ℝ |
| 常態與 Laplace 摺積分配 | `normalLaplace` | 常態項用 mean、sd，另加右側指數項並減左側指數項，率為 rightRate、leftRate，支撐集為 ℝ |
| Johnson SU 分配 | `johnsonSU` | gamma = γ，delta = δ > 0，γ + δ asinh(z) 服從標準常態，支撐集為 ℝ |
| 雙曲正弦與反雙曲正弦分配 | `sinhArcsinh` | skewness = ε，tailweight = δ > 0，sinh(δ asinh(z) − ε) 服從標準常態，支撐集為 ℝ |
| Tukey λ 分配 | `tukeyLambda` | shape = λ，λ > 0 時 z 在 [−1/λ, 1/λ]，λ ≤ 0 時支撐集為 ℝ |
| Tukey g 與 h 分配 | `tukeyGH` | g 為偏斜參數，h ≥ 0。h = 0 且 g ≠ 0 時 1 + gz ≥ 0，其餘支撐集為 ℝ |

### 廣義雙曲分配

`GeneralizedHyperbolicDistribution` 是獨立的型別，遵循 `ContinuousLaw`。它把常態的變異數與部分平均數換成同一個廣義逆高斯變數，尾端衰減接近指數，常用於報酬率。

| 分配 | 建構器 | 參數與支撐集 |
| --- | --- | --- |
| 廣義雙曲分配 | `init(order:steepness:asymmetry:scale:location:)` | λ、α、β、δ、μ，須 α > \|β\|，δ > 0，支撐集為 ℝ。λ > 0 時 δ 可為 0 |
| 常態逆高斯分配 | `normalInverseGaussian` | λ = −1/2 |
| 變異伽瑪分配 | `varianceGamma` | X = μ + θG + σ√G·Z，G 為平均 1、變異數 ν 的伽瑪，支撐集為 ℝ |

密度用修正貝索函數的對數計算，尾機率對混合變數的對數積分，兩側的極小尾機率都直接求得。λ = 1 為雙曲分配。α = \|β\| 的極限（含偏斜 t）不在範圍內，請用 `skewT`。λ 的絕對值極大時，正規化常數由相近的大數相減，誤差約與 λ log λ 的捨入誤差同量級。參數意義與例子見[方法卡](cards/generalized-hyperbolic.md)。

### 如何選擇偏斜和厚尾參數

- 雙側尺度系列在 `location` 接合左右兩條曲線。以雙側尺度常態為例，落在左側的機率是 `leftScale / (leftScale + rightScale)`。雙側冪次指數另按每側的 Γ(1 + 1/shape) 加權。
- [Azzalini–Capitanio 偏斜 t](https://arxiv.org/abs/0911.2342) 在形狀為 0 時退化為 Student t。兩側的尾部指數都由自由度決定。用 [Jones–Faddy 偏斜 t](https://docs.scipy.org/doc/scipy/tutorial/stats/continuous_jf_skew_t.html) 可讓兩個指數不同。兩個形狀同為 a 時等於自由度 2a 的 Student t。
- [McDonald–Newey 廣義 t](https://www.uts.edu.au/globalassets/sites/default/files/qfr-archive-02/QFR-rp196.pdf#page=9) 用 p 控制峰形、pq 控制尾部指數。當 p = 2、q = ν/2、scale = √2 時是標準 Student t。
- [Jones–Pewsey 的 sinh-arcsinh 變換](https://doi.org/10.1093/biomet/asp053) 在 ε = 0、δ = 1 時回到常態。Johnson SU 的 γ 正值使分配往左偏移。
- Tukey λ 的標準分位函數為 (p^λ − (1 − p)^λ)/λ。λ = 0 採極限 logit(p)。[Tukey g 與 h](https://arxiv.org/abs/1711.07516) 對 Z 做 expm1(gZ) exp(hZ²/2)/g 變換，g = 0 時第一個比值採 Z。
- 廣義極值使用極值指數 ξ。[SciPy genextreme](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.genextreme.html) 的參數 c 等於 −ξ。ξ 接近 0 時，動差以 log Γ 的級數保留小差值。

### 有限動差的條件

下列條件未滿足時，對應的 `mean` 或 `variance` 為 `nil`。其餘各族的前兩個動差皆存在。

| 分配 | 平均數 | 變異數 |
| --- | --- | --- |
| 廣義極值 | ξ < 1 | ξ < 1/2 |
| 廣義 slash、雙側尺度 t、Azzalini–Capitanio 偏斜 t | ν > 1 | ν > 2 |
| McDonald–Newey 廣義 t | pq > 1 | pq > 2 |
| Jones–Faddy 偏斜 t | a、b 皆大於 1/2 | a、b 皆大於 1 |
| Tukey λ | λ > −1 | λ > −1/2 |
| Tukey g 與 h | h < 1 | h < 1/2 |

## 有限區間分配

`BoundedDistribution` 使用 t = (x − lower)/(upper − lower)。區間寬度須能表示為有限正數。支撐集外的密度為零。

| 分配 | 建構器 | 參數與支撐集 |
| --- | --- | --- |
| 反正弦分配 | `arcsine` | [lower, upper]，預設 [0, 1]，兩端密度為正無窮 |
| Kumaraswamy 分配 | `kumaraswamy` | alpha = a、beta = b 皆為正，[lower, upper]，上尾為 (1 − t^a)^b |
| 三角分配 | `triangular` | lower ≤ mode ≤ upper，支撐集為 [lower, upper] |
| 梯形分配 | `trapezoidal` | lower ≤ plateauStart ≤ plateauEnd ≤ upper，支撐集為 [lower, upper] |
| PERT 分配 | `pert` | [lower, upper]，mode 指定眾數，weight ≥ 0，預設權重 4 |
| Wigner 半圓分配 | `wignerSemicircle` | center 為圓心，radius > 0，支撐集為 [center − radius, center + radius] |
| 冪函數分配 | `powerFunction` | shape = a > 0，支撐集為 [lower, upper]，下尾為 t^a |
| 雙側冪次分配 | `twoSidedPower` | shape > 0，在 [lower, upper] 內以 mode 為接合點。形狀小於 1 時接合點為谷底 |
| 對數勝算常態分配（Johnson SB） | `logitNormal` | [lower, upper]，logit(t) 的平均數與標準差為 logitMean、logitSD，另提供 johnsonSB(gamma:delta:lower:upper:) |
| 升餘弦分配 | `raisedCosine` | center 為中心，halfWidth > 0，支撐集為 [center − halfWidth, center + halfWidth]，預設 [−π, π] |
| 正弦分配 | `sine` | [lower, upper]，預設 [0, π]，密度正比於 sin(πt) |
| U 形二次分配 | `uQuadratic` | [lower, upper]，密度正比於 (t − 1/2)² |
| 對數均勻分配 | `logUniform` | 0 < lower < upper，支撐集為 [lower, upper]，log(X) 服從均勻分配 |
| Irwin–Hall 分配 | `irwinHall` | count 個獨立 U(0,1) 的和，1 ≤ count ≤ 512，支撐集為 [0, count] |
| ARGUS 分配 | `argus` | shape = χ > 0，支撐集為 [lower, upper]，預設 [0, 1] |

PERT 的標準化眾數為 c，權重為 w，使用形狀 1 + wc、1 + w(1 − c) 的貝他分配。三角分配允許眾數落在端點，梯形分配允許平頂縮成一點。

[Johnson SB](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.johnsonsb.html) 使用 γ + δ logit(t) = Z。建構器 `johnsonSB(gamma:delta:lower:upper:)` 轉成 `logitMean = −γ/δ` 和 `logitSD = 1/δ`，與 `logitNormal` 列為同一族。

[ARGUS](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.argus.html) 標準化密度正比於 t√(1 − t²) exp(−χ²(1 − t²)/2)。令 y = χ²(1 − t²)/2，即可用截在 χ²/2 的伽瑪機率計算尾部。Irwin–Hall 以非負項遞迴求密度與累積機率，時間複雜度為 O(count²)，記憶體為 O(count)。

## 圓形分配

`CircularDistribution` 使用弧度。除纏繞指數外，μ 代表 `direction`。依 `ContinuousLaw` 查詢的密度與分位數以表列的一圈為準，累積機率從左端點的 0 增至右端點的 1。`periodicDensity(at:)` 將任意有限角度繞回該圈。纏繞指數的週期接點取新一圈的起始值。

| 分配 | 建構器 | 參數與支撐集 |
| --- | --- | --- |
| von Mises 分配 | `vonMises` | concentration = κ ≥ 0，密度正比於 exp(κ cos(θ − μ))，支撐集為 [μ − π, μ + π] |
| 纏繞柯西分配 | `wrappedCauchy` | concentration = ρ 為平均合向量長度，0 ≤ ρ < 1，支撐集為 [μ − π, μ + π] |
| 心形分配 | `cardioid` | 0 ≤ concentration = ρ ≤ 1/2，密度正比於 1 + 2ρ cos(θ − μ)，支撐集為 [μ − π, μ + π] |
| 纏繞常態分配 | `wrappedNormal` | sd > 0 為纏繞前常態標準差，支撐集為 [μ − π, μ + π] |
| 纏繞 Laplace 分配 | `wrappedLaplace` | scale > 0 為纏繞前 Laplace 尺度，支撐集為 [μ − π, μ + π] |
| 餘弦冪次分配 | `powerCosine` | shape = a ≥ 0，密度正比於 (1 + cos(θ − μ))^a，支撐集為 [μ − π, μ + π] |
| 纏繞指數分配 | `wrappedExponential` | rate > 0 為纏繞前指數率，支撐集為 [origin, origin + 2π] |

`moments()` 回傳選定區間內的線性平均數和變異數。`circularMoments()` 從第一個三角動差計算平均方向 `meanDirection`、平均合向量長度 R（`resultantLength`）和圓形變異數 1 − R（`circularVariance`）。均勻極限時的平均方向為 `nil`。纏繞指數的平均方向為 origin + atan(1/rate)。參見[纏繞分配的週期化與三角動差](https://www.mdpi.com/2227-7390/12/16/2440)。

## 數值範圍與驗證

- 直接用 `quantile(p, upperTail: true)` 指定上尾。當一般機率已下溢時，`tails(at:)` 的對數欄位仍可能有限。有限區間的極端分位數若比相鄰浮點數更接近端點，反解結果可能等於端點。過小的變異數可能捨入為 0。
- 偏斜常態及偏斜 t 的小尾在極座標直接積分。指數修正常態使用 Mills 比和對數差。von Mises 在峰值附近換算積分尺度，纏繞常態在標準差達 2 時改用傅立葉展開。
- sinh-arcsinh、對數勝算常態和部分圓形分配的動差採數值積分。數值反解與積分有迭代上限。無法收斂時擲出 `ProbabilityError.didNotConverge`，動差存在但無法以有限浮點數表示時擲出 `ProbabilityError.numerical`。
- [測試](../Tests/StatSwiftDistributionsTests/Real) 收錄 SciPy、獨立密度積分與高精度運算的基準。每種分配都檢查固定種子的可重現性，另以 1,600 筆抽樣檢查第 70 百分位數以下的樣本比例。一般建置和測試均不需 Python 或 R。
