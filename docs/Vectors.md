# 多元向量、矩陣、計數與排名

## 從一筆聯合觀測開始

一家店在不同時段各接一位顧客。每位顧客只選一種品項，時段不同，選擇機率也不同。要算三位顧客各選一種品項的機率，可把每次試驗寫成一列，將各類合計當作一筆觀測。

```swift
import StatSwiftDistributions

let orders = try PoissonMultinomialDistribution(probabilities: [
    [0.1, 0.3, 0.6],
    [0.2, 0.7, 0.1],
    [0.4, 0.2, 0.4]
])
var rng = SimulationRNG(seed: 4815)
let probability = try orders.probability(of: [1, 1, 1])
let counts = try orders.sample(count: 10, using: &rng)
let logLikelihood = try orders.logLikelihood(counts)
print(probability, logLikelihood)
```

`VectorLaw` 與 `MatrixLaw` 提供 `logDensity(at:)`、`density(at:)`。`IntegerVectorLaw` 提供 `logProbability(of:)`、`probability(of:)`。三者都可呼叫 `sample(using:)`、`sample(count:using:)` 與 `logLikelihood(_:)`。概似假設不同筆觀測彼此獨立。同一筆的各座標可以相依。

既有的 `EllipticalDistribution`、`DirichletDistribution` 和 `MultinomialDistribution` 也能使用這些批次方法。每次抽樣只更新傳入的 `SimulationRNG`。同一版本、相同參數及相同起始種子可重現結果。

- 向量從索引 0 起算，矩陣以 `x[列][欄]` 儲存。`MatrixLaw.covariance(between:and:)` 以兩組 `(列, 欄)` 指定元素，無須配置四維陣列。
- 連續密度預設使用指定維度的勒貝格測度，離散機率使用計數測度。球面、正交標架、單純形、對稱矩陣及混合測度的慣例見各節。
- 參數無效、觀測維度錯誤、觀測含非有限數時擲錯。有限觀測落在支撐集外時回傳零，對數為負無窮大。以下開區域的邊界密度定為零。密度的數值會隨參考測度改變。
- 以 `mean`、`covariance` 取得有公式的動差。若動差受參數限制，超過存在範圍時回傳 `nil`。角中央高斯提供可設定誤差目標的 `covariance(tolerance:)`。排名與群數有各自的統計量。
- 以下有解析聯合分配函數的型別提供 `cdf(_:)`，座標條件為同時小於或等於。一般多元向量沒有單一的分位數排序。

## 正定矩陣、相關矩陣與矩形觀測

```swift
import StatSwiftDistributions

let prior = try LKJDistribution(dimension: 3, shape: 2)
var rng = SimulationRNG(seed: 71)
let correlation = try prior.sample(using: &rng)
let logPrior = try prior.logDensity(at: correlation)
let variance = try prior.covariance(between: (0, 1), and: (0, 1))
print(correlation, logPrior, variance as Any)

let model = try MatrixVariateDistribution.studentT(
    degreesOfFreedom: 6,
    location: [[0, 0], [0, 0], [0, 0]],
    rowScale: correlation,
    columnScale: [[1, 0.3], [0.3, 2]]
)
let observation = try model.sample(using: &rng)
print(try model.logDensity(at: observation))
```

以下令 p 為矩陣階數，h = (p+1)/2。對稱矩陣的密度以含對角線的下三角元素為座標。尺度矩陣須為有限、對稱、正定，分解沿用套件的 Cholesky 正定性判定。對稱位置必須完全相等。

| 建構器 | 參數、測度與動差 |
|---|---|
| `WishartDistribution.wishart` | ν > p−1，V 為尺度。正定 X 的密度與 det(X)^((ν−p−1)/2) exp(−tr(V⁻¹X)/2) 成正比，平均 νV。 |
| `WishartDistribution.inverseWishart` | ν > p−1，X⁻¹ 服從 Wishart(ν,V⁻¹)。ν > p+1 時平均為 V/(ν−p−1)，ν > p+3 時有共變異數。 |
| `MatrixBetaDistribution.typeI` | α、β > (p−1)/2。X 與 I−X 皆正定。密度為 det(X)^(α−h) det(I−X)^(β−h) / Bₚ(α,β)，平均 αI/(α+β)。 |
| `MatrixBetaDistribution.typeII` | 形狀限制同第一類。X 正定。密度為 det(X)^(α−h) det(I+X)^(−α−β) / Bₚ(α,β)。β > h 時平均 αI/(β−h)，β > h+1 時有共變異數。 |
| `LKJDistribution.init` | p ≥ 2，η = `shape` > 0。以正定相關矩陣 R 的嚴格下三角為座標，密度與 det(R)^(η−1) 成正比。平均 I，非對角元素的變異數為 1/(2η+p−1)。 |
| `MatrixVariateDistribution.normal` | p 列 q 欄全部元素為自由座標。位置 M，列、欄共變異數 R、C，Cov(Xᵢⱼ,Xₖₗ) = Rᵢₖ Cⱼₗ。 |
| `MatrixVariateDistribution.studentT` | ν > 0。白化後 Y = Lᵣ⁻¹(X−M)L𝚌⁻ᵀ，密度與 det(I+YYᵀ/ν)^(−(ν+p+q−1)/2) 成正比。ν > 1 時平均 M，ν > 2 時共變異數為常態公式的 ν/(ν−2) 倍。 |

Wishart 使用 Bartlett 分解。逆 Wishart 直接解三角方程式。兩類矩陣貝他以獨立 Wishart(2α,I) 與 Wishart(2β,I) 的比值抽樣。矩陣 t 用 Wishart 混合矩陣常態，任一元素的邊際尺度為 √(RᵢᵢCⱼⱼ)。若對照 [SciPy 矩陣 t](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.matrix_t.html)，請用 `row_spread = νR`、`col_spread = C`。

若參數本身是下三角因子 L，可用 `LKJDistribution.sampleCholeskyFactor(using:)` 與 `logDensityOfCholeskyFactor(at:)`。每列長度為 1，對角線為正，因子密度已包含從相關矩陣換至嚴格下三角座標的雅可比。參考 [Stan 的 LKJ 參數化](https://mc-stan.org/docs/functions-reference/correlation_matrix_distributions.html)。

[Wishart](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.wishart.html)、[逆 Wishart](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.invwishart.html) 和 [矩陣常態](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.matrix_normal.html) 的測試採 SciPy 獨立基準。矩陣貝他另測試 10¹² 的形狀參數，讓樞紐與正規化常數合併計算以免大數相消。

## 正象限與單純形

```swift
import StatSwiftDistributions

let composition = try LogisticNormalDistribution(
    logRatioMean: [0.3, -0.1],
    logRatioCovariance: [[1, 0.2], [0.2, 0.8]]
)
let logDensity = try composition.logDensity(at: [0.2, 0.3, 0.5])
var rng = SimulationRNG(seed: 32)
print(logDensity, try composition.sample(using: &rng))
```

| 建構器 | 參數化與支撐集 |
|---|---|
| `MultivariateLogNormalDistribution.init` | Xᵢ > 0，log X 為指定平均與共變異數的多元常態。提供原尺度上的平均與共變異數。 |
| `LogisticNormalDistribution.init` | k 類比例的前 k−1 個對數比 log(Xᵢ/Xₖ) 服從多元常態。輸入的是對數比動差，原比例的一、二階動差一般沒有簡單公式。 |
| `GeneralizedDirichletDistribution.init` | k−1 組正的 αᵢ、βᵢ。依序取剩餘比例的獨立 Beta(αᵢ,βᵢ) 部分，最後一類保留餘額。類別順序會影響分配。 |
| `BetaLiouvilleDistribution.init` | X = RP，P 為 Dirichlet 比例，R 為獨立的 Beta(`radialAlpha`,`radialBeta`)。所有座標皆正且總和小於 1。k 個座標皆自由，密度包含 R^(1−k) 的雅可比。 |
| `InvertedDirichletDistribution.init` | Xᵢ = Gᵢ/G₀，各 G 獨立且為同率伽瑪。`denominatorShape` 為 G₀ 的形狀，大於 1 時有平均，大於 2 時有共變異數。 |

邏輯斯常態與廣義 Dirichlet 的密度都消去最後一個比例，以其餘 k−1 個座標的勒貝格測度為準。開單純形要求各座標皆正，總和與 1 的絕對差不超過 10⁻¹²。若希望某一類可能恰好為零，須另行指定邊界的機率。

## 偏態、徑向與共同衝擊

令 Ω = LLᵀ 為正定尺度矩陣，μ 為位置，r = ‖L⁻¹(x−μ)‖。以下偏態及徑向分配都提供 `mean` 與 `covariance`。位置和尺度須依分配轉換後才是這些動差。

| 建構器 | 參數化與支撐集 |
|---|---|
| `SkewEllipticalDistribution.normal` | 實數向量。D 為 Ω 對角元素平方根組成的對角矩陣，z = αᵀD⁻¹(x−μ)，α = `slant`。對稱常態密度乘上 2Φ(z)。 |
| `SkewEllipticalDistribution.studentT` | ν > 0，對稱 t 密度乘上 2 T_(ν+d)(z√((ν+d)/(ν+r²)))。ν > 1 時有平均，ν > 2 時有共變異數。參考 [Azzalini 與 Capitanio 的偏態 t](https://arxiv.org/abs/0911.2342)。 |
| `RadialDistribution.powerExponential` | p = `power` > 0，密度與 exp(−rᵖ/2) 成正比。rᵖ/2 為形狀 d/p、率 1 的伽瑪，p = 2 時為多元常態。 |
| `RadialDistribution.pearsonII` | r < 1。r² 服從 Beta(d/2,a)，a = `shape` > 0。共變異數為 Ω/(d+2a)。 |
| `RadialDistribution.slash` | a = `shape` > 0，X = μ + LZ/U^(1/a)，Z 為標準常態向量，U 為獨立均勻亂數。a > 1 時有平均，a > 2 時共變異數為 aΩ/(a−2)。 |

`MarshallOlkinExponentialDistribution(firstRate:secondRate:sharedRate:)` 以速率 a、b、c 的獨立指數等待時間 A、B、C 產生 `[min(A,C), min(B,C)]`。速率可為零，代表該項不發生。a+c、b+c 皆須為正。`survival([x,y])` 在非負平面為 exp(−ax−by−c max(x,y))，另提供 `cdf` 與 `tieProbability`。

此分配的參考測度為平面面積，加上 t 映至 (t,t) 的一維 dt。當 x < y，密度是聯合存活機率乘上 a(b+c)。當 y < x，改乘 b(a+c)。當 x = y = t，沿線密度為 c exp(−(a+b+c)t)，積分為共同失效機率 c/(a+b+c)。只在觀測值完全相等時使用這一項。若相等源自時間取整，應依觀測區間計算機率。可參考 [Marshall 與 Olkin 的共同衝擊模型](https://doi.org/10.2307/3212024)。

## 球面、球體與正交標架

```swift
import StatSwiftDistributions

let directions = try VonMisesFisherDistribution(
    meanDirection: [0, 0, 1], concentration: 12
)
let axes = try BinghamDistribution(concentrations: [-3, -1, 0])
var rng = SimulationRNG(seed: 77)
let direction = try directions.sample(using: &rng)
print(direction, try axes.logDensity(at: direction))
```

球面分配的密度以球面面積為準。d 維空間中，單位球面的總面積為 2π^(d/2)/Γ(d/2)。單位向量的長度檢查容許 10⁻¹² 的絕對差。以下除角中央高斯外，均可直接查詢平均與共變異數。

| 建構器 | 參數化與抽樣 |
|---|---|
| `UniformSphereDistribution.init` | 以原點為中心、半徑 r 的球面。標準常態向量除以長度，再乘 r。共變異數 r²I/d。d = 1 時兩端各占一半。 |
| `UniformBallDistribution.init` | 以原點為中心、半徑 r 的實心球，密度以 d 維體積為準。徑向距離為 rU^(1/d)，共變異數 r²I/(d+2)。 |
| `UniformStiefelDistribution.init` | p 列 q 欄，1 ≤ q ≤ p。每一欄在先前各欄的正交補空間均勻取單位向量。參考測度是各步球面面積之積。方陣包含行列式為正與負的正交矩陣。 |
| `AngularCentralGaussianDistribution.init` | 給定正定尺度 Ω。以零均值常態 Y 的方向 Y/‖Y‖ 為觀測值，平均為零。Ω 乘任意正數不改變分配。 |
| `VonMisesFisherDistribution.init` | 以單位向量 μ 指定平均方向，集中度 κ ≥ 0。密度與 exp(κμᵀx) 成正比。用正項級數或[修正貝塞爾函數漸近展開](https://dlmf.nist.gov/10.40)計算正規化與動差，以 Wood 拒絕法抽樣。 |
| `PowerSphericalDistribution.init` | 單位方向 μ，κ ≥ 0，密度與 (1+μᵀx)^κ 成正比。令 b = (d−1)/2，(1+μᵀX)/2 服從 Beta(κ+b,b)。參考[球面冪次分配](https://arxiv.org/abs/2006.04437)。 |
| `BinghamDistribution.init` | 每列為一條正交單位軸 uᵢ，預設為標準基底。密度與 exp(Σ λᵢ (uᵢᵀx)²) 成正比。x 和 −x 等可能，全部 λᵢ 加同一常數不改變分配。 |

角中央高斯的 `covariance(tolerance:)` 使用一維積分求方向的二階動差。將 Ω 的跡標準化為 1，令 t = exp(s)、B = I+tΩ，在實數軸積分 (I−B⁻¹)/(2√det B)。左右尾由跡的上界截斷，再逐次減半步長。`tolerance` 是各元素的絕對誤差目標，可設為 10⁻¹² 到 10⁻²。這是數值估計，若連續兩次估計與跡檢查無法同時達標就擲錯。

Bingham 的正規化利用均勻方向的平方座標服從 Dirichlet(½,…,½)，在最小集中度平移到零後以正項級數計算。抽樣採 [Kent、Ganeiber 與 Mardia 的角中央高斯包絡法](https://arxiv.org/abs/1310.8110)。測試另以球面雙重積分驗證密度與二階動差，並對照 [SciPy 的 von Mises–Fisher](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.vonmises_fisher.html)。

## 多類別計數

```swift
import StatSwiftDistributions

let batch = try DirichletMultinomialDistribution(
    trials: 6, concentrations: [0.8, 1.3, 2.4]
)
let urn = try FisherMultivariateHypergeometricDistribution(
    population: [5, 12, 7], draws: 6, odds: [0.5, 1, 3]
)
print(try batch.logProbability(of: [1, 2, 3]))
print(try urn.logProbability(of: [1, 2, 3]))
```

每筆觀測都是非負整數向量。固定總和的分配仍須傳入所有類別，包含計數為零的類別。共變異數矩陣可以是奇異矩陣。

| 建構器 | 計數意義與參數 |
|---|---|
| `DirichletMultinomialDistribution.init` | 各次試驗共用一次抽出的 Dirichlet 機率，總和等於 `trials`。形狀皆正。 |
| `GeneralizedDirichletMultinomialDistribution.init` | 使用廣義 Dirichlet 的逐段機率。已知前面各類計數後，下一類從剩餘次數抽貝他二項。 |
| `MultivariateHypergeometricDistribution.init` | `population` 為各類母體數，總數 N 正。無放回抽取 0 到 N 件，每類計數都不能超過該類母體。 |
| `FisherMultivariateHypergeometricDistribution.init` | 母體與抽取數同上。給定正勝算 wᵢ，機率與 ∏ C(mᵢ,xᵢ) wᵢ^xᵢ 成正比。用對數遞推表求正規化、條件抽樣與一、二階動差。每抽一件都依剩餘勝算比例取樣會得到另一種分配。 |
| `MultivariateNegativeHypergeometricDistribution.init` | 無放回抽到第 r 件標記物件即停止。回傳各類未標記物件數，1 ≤ r ≤ `marked`。給定 Beta(r,marked+1−r) 的共同門檻後，各類為獨立二項。 |
| `NegativeMultinomialDistribution.init` | 指定成功率 p₀ > 0 和各失敗類別機率 pᵢ ≥ 0，總和須為 1。r = `successes` 為正整數時，計達到 r 次成功前各類失敗次數。任意正 r 用共同伽瑪尺度延伸，平均為 r pᵢ/p₀。 |
| `DirichletNegativeMultinomialDistribution.init` | 先抽包含成功類別的 Dirichlet 機率，再抽負多項。成功類別濃度大於 1 時有平均，大於 2 時有共變異數。 |
| `PoissonMultinomialDistribution.init` | 每列為一次獨立的類別試驗，可有不同機率。質量為各列線性多項式相乘後指定次數的係數，計數總和等於列數。 |
| `MultivariatePoissonDistribution.init` | Xᵢ = Yᵢ + Z，各 Yᵢ 和 Z 為獨立卜瓦松，速率可為零。任二不同座標的共變異數皆為共用速率。以共用計數的最大項為起點，向兩側遞推至幾何級數尾界小於浮點精度。 |
| `EwensDistribution.init` | n = `sampleSize`，θ > 0。向量第 i−1 格為大小 i 的群數 aᵢ，Σ i aᵢ = n。質量為 n! Γ(θ)/Γ(θ+n) 乘上 ∏ (θ/i)^aᵢ / aᵢ!。`covariance(betweenSizes:and:)` 傳入群大小 1 到 n。 |

參考 SciPy 的 [Dirichlet–多項](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.dirichlet_multinomial.html) 與[多元超幾何](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.multivariate_hypergeom.html)。固定總數的測試還完整列舉所有可能的計數向量，從質量重算平均、共變異數及總和。

## 子集合、排名與列聯表

```swift
import StatSwiftDistributions

let selection = try DeterminantalPointProcessDistribution(
    features: [[1, 0], [1, 0], [0, 2]]
)
let ranking = try PlackettLuceDistribution(weights: [1, 2, 3])
let table = try ContingencyTableDistribution(
    rowTotals: [4, 4, 6], columnTotals: [5, 4, 5]
)
var rng = SimulationRNG(seed: 81)
print(try selection.probability(of: [1, 1, 0]))
print(try ranking.rankMoments(of: 2))
print(try table.sample(using: &rng))
```

- `BinaryIsingDistribution(fields:interactions:)` 採 xᵢ ∈ {0,1}。外場為 h，交互作用矩陣 J 對稱且對角為零，對數權重 hᵀx + xᵀJx/2。完整列舉後以子集合加總計算聯合納入機率。
- `DeterminantalPointProcessDistribution` 以 0、1 指標指定集合 S，機率為 det(Lₛ)/det(I+L)。可直接指定正定 `lKernel` 或各物件的特徵列 `features`，後者令 L = FFᵀ，允許低秩。上例前兩物件的特徵相同，兩者同時納入的機率為零。`marginalKernel` 為 K = L(I+L)⁻¹，平均為 K 的對角。抽樣逐步更新條件核矩陣。參考[有限行列式點過程的循序抽樣](https://doi.org/10.1017/jpr.2020.56)。
- `PlackettLuceDistribution(weights:)` 的物件權重皆正，依序按剩餘權重比例獲選。抽樣將獨立指數等待時間由短到長排列。`rankMoments(of:)` 的物件編號從 0 起算，回傳的名次從 1 起算。
- `MallowsDistribution(center:dispersion:)` 與 Plackett–Luce 都回傳編號 0 到 n−1 的完整排列，第一格為第一名。Mallows 機率與 exp(−θD) 成正比，θ ≥ 0，D 為相對中心排列的 Kendall 逆序對數。可查詢 `inversionDistance(of:)`、`expectedDistance`、`distanceVariance`。用各步獨立的截斷幾何次數和二元索引樹抽樣。
- `ContingencyTableDistribution(rowTotals:columnTotals:)` 使用獨立性虛無假設下固定邊際總數的非負整數表。列總數與欄總數各自加總須為同一正整數。逐列使用多元超幾何，並提供矩陣版 `logProbability(of:)`、`mean`、`covariance(between:and:)`、批次抽樣及概似。參考 [SciPy random_table](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.random_table.html)。

## 連接函數與自訂邊際

`CopulaLaw` 的觀測值為開單位超立方體內的向量，所有邊際均為 (0,1) 均勻分配，各自平均 1/2、變異數 1/12。若要換成自選的連續邊際，依序傳入 `[any ContinuousLaw]`。換算後的聯合密度為 c(F₁(x₁),…,F_d(x_d)) 乘上所有邊際密度。

```swift
import StatSwiftDistributions

let dependence = try ArchimedeanCopula.clayton(dimension: 2, theta: 1.5)
let margins: [any ContinuousLaw] = [
    ContinuousDistribution.exponential(rate: 2),
    ContinuousDistribution.gamma(shape: 3, rate: 1)
]
var rng = SimulationRNG(seed: 204)
let times = try dependence.sample(marginals: margins, using: &rng)
print(times, try dependence.logDensity(at: times, marginals: margins))
print(try dependence.cdf([0.3, 0.7]))
```

`cdf` 仍使用均勻尺度上的座標。邊際觀測值極端時，若有限的對數尾機率轉回一般機率後捨入至 0 或 1，轉換方法會擲出數值錯誤。

| 建構器 | 參數化與範圍 |
|---|---|
| `EllipticalCopula.gaussian` | 正定相關矩陣 R，多元常態各座標套用標準常態的 CDF。 |
| `EllipticalCopula.studentT` | 正定相關矩陣 R，自由度 ν > 0，多元 t 各座標套用標準 t 的 CDF。兩種橢圓模型都提供 `kendallsTau`，元素為 2 asin(Rᵢⱼ)/π。 |
| `ArchimedeanCopula.clayton` | θ ∈ [0,10⁶]，θ > 0 時 C(u) = (1 + Σ(uᵢ^(−θ)−1))^(−1/θ)。θ = 0 時獨立。 |
| `ArchimedeanCopula.gumbel` | θ ∈ [1,10⁴]，C(u) = exp(−(Σ(−log uᵢ)^θ)^(1/θ))。θ = 1 時獨立。 |
| `ArchimedeanCopula.frank` | θ ∈ [0,30]，生成函數 ψ(s) = −log(1−(1−exp(−θ)) exp(−s))/θ。θ = 0 時獨立。 |
| `BivariateCopula.farlieGumbelMorgenstern` | θ ∈ [−1,1]，C(u,v) = uv(1+θ(1−u)(1−v))。 |
| `BivariateCopula.aliMikhailHaq` | θ ∈ [−1,1]，C(u,v) = uv/(1−θ(1−u)(1−v))。 |
| `BivariateCopula.plackett` | 等勝算比 θ ∈ [10⁻¹⁰,10¹⁰]，θ = 1 時獨立。 |
| `BivariateCopula.joe` | θ ∈ [1,10⁴]，a = (1−u)^θ，b = (1−v)^θ，C(u,v) = 1−(a+b−ab)^(1/θ)。 |
| `BivariateCopula.galambos` | θ ∈ [0,10⁴]，x = −log u，y = −log v，C(u,v) = uv exp((x^(−θ)+y^(−θ))^(−1/θ))。θ < 10⁻⁶ 使用獨立極限。 |
| `BivariateCopula.huslerReiss` | λ ∈ [10⁻⁶,10⁴]，x、y 同上，z = log(x/y)/(2λ)，C(u,v) = exp(−xΦ(λ+z)−yΦ(λ−z))。 |

三種阿基米德連接函數提供 `cdf`，抽樣分別使用共用的伽瑪、正穩定及對數級數亂數。密度由生成函數的高階導數計算，參考 [Hofert、Mächler 與 McNeil](https://arxiv.org/abs/1108.6032)。二維專用型別另提供 `conditionalCDF(_:givenFirst:)`，傳入第二座標與給定的第一座標，抽樣時使用這個條件分配的反函數。參數化對照可參考 [R copula 套件手冊](https://cran.r-project.org/web/packages/copula/copula.pdf)。

## 矩形機率

```swift
import StatSwiftDistributions

let scores = try EllipticalDistribution.studentT(
    degreesOfFreedom: 12, location: [0, 0], scale: [[1, 0.5], [0.5, 1]]
)
let r = try scores.rectangleProbability(lower: [-.infinity, -.infinity], upper: [2.18, 2.18])
print(r.value, r.errorEstimate, r.converged, r.method)
```

`rectangleProbability` 計算多元常態或多元 t 落在上下界之間的機率，界限可為正負無窮。常態三維、t 二維以內採確定性求積，更高維採隨機平移格點。`errorEstimate` 是誤差估計，不是嚴格的誤差界。維度高或容許差小時計算較久，超過 `maximumEvaluations` 會傳回目前估計並把 `converged` 設為 `false`。見[方法卡](cards/rectangle-probability.md)。

## 計算上限與驗證

- 以矩陣階數直接配置陣列時，矩陣貝他、LKJ、均勻球面與球體的維度上限為 4096，正交標架的列數上限也為 4096。球的半徑須為正且是正規浮點數。角中央高斯至少二維。
- von Mises–Fisher 與球面冪次支援 2 到 1024 維，集中度為 0 到 10¹²。Bingham 支援 2 到 512 維，集中度最大與最小的差不超過 500。這些為數值實作限制。Bingham 和 von Mises–Fisher 的拒絕抽樣各以十萬次為限。
- 計數總和使用能區分相鄰整數的範圍，最多 2⁵³−2。Dirichlet–多項系列試驗數與負超幾何各未標記類別的母體數至多 2⁵²。伽瑪混合產生的卜瓦松速率仍受亂數產生器的 2⁵² 上限約束。
- Fisher 非中央超幾何以 d 表示類別數、k = min(n,N−n)。須滿足 d ≤ 1024 與 d(k+1) ≤ 4096。卜瓦松多項查詢指定計數時，先省略最大的一類。其餘正計數各加 1 的乘積 S 須 ≤ 10⁶，且 S × 試驗數 × 正計數類別數 ≤ 5×10⁷。這個查詢限制不影響直接抽樣。
- Ewens 和 Mallows 的大小上限為 10⁶。Ising 使用 2ᵈ 個狀態，d ≤ 18。行列式點過程若傳入特徵矩陣，列數與欄數各至多 4096。列聯表最多 2²⁴ 格。
- 阿基米德連接函數支援 2 至 256 維。Frank 限非負相依，較大 θ 的對數級數抽樣可能超出整數範圍。
- 請優先使用對數密度與對數質量。取指數、直接查詢動差或還原極端尺度時可能發生浮點溢位或下溢。若正定性因捨入而無法判定，作為參數會拒絕初始化，作為觀測則視為不在開支撐集內。抽樣時若無法保持支撐條件會回報數值錯誤。
- 測試位於 `Tests/StatSwiftDistributionsTests/Vectors/`。涵蓋固定種子、參數與支撐集、有限空間完整列舉、抽樣動差、對數尾端，以及以 SciPy、數值積分和高精度混合偏導數預先取得的基準值。執行 `swift test --jobs 2` 即可，無須 Python 或 R。
