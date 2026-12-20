# 整數分配與等候時間

本頁的 58 種分配都遵循 `IntegerLaw`。下尾為 P(X ≤ k)，上尾為 P(X > k)。下尾分位數取使累積機率至少為 p 的最小支撐點，上尾分位數取使上尾機率至多為 p 的最小支撐點。若所求端點是無窮，`Int` 無法表示，會擲出 `ProbabilityError.numerical`。

## 先選擇計數方式

- 需要第 r 次成功前的失敗數時，獨立、成功率固定可用既有的 `CountDistribution.negativeBinomial`。有限母體不放回抽取可用 `negativeHypergeometric`。若整批試驗的成功率來自一次貝他抽樣，可用 `betaNegativeBinomial`。
- 觀察固定 n 次的成功數時，每次成功率不同且彼此獨立可用 `poissonBinomial`。共用隨機成功率可用 `betaBinomial`。下一次的成功率取決於前一次結果可用 `markovBinomial`。
- 不放回且標記物有不同權重時，Fisher 模型將整批樣本依標記總數加權，Wallenius 模型每抽一次都更新剩餘權重。兩者在勝算比為 1 時都回到超幾何分配。
- 觀察重複購買、理賠或故障等事件時，若每群大小是已知有限整數分配，可將單群大小的質量表傳給 `compoundPoisson`。

```swift
import StatSwiftDistributions

let survey = FiniteDiscreteDistribution.negativeHypergeometric(
    population: 20, marked: 8, target: 4
)
let withinFive = try survey.cdf(5)
let severe = try DiscreteMassTable.categorical(values: [0, 1, 3], weights: [5, 1, 2])
let claims = CompoundCountDistribution.compoundPoisson(rate: 8, severity: severe)
let limit = try claims.quantile(1e-12, upperTail: true)
let probabilities = try claims.tails(at: limit)
var rng = SimulationRNG(seed: 5182)
let draws = try claims.sample(count: 1_000, using: &rng)
print(withinFive, limit, probabilities.logUpper, draws.count)
```

`FiniteDiscreteDistribution`、`DiscreteDistribution`、`BranchingDistribution`、`CompoundCountDistribution` 是列舉，求值時檢查參數。`DiscreteMassTable`、`LatticeDistribution` 和 `WaitingTimeDistribution` 在建構時先算好可重複使用的資料，建構器需加 `try`。表中的參數依呼叫順序排列，等號表示預設值。

以下的範圍列出一般情形。權重為零、機率為 0 或 1、事件率為 0 時，實際支撐集可能縮小。`DiscreteMassTable.support` 只列出正質量的點。

## 解析計算的有限分配

[`FiniteDiscreteDistribution`](../Sources/StatSwiftDistributions/Discrete/FiniteDiscreteDistribution.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/FiniteDiscreteTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| 點質量 | `pointMass(value)` | 集中於任意一個 Int 值 |
| 伯努利 | `bernoulli(probability)` | 成功率 p ∈ [0,1]，失敗為 0、成功為 1 |
| 離散均勻 | `uniform(lower, upper)` | 從 lower 到 upper 的整數等機率，包含兩端，可涵蓋整個 Int 範圍 |
| 負超幾何 | `negativeHypergeometric(population, marked, target)` | N 個物件中有 M 個標記，不放回抽至第 r 個標記前的未標記數，0…N−M。r = 0 時為 0 |
| 貝他－二項 | `betaBinomial(trials, alpha, beta)` | n 次試驗共用一次 Beta(α,β) 成功率，α、β > 0，成功數為 0…n |

狄利克雷－多項分配若只觀察一類，得到的就是貝他－二項。令 α 為該類濃度，β 為其他所有類別的濃度總和。

## 類別、位數與有限冪次分配

[`DiscreteMassTable`](../Sources/StatSwiftDistributions/Discrete/DiscreteMassTable.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| 類別分配 | `categorical(values, weights)` | 任意整數與非負有限權重，合併重複值，只保留正權重的整數 |
| Benford 首位數 | `benford(base = 10)` | 基數 b ≥ 2，首位有效數字為 1…b−1，質量為 log(1+1/k) / log b |
| 有限 Zipf–Mandelbrot | `zipf(maximum, exponent, offset = 0)` | k 為 1…maximum，權重 (k+offset)⁻ˢ，s ≥ 0、offset > −1 |

## 相異類別與抽樣計數

[`DiscreteMassTable`](../Sources/StatSwiftDistributions/Discrete/SamplingTables.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/MassTableTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| 卜瓦松二項 | `poissonBinomial(probabilities)` | 獨立且成功率可相異的伯努利成功數，0…試驗數 |
| Ewens 相異類別數 | `ewens(sampleSize, concentration)` | 第 i+1 次出現新類別的機率為 θ/(θ+i)，θ > 0，非空樣本取 1…n，空樣本取 0 |
| 佔用格數 | `occupiedCategories(categories, draws)` | n 次等機率有放回抽樣中相異類別數，1…min(n,類別數)，n = 0 時為 0 |
| 首次重複抽取次數 | `firstRepeat(categories)` | 等機率有放回抽取，計入首次重複那一次，2…類別數+1 |
| 離散均勻次序統計量 | `uniformOrderStatistic(maximum, draws, rank)` | 獨立均勻抽取 1…maximum，取由小到大第 rank 個觀測，重複值分開排序 |
| Fisher 非中央超幾何 | `fisherNoncentralHypergeometric(population, marked, draws, odds)` | 一次取出 d 個，標記數 k 的超幾何權重乘 oddsᵏ，odds > 0，max(0,d+M−N)…min(d,M) |
| Wallenius 非中央超幾何 | `walleniusNoncentralHypergeometric(population, marked, draws, odds)` | 逐次不放回，每個剩餘標記的相對權重為 odds > 0，標記數為 max(0,d+M−N)…min(d,M) |

## 排列、秩與總和

[`DiscreteMassTable`](../Sources/StatSwiftDistributions/Discrete/RankTables.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/RankTableTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| Wilcoxon 符號秩和 | `wilcoxonSignedRank(size)` | 無零差、無同秩，獨立等機率正負號下的正秩和，0…n(n+1)/2 |
| Mann–Whitney U | `mannWhitney(firstCount, secondCount)` | 無同秩且組別可交換，第一組秩和減最小秩和，0…mn |
| 二元游程數 | `runs(firstCount, secondCount)` | 固定兩類數目 a、b 隨機排列，兩類皆有時取 2…min(a+b,2 min(a,b)+1)，單類取 1，空樣本取 0 |
| 隨機排列固定點數 | `fixedPoints(size)` | n 個相異元素均勻排列，0…n 內可達的固定點數，不可能恰為 n−1 |
| 隨機排列逆序數 | `inversions(size)` | n 個相異元素均勻排列，逆序對數為 0…n(n−1)/2 |
| 公平骰子總和 | `diceSum(dice, sides)` | n 顆各取 1…s 的獨立公平骰子，總點數為 n…n×s |

秩統計量使用無同秩下的精確虛無分配。Wilcoxon 符號秩和另假設差值不為零，且符號在給定絕對值後獨立等機率。

## 相依試驗、序列與無母數檢定

[`DiscreteMassTable`](../Sources/StatSwiftDistributions/Discrete/SequenceTables.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/SequenceTableTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| 離散三角 | `triangular(lower, mode, upper)` | lower…upper，眾數權重為 1，兩側線性遞減至範圍外相鄰點的 0 |
| Conway–Maxwell–二項 | `conwayMaxwellBinomial(trials, probability, dispersion)` | 0…n，權重 C(n,k)^v p^k (1−p)^(n−k)，v 為有限實數 |
| 馬可夫二項 | `markovBinomial(trials, initialProbability, successAfterFailure, successAfterSuccess)` | 首輪及上輪失敗、成功後的成功率分別指定，成功數 0…n |
| 最長連續成功次數 | `longestSuccessRun(trials, probability)` | n 次獨立伯努利試驗中最長的連續成功次數，0…n |
| 伯努利樣式出現次數 | `patternCount(_ values, trials, probability)` | 長度 m 的布林樣式在 n 次試驗中出現的次數，含重疊，取 0…max(0,n−m+1) 中可達的整數 |
| Spearman 平方秩差總和 | `spearmanSquaredDistance(size)` | 無同秩且排列等機率，Σ(i−π(i))²，取 0…n(n²−1)/3 中可達的偶數 |
| 兩樣本 Kolmogorov–Smirnov 統計量（整數化） | `kolmogorovSmirnov(firstCount, secondCount)` | 連續同分配虛無假設下的雙尾統計量 D 乘兩樣本數之積 mn，取 1…mn 中可達的整數 |

當 n ≥ 2 時，若平方秩差總和為 S，Spearman 秩相關係數為 1−6S/[n(n²−1)]。兩樣本 Kolmogorov–Smirnov 統計量則將表中的整數除以兩組樣本數之積。兩者都假設無同秩。

## 無界整數分配

[`DiscreteDistribution`](../Sources/StatSwiftDistributions/Discrete/DiscreteDistribution.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| 幾何 | `geometric(probability)` | 成功率 p ∈ (0,1]，首次成功前的失敗數，從 0 起算 |
| 貝他－負二項 | `betaNegativeBinomial(successes, alpha, beta)` | 一次 Beta(α,β) 成功率，取得 r 個成功前的失敗數，r 為正整數，從 0 起算 |
| 對數級數 | `logarithmicSeries(probability)` | 0 < p < 1，正整數 k 的質量正比於 pᵏ/k |
| Yule–Simon | `yuleSimon(shape)` | ρ > 0，正整數 k 的質量為 ρ B(k,ρ+1) |
| Sibuya | `sibuya(shape)` | 0 < α ≤ 1，正整數 k 的機率為 (−1)ᵏ⁺¹ C(α,k) |
| Gauss–Kuzmin | `gaussKuzmin` | 正整數 k 的上尾為 log₂(1+1/(k+1)) |
| ζ（無限 Zipf–Mandelbrot） | `zeta(exponent, offset = 0)` | s > 1、offset > −1，正整數 k 的權重為 (k+offset)⁻ˢ |
| 離散 Laplace | `discreteLaplace(location = 0, decay, leftDecay = nil)` | 整數中心，向右與向左的相鄰質量比分別為 decay 與 leftDecay，皆在 (0,1)，預設相同，取全體整數 |
| 離散 Weibull | `discreteWeibull(shape, scale)` | 正形狀與尺度，非負整數 k 的上尾為 exp(−((k+1)/scale)^shape) |
| 離散 Lomax | `discreteLomax(shape, scale)` | 正形狀與尺度，非負整數 k 的上尾為 (1+(k+1)/scale)^(−shape) |
| 離散邏輯斯 | `discreteLogistic(location, scale)` | 位置與正尺度，連續邏輯斯向下取整，取全體整數 |
| 離散對數常態 | `discreteLogNormal(logMean, logStandardDeviation)` | 對數尺度的平均與正標準差，連續對數常態向下取整，取非負整數 |

離散 Weibull、Lomax、邏輯斯與對數常態都對連續變數向下取整，故 P(X > k) 可用原連續變數在 k+1 的上尾求得。離散常態則直接在整數格點上正規化原常態密度，列在下一節。

## 用相鄰質量比求和的整數分配

[`LatticeDistribution`](../Sources/StatSwiftDistributions/Discrete/LatticeDistribution.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/LatticeDistributionTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| Conway–Maxwell–Poisson | `conwayMaxwellPoisson(rate, dispersion)` | 非負整數 k，權重 λ^k/(k!)^v，λ、v ≥ 0，v = 0 時 λ < 1 |
| 超卜瓦松 | `hyperPoisson(rate, shape)` | 兩參數皆正，非負整數 k 的權重為 λᵏ/Γ(k+shape) |
| Bessel | `bessel(order, scale)` | 階數 ν > −1、尺度 s > 0，非負整數 k 的權重為 (s/2)^(2k) / (k! Γ(k+ν+1)) |
| 離散常態 | `discreteNormal(location, standardDeviation)` | 全體整數上的權重為原常態密度值，指定原密度的位置和正標準差 |

## 卜瓦松分枝過程

[`BranchingDistribution`](../Sources/StatSwiftDistributions/Discrete/BranchingDistribution.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/BranchingDistributionTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| Borel–Tanner（含 Borel） | `borel(rate, ancestors = 1)` | 每個個體平均子代數在 [0,1]，從 m 個祖先起算的總個體數為 m 以上整數 |
| 一般化卜瓦松 | `generalizedPoisson(rate, dispersion)` | 初代數服從平均 λ ≥ 0 的卜瓦松，每個個體平均子代數 θ ∈ [0,1]，總個體數從 0 起算 |

## 複合與混合計數

[`CompoundCountDistribution`](../Sources/StatSwiftDistributions/Discrete/CompoundCountDistribution.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/CompoundCountTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| Skellam | `skellam(positiveRate, negativeRate)` | 兩獨立卜瓦松計數之差，兩率皆正時取全體整數，一率為 0 時為單側或點質量 |
| Hermite | `hermite(singleRate, clusterRate, clusterSize = 2)` | 單次卜瓦松事件數加上整數群大小 m ≥ 2 乘獨立卜瓦松群數，非負整數，單次率為 0 時只取 m 的倍數 |
| Delaporte | `delaporte(poissonRate, successes, probability)` | 獨立卜瓦松與負二項失敗數之和，成功形狀可為正實數，取非負整數 |
| Pólya–Aeppli | `polyaAeppli(rate, probability)` | 卜瓦松群數，每群為從 1 起算的幾何，0 < p ≤ 1，總數取非負整數 |
| Neyman A 型 | `neymanTypeA(rate, clusterMean)` | 卜瓦松群數，每群大小亦為卜瓦松，兩率皆非負，總數取非負整數 |
| 卜瓦松－Lindley | `poissonLindley(rate)` | 用正參數 θ 的 Lindley 分配混合卜瓦松率，取非負整數 |
| 卜瓦松－逆高斯 | `poissonInverseGaussian(mean, shape)` | 混合率服從平均 μ > 0、形狀 λ > 0 的逆高斯，計數變異數為 μ+μ³/λ，取非負整數 |
| 複合卜瓦松 | `compoundPoisson(rate, severity)` | 卜瓦松事件數，單次非負整數損失額由 DiscreteMassTable 指定，取 0 或可達的損失額總和 |

## 首次到達與等候時間

[`WaitingTimeDistribution`](../Sources/StatSwiftDistributions/Discrete/WaitingTimeDistribution.swift) 的建構器與[數值測試](../Tests/StatSwiftDistributionsTests/Discrete/WaitingTimeTests.swift)

| 分配 | 建構器與參數 | 慣例及支撐集 |
| --- | --- | --- |
| 集滿類別等候時間 | `couponCollector(categories, target = nil)` | 每次等機率抽取 n 類之一，集滿指定 r 類為止，從 r 起算，預設集滿全部 |
| 伯努利樣式首次出現時間 | `pattern(_ values, probability)` | 以 true 表示成功，計入首次出現指定布林樣式的最後一次，從樣式長度起算 |
| 賭徒破產吸收時間 | `gamblerRuin(initial, goal, winProbability)` | 從 0 與 goal 之間的整數資本出發，每次增減 1，首次碰到任一端點的可達正整數時間 |
| 離散相位型 | `phaseType(initial, transitions)` | n 個暫態的起始機率與 n×(n+1) 轉移矩陣，最後一欄為吸收機率，取可達的正整數時間 |

若只關心樣式在固定長度序列中出現了幾次，請用 `DiscreteMassTable.patternCount`。例如樣式 `[true, true]` 在三次連續成功中出現兩次，首次出現時間為 2。

## 離散相位型範例

`initial` 是 n 個暫態的起始機率。每列的前 n 個數是下一步到各暫態的機率，最後一個數是吸收機率。起始機率及每列的總和須為 1，允許 10⁻¹³ 的浮點捨入差。每個暫態都必須有一條正機率路徑通向吸收狀態。

```swift
import StatSwiftDistributions

let time = try WaitingTimeDistribution.phaseType(
    initial: [0.75, 0.25],
    transitions: [[0, 1, 0], [0, 0, 1]]
)
let stats = try time.moments()  // 平均為 1.75，變異數為 0.1875
let probability = try time.probability(of: 2)  // 0.75
```

## 動差與數值範圍

- 分配沒有有限平均數或變異數時，相應欄位為 `nil`。Yule–Simon、離散 Lomax 及貝他－負二項的平均數分別需要 ρ、shape、α 大於 1，變異數則須大於 2。ζ 分配的平均數需要 s > 2，變異數需要 s > 3。Gauss–Kuzmin 以及 α < 1 的 Sibuya 兩者都發散。卜瓦松分枝過程若有正機率出現初代，且子代率為 1，兩者也都發散。
- 點質量、離散均勻及自訂類別可用完整的 `Int` 範圍。需要區分相鄰整數的公式，通常限制計數、位置及搜尋範圍的絕對值至 2⁵³−2。負二項的總試驗數也受此限制。參數超出容許範圍會擲出錯誤。參數正確時，落在支撐集外的機率為零。
- 有限質量表至多 1,000,000 格。動態規劃按尺寸估算工作量，上限為 20,000,000 次遞推。Spearman 平方秩差總和適用於 1 至 12 個觀測。相位型最多 64 個暫態，對應至集滿目標數、樣式長度或賭徒資本範圍內的暫態數。相位型先以矩陣平方儲存多步轉移，查詢時依時間的二進位展開選用。
- 卜瓦松二項、Wallenius、排列及秩統計量都先求完整質量表。單次損失額以 1,000,000 為上限。複合卜瓦松的 Panjer 遞推及卜瓦松－逆高斯的正項遞推最多算到第 1,000,000 項，Panjer 另限制 20,000,000 次乘加。極小機率可直接讀取 `logProbability`、`logLower` 與 `logUpper`。
- 貝他－二項、取整分配的動差、格點正規化及卜瓦松混合級數各有 1,000,000 項的計算上限。遇到級數或分枝尾端外插無法達到精度時會擲出 `ProbabilityError.didNotConverge`。有限動差超出 `Double` 範圍會擲出數值錯誤。抽樣另受底層亂數函式的大小與嘗試次數限制。
- 正形狀、正尺度、機率與各率參數必須是有限值。一般化卜瓦松在此採子代率介於 0 和 1 的分枝模型，僅涵蓋卜瓦松特例與過度離散側。貝他－負二項的成功數為正整數，既有的 `CountDistribution.negativeBinomial` 可接受正實數形狀。

## 計算依據與驗證

- [SciPy 負超幾何](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.nhypergeom.html) 觀察停止前的紅球數。與本頁參數對照時，紅球數為 N−M，藍球數為 M。另對照 [Fisher](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.nchypergeom_fisher.html)、[Wallenius](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.nchypergeom_wallenius.html)、[貝他－二項](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.betabinom.html) 和[貝他－負二項](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.betanbinom.html)。
- [NIST DLMF 的 Hurwitz ζ 展開](https://dlmf.nist.gov/25.11.iii) 用於冪次分配長尾。對數級數上尾的積分項使用[指數積分冪級數](https://dlmf.nist.gov/6.6.E2)與[不完全伽瑪連分數](https://dlmf.nist.gov/8.9.E2)。[高精度數值測試](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteDistributionTests.swift) 包含 10¹⁵ 的觀測值與一般機率已下溢的例子。
- [NIST 一般化卜瓦松](https://www.itl.nist.gov/div898/software/dataplot/refman2/auxillar/lpopdf.htm) 給出分枝過程質量。臨界時上尾衰減緩慢，依倍增區段外插至步長 1 的整數和，再用 Stirling 下界控制餘項。[actuar 分配手冊 C.4](https://cran.rstudio.com/web/packages/actuar/vignettes/distributions.pdf#page=31) 列出卜瓦松－逆高斯遞推式。
- 小型母體、二元序列、秩及排列的機率以完整列舉核對。秩和另對照 R 的 `dsignrank`、`psignrank`、`dwilcox` 與 `pwilcox`。[固定種子模擬](../Tests/StatSwiftDistributionsTests/Discrete/DiscreteBoundaryTests.swift) 檢查平均數、變異數及左尾頻率。一般建置與測試只使用 Swift。
