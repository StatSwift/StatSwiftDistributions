# 亂數產生與拒絕抽樣

對照 Robert 與 Casella（2004）《Monte Carlo Statistical Methods》第 2 版第 2 章（頁 35–77）及附錄 A（頁 581–584）。以下頁碼採印刷版。文中的 A.3–A.18 是演算法編號，附錄的分配另列於後。

`SimulationRNG` 仍以 SplitMix64 供應亂數。沿用原本的 `standardNormal()`、`binomial(trials:probability:)` 或其他既有呼叫，種子和亂數消耗順序不變。新方法可在同一個模擬實驗裡交錯使用。選用不同演算法時，即使分配相同，逐筆結果也可能不同。

## 第 2 章演算法對照

表內省略 `SimulationRNG` 前綴與可省略的參數。括號內為書頁。

| 編號 | Swift 呼叫 | 用途與條件 |
|---|---|---|
| A.3（43） | `boxMullerPair()` | 兩個均勻數得到兩個獨立標準常態，第一項和既有 `standardNormal()` 相同 |
| A.4（51） | `acceptReject(proposal:logEnvelope:logTarget:)` | 固定提議，可傳純量或向量，容許未正規化密度 |
| A.5（54） | `squeezedRejection(proposal:logEnvelope:logLowerBound:logTarget:)` | 用同一個均勻數先比下界，必要時才計算目標 |
| A.6（55） | `poisson(rate: λ, method: .atkinson)` | 原內插常數，限定 λ ≥ 30。另有保守上界，見下文 |
| A.7（57） | `AdaptiveRejectionSampler.sample(using:)` | 對數凹密度的適應性拒絕抽樣（ARS），不用導數 |
| A.8（63） | `polarNormalPair()` | 極座標法，僅保留半徑平方介於 0 和 1 的點 |
| A.9（64） | `normalByExponentialRejection()` | 兩個指數亂數決定是否接受半常態，再給隨機正負號 |
| A.10（64） | `poisson(rate: λ, method: .product)` | 在對數尺度累加到達時間，平均需要 λ + 1 個均勻數 |
| A.11（65） | `binomial(trials: n, probability: p, method: .knuth())` | Beta 次序統計量分割，預設剩 16 次以內改做伯努利試驗 |
| A.12（65） | `studentTByKinderman(degreesOfFreedom: ν)` | 分段提議的尾端衰減如 x⁻²，限 ν ≥ 1 |
| A.13（65） | `uniformByRejection(upperBound: α)` | 在單位區間拒絕不小於 α 的值，須 0 < α ≤ 1 |
| A.14（66） | `gamma(shape: α, method: .chengFeast)` | Cheng–Feast 法，α > 1 |
| A.15（66） | `gamma(shape: α, method: .ahrensDieter)` | Ahrens–Dieter 法，0 < α ≤ 1 |
| A.16（69） | `generalizedRejection(proposal:logTarget:)` | 每輪可換提議與包絡，目標固定 |
| A.17（71） | `PiecewiseExponential.sample(using:)` | 按面積選段，對各段的截短指數密度作反函數變換 |
| A.18（75） | `KISS1993(i:j:k:)`、`nextUInt32()` | 歷史統計模擬，三個狀態依序為 32、32、31 位元 |

## 從均勻數建立新分配

- **反函數法（頁 39–41）**。已知分位數函數可用 `inverseTransform(quantile:)`。只有累積分布函數時用 `inverseTransform(lower:upper:maxIterations:cdf:)`。`SimulationRNG.generalizedInverse` 回傳區間內使 F(x) ≥ p 的最左可表示點。有限搜尋區間須包含分位數，若左端本身已滿足條件就回傳左端。僅能檢查求值點的單調性，允許 8 個浮點末位的數值誤差。`normalByInversion()` 使用 `erfc` 反解較小的一側尾端機率。
- **離散反函數（頁 44、64）**。`DiscreteSampler(weights:)` 接受非負相對權重，`init(logWeights:)` 接受對數權重，以負無窮大表示零。可反覆呼叫 `sample(using:)` 或 `quantile(_:)`。索引從 0 起算，分位數機率範圍為 (0, 1]。`DiscreteSampler.binomial` 與 `.hypergeometric` 以相鄰機率比建表，後者的索引還要加上 `lower` 才是成功數。
- **混合（頁 45–46、67、77）**。`mixture(weights:component:)` 先選成分，`mixture(latent:conditional:)` 先產生潛在變數。`PiecewiseLinearDensity(knots:heights:)` 依梯形面積選區間，精確反解線性內插後的密度。若原密度非分段線性，這個近似會保留離散網格的誤差。
- **次序統計量（頁 44、65）**。`uniformOrderStatistics(count:method:)` 可選 `.sorting` 或 `.exponentialSpacings`。後者用 n + 1 個指數間距產生 n 個次序統計量，避免最後一個值固定為 1。`dirichletBySpacings(counts:)` 將均勻間距合併成指定的正整數參數。
- **一維轉換（頁 63–67、71）**。`laplace`、`logistic`、`cauchy` 及最大值型 `gumbel` 使用位置與正尺度。`arcsine()` 在 [0, 1] 上取樣。`weibull(shape:rate:)` 的存活函數是 exp(−βxᵅ)，`weibullByMixture` 先產生 Γ(2, β) 的隨機上界，再以均勻亂數縮小後取 1/α 次方。另有 `burr(shape:coefficient:)`、`generalizedGumbel(shape:)`、`logitNormal`、`generalizedInverseGaussian`。
- **常態與截短常態（頁 52–54、64、69）**。`normalByCauchyRejection()` 採柯西提議和泰勒下界，`cauchyByNormalRatio()` 則用一對獨立常態的比值。`approximateNormalByUniformSum(count:)` 是有界的中央極限定理近似。`truncatedNormal(mean:standardDeviation:lower:upper:)` 在單側尾端用平移的截短指數提議，左尾反射，跨中心的窄區間用均勻提議，較寬者用常態提議。

### 拒絕、擠壓與重新利用

```swift
import Foundation
import StatSwiftDistributions

var rng = SimulationRNG(seed: 45)
let draw = try rng.squeezedRejection(
    proposal: { $0.uniform() },
    logEnvelope: { _ in 0 },
    logLowerBound: { 2 * log($0) },
    logTarget: { log($0) }
)
print(draw.value, draw.attempts, draw.densityEvaluations, draw.acceptedBySqueeze)
```

這裡在 (0, 1) 使用 x² ≤ x ≤ 1，接受後的正規化密度是 2x。`RejectionDraw.attempts` 含最後一次成功的提議，`densityEvaluations` 計算實際目標求值次數。提議的密度為 g 時，`logEnvelope` 必須給出 log(Mg)。上下界和目標也可同減一個已知函數，只要保留對數差。程式只能檢查實際求值處的關係，跳過目標時尤其無法代為證明下界有效。

A.16 的回呼收到從 1 開始的輪次與亂數產生器，須一起傳回該輪的提議值和 log(gᵢ/εᵢ)。對正規化目標，若每輪上界有效，且所有 (1−εᵢ) 的無窮乘積為零，最終接受的機率為 1。實作仍會檢查 `maxAttempts`。

`differenceMixture(weight:proposal:logRatio:)` 依習題 2.27 抽取與 f₁−εf₂ 成正比的分配。提議來自 f₁，須 0 ≤ ε < 1 且 f₁ ≥ εf₂。`recycleRejected` 用於習題 2.30(f)，只適用已遭原上界拒絕的提議，且新舊上界必須共用同一個 g、僅常數不同。`cauchyPriorNormalPosterior(observation:)` 直接實作習題 2.29 的單筆常態觀測與柯西先驗。

### 適應性拒絕抽樣

```swift
import Foundation
import StatSwiftDistributions

var rng = SimulationRNG(seed: 7)
var ars = try AdaptiveRejectionSampler(
    lower: 0, initialPoints: [0.1, 1, 3], maximumPoints: 64
) { log($0) - $0 }
let sample = try (0..<5_000).map { _ in try ars.sample(using: &rng) }
print(sample.reduce(0, +) / Double(sample.count), ars.supportPoints.count)
```

目標正比於 x exp(−x)，平均數為 2。這裡採 [Gilks 的無導數方法](https://academic.oup.com/book/54041/chapter-abstract/422210183)，以節點間割線作下界、相鄰割線往外延伸作上界。需至少 3 個不同的有限節點，對數密度在節點也須有限。左端無界時第一條割線須上升，右端無界時最後一條須下降。若無法證明對數凹性，應先另找有效的提議包絡。

每次求出新點的目標密度就可更新節點，包括該次被拒絕的點。達到 `maximumPoints` 後固定包絡繼續抽樣。`useSqueeze: false` 可停用下界判斷。`proposal` 是當前的分段指數分配，可單獨取樣或查 `logDensity(at:)`，`logEnvelopeMass` 則保留原目標尺度。重複抽樣時應沿用同一個抽樣器，變更目標或條件參數時須重新建立。

| 專用抽樣器 | 回傳尺度與假設 |
|---|---|
| `captureLogOdds` | 例 2.25，固定母體與捕捉數，對數勝算具有常態先驗 |
| `poissonRegressionCoefficient` | 例 2.26、習題 2.38，log λᵢ = offsetᵢ + predictorᵢ × θ。抽截距時 predictor 全填 1，抽斜率時把截距填入 offset |
| `logGeneralizedInverseGaussian` | 習題 2.40(d)，原密度正比於 xᵖ exp(−ax−b/x)，a、b 為正。抽樣器回傳 log x，已含雅可比項 |
| `logGammaRate` | 習題 2.41(d)，給定各組潛在速率及共用的形狀參數，回傳共用速率的對數。預設先驗為 Γ(0.1, 1) |

## 附錄 A 的參數與抽樣方式

下表仍以 `rng` 表示 `SimulationRNG`。所有形狀、尺度及自由度須為有限正數。標準差和變異數請依參數名稱區分。

| 附錄 | 分配與方法 | 參數與演算法 |
|---|---|---|
| A.1 | `normal`、`multivariateNormal(mean:covariance:)`、`logNormal` | 多元常態使用正定共變異數矩陣。對數常態的平均數與標準差參數皆在對數尺度 |
| A.2 | `gamma(shape:rate:)`、`erlang`、`exponential`、`chiSquared` | Γ(α,β) 平均 α/β，預設速率 β = 1。α = 1 用指數，小於 1 用 A.15，大於 1 用 A.14 |
| A.3 | `beta(alpha:beta:method:)` | 預設 `.gammaRatio`。`.johnk` 適合小形狀，`.uniformRejection`、`.truncatedNormalRejection` 須兩者 ≥ 1，`.orderStatistic`、`.exponentialSums` 限正整數 |
| A.4 | `studentT`、`multivariateStudentT(degreesOfFreedom:location:scale:)` | 慣用方法接受任意正自由度，所有分量共用同一個卡方亂數。ν > 2 時共變異數為 νΣ/(ν−2)，Σ 是尺度矩陣 |
| A.5 | `fisherF`、`fisherFByExponentialSums` | 獨立卡方各除以自身自由度，再取分子與分母比。指數和法限偶數自由度 |
| A.6 | `inverseGamma(shape:scale:)` | 取 Γ(α, rate: β) 的倒數，密度指數項為 exp(−β/x) |
| A.7 | `noncentralChiSquared` | 非中央參數 λ ≥ 0。ν ≥ 1 預設用 `.normalShift`，位移為 √λ，ν < 1 改用 `.poissonMixture` |
| A.8 | `dirichlet(concentrations:)` | 對數尺度正規化獨立 Gamma，輸入須非空，各分量為正 |
| A.9 | `pareto(shape:minimum:)` | 第一型 Pareto，起點必須大於零 |
| A.10 | `binomial(trials:probability:)` | 原方法逐次做伯努利試驗。可加 `method: .knuth()` 或 `.inversion` |
| A.11 | `multinomial(trials:probabilities:)` | 以剩餘試驗次數及條件機率逐類抽二項計數。機率總和容許 10⁻¹² 的捨入誤差 |
| A.12 | `poisson(rate:method:)` | λ = 0 回傳 0，0 < λ < 30 預設乘積法，λ ≥ 30 預設保守的 Atkinson 法。另有 `.inversion` |
| A.13 | `negativeBinomial(successes:probability:)`、`geometric` | 計算指定成功次數前的失敗數，0 < p ≤ 1，幾何分配從 0 起算 |
| A.14 | `hypergeometric(population:successes:draws:)` | 直接指定母體成功數 K，抽樣數可以等於母體大小。預設不放回法，可選 `.inversion` |

固定同一個位置及尺度矩陣時，`EllipticalSampler(location:scale:)` 可重用 Cholesky 分解，提供 `normal(using:)` 與 `studentT(degreesOfFreedom:using:)`。矩陣須對稱正定。先標準化為相關矩陣，若第 j 個樞紐不超過 8j 倍的機器精度（j 從 1 算起），視為無法可靠判定正定性，擲出 `invalidMatrix`。

Γ(α,β) 在 0 < α < 1 時另有 `.betaExponential` 與 `.shapeAugmentation` 兩種表示。`gammaByRejection` 對較小形狀 a 使用較小的速率 b，預設 b = βa/α。`rightTruncatedGamma` 在截斷點位於平均數左側時，以有限 Beta 混合作提議，再用完整密度校正。截斷點在平均數或更右側時直接拒絕越界的 Gamma 樣本。

`logarithmicSeries(probability:)` 沿用習題 2.2 的記號，機率為 −(1−p)ᵏ/(k log p)，k 從 1 算起，須 0 < p < 1。可選 `.geometricMixture` 或 `.inversion`。

## 歷史序列與準蒙地卡羅

- `KISS1993` 依第 75 頁的歷史規格，固定以無號 32 位元實作。j 不得為 0，k 介於 1 和 2³¹−1。`next()` 合併兩次輸出成 64 位元，`uniform()` 使用一個 32 位元輸出的格點中值。這個類型只用於歷史模擬。
- `UniformMap` 提供帳篷映射、邏輯斯映射、反正弦累積分布函數與同餘映射。`UniformDiagnostics` 回報分箱次數、指定間距的樣本相關係數及一維星差異度。單次均勻性檢查無法保證獨立性。帳篷映射在有限二進位精度下終會落入 0。
- [StatSwiftMonteCarlo](https://github.com/StatSwift/StatSwiftMonteCarlo) 另提供 `HaltonSequence(dimensions:startingAt:)`。它以不同質數為底，按位反轉索引。預設從 1 開始，支援 1 到 4,096 維。`point(at:)` 不移動游標，`next()` 依序前進，索引耗盡時擲出 `indexExhausted`。`integrate(samples:)` 在單位超立方體上取點，結果為確定性平均，不能直接套用獨立樣本的蒙地卡羅標準誤。在高維度或很大的索引下，須留意投影結構與浮點精度。

## 公式核對與數值限制

1. 第 42、52 頁與附錄 A.2 的速率記號須一致。單位指數和應除以 β。習題 2.3、2.20 所列的 Γ(4,7) 比目標 Γ(4.3,6.2) 的右尾更薄，密度比無上界，直接套用 A.4 會出錯。負二項的混合 Gamma 採速率 p/(1−p)，才會得到 n(1−p)/p 的平均失敗數。
2. 例 2.11 的 Jöhnk 法對第二個均勻數取 1/β 次方。第 53 頁的平移指數提議以 `(a + hypot(a, 2)) / 2` 為最佳速率，a 為標準化下界。例 2.22 的常態下界只在 |x| < √2 時為正。
3. [Atkinson（1979）](https://academic.oup.com/jrsssc/article/28/1/29/6953905) 的邏輯斯提議以 β = π/√(3λ) 表示尺度的倒數。A.6 原常數 c = 0.767 − 3.36/λ 來自數值內插。`.atkinson` 保留此值，若觀察到包絡不足會擲錯。預設 `.atkinsonConservative` 用較寬鬆的解析上界。對 n = round(x)，提議密度 g 滿足 1/g(x) ≤ [3 + exp(β/2 + β|n−λ|)]/β。將 Poisson 機率乘上 exp(t(n−λ)) 後，可改寫為速率 λ exp(t) 的機率乘上 exp(λ(exp(t)−1−t))。取 t 為 0、β、−β，以各自眾數的 Stirling 上界即可限制整個密度比。
4. A.7 依 A.17 抽取截短指數段。只有水平段可以用區間內均勻數直接抽樣。兩側無界的尾段分別積分，取樣時以 `expm1`、`log1p` 避免過大的指數或相消。
5. A.11 的條件分支依次序統計量校正。若 θ 小於第 i 個次序統計量 V，僅剩 i−1 次可能成功，條件機率為 θ/V。否則已成功 i 次，剩餘機率為 (θ−V)/(1−V)。最後的伯努利試驗須用更新後的 θ。
6. A.14 的窄帶寬度依印刷版使用 1/√α。利用 log(u) ≤ u−1 和 log(w) ≥ 1−1/w，可用 (α−1)(w−1)²/w ≤ 2(1−u) 快速接受，其餘再檢查完整對數條件。A.15 只用於 α ≤ 1，否則尾端接受機率會超過 1。
7. 附錄的 F 採分子與分母自由度的標準順序。非中央卡方變異數為 2ν + 4λ，負二項組合數為 C(n+k−1,k)，超幾何成功母數為 K = pN。程式依這些分配表示取樣。
8. 所有拒絕迴圈都有次數上限，通常為 100,000 次。耗盡時擲出 `RandomGenerationError.attemptLimitExceeded`，勿把失敗當成數值零或任意略去，特別是乘積法的嘗試次數和輸出相關。反函數查表、極小尾端與非常集中的分配受限於浮點可表示範圍。正值若無法表示會回報 `numericalOverflow`，Beta 或 Dirichlet 分量則可能捨入到 0 或 1。
9. Poisson 速率與 Knuth 法的非退化試驗數以 2⁵² 為上限。二項與超幾何查表的索引跨度、截短 Gamma 混合的最高次數及均勻診斷分箱上限為 1,000,000。Poisson 查表從眾數向外展開，兩側剩餘相對機率分別小於 2⁻⁶⁰ 時截尾，`maxAttempts` 同時限制表長。逐次伯努利、指數和與不放回法的成本仍隨實際抽取次數成長。

## 驗證方式

`Tests/StatSwiftDistributionsTests/RandomGeneration` 包含固定序列、分位點與分配函數、動差、矩陣、包絡和極端尺度測試。以 `swift test --jobs 2` 執行，毋須 R 或其他外部程序。另以 R 獨立對照 35 組各 50,000 筆的經驗累積分布，最大絕對差為 0.00737 以下。這些結果是特定種子的實測值，不保證未來樣本的誤差。
