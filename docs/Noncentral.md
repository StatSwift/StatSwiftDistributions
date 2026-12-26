# 非中央分配與檢定統計量

所有分配均符合 `ContinuousLaw`。可用 `logDensity(at:)`、`density(at:)`、`cdf`、`tails(at:)`、`quantile(_:upperTail:)`、`moments()` 與 `sample(using:)`。未指定 `upperTail` 時取下尾。檢定力或顯著性機率很小時，直接取 `.upper` 或 `.logUpper` 可保留有效位數。以下以單尾 t 檢定與 Tukey 檢定為例。

```swift
import StatSwiftDistributions

let critical = try ContinuousDistribution.studentT(degreesOfFreedom: 24)
    .quantile(0.05, upperTail: true)
let alternative = NoncentralDistribution.studentT(degreesOfFreedom: 24, noncentrality: 2)
let power = try alternative.tails(at: critical).upper

let tukey = TestStatisticDistribution.studentizedRange(groups: 4, degreesOfFreedom: 16)
let adjustedP = try tukey.tails(at: 3.5).upper   // 約 0.102587
let cutoff = try tukey.quantile(0.05, upperTail: true)   // 約 4.046093
var rng = SimulationRNG(seed: 612)
let draws = try tukey.sample(count: 100, using: &rng)
```

## 非中央分配

下表的建構器皆屬於 `NoncentralDistribution`。自由度可以是非整數，須為有限正數。對 t 而言，非中央參數是可正可負的常態位移 δ。對 F 和貝他而言，非中央參數 λ 是位移平方和，須為有限非負數。

| 建構器 | 定義 | 支撐集 |
| --- | --- | --- |
| `.studentT(degreesOfFreedom:noncentrality:)` | (Z + δ) / √(V/ν)，Z 為標準常態，V 為獨立的中央卡方 | 全實數 |
| `.fisherF(numerator:denominator:noncentrality:)` | (X/m)/(Y/n)，兩個數字依序為分子與分母的自由度，僅 X 為非中央卡方 | [0, ∞) |
| `.beta(alpha:beta:noncentrality:)` | X/(X+Y)，自由度依序為 2α、2β，僅 X 為非中央卡方 | [0, 1] |
| `.doublyNoncentralF(numerator:denominator:numeratorNoncentrality:denominatorNoncentrality:)` | (X/m)/(Y/n)，兩個獨立卡方各有非中央參數 | [0, ∞) |
| `.doublyNoncentralBeta(alpha:beta:numeratorNoncentrality:denominatorNoncentrality:)` | X/(X+Y)，兩個非中央參數分別屬於 X 與 Y | [0, 1] |

- 非中央 t 先給定 S = √(V/ν)，對常態密度 Sφ(xS−δ) 或常態尾機率在 log S 尺度積分。正負觀測由反射關係處理。ν < 0.1 時 log S 的左尾很長，改對正的常態分子積分，並將 Φ(−δ) 加回下尾。δ = 0 時沿用中央 t。抽樣使用獨立常態與卡方。
- F 和貝他先給定兩個獨立的卜瓦松計數，平均數分別為各 λ 的一半。條件貝他的形狀為原形狀加上對應計數。F 以對數勝算轉換，分母保留原自由度。左右尾以正規化不完全貝他函數分開計算。密度端點取單側極限。抽樣在對數尺度計算兩個伽瑪亂數的比值。
- t 的平均數、變異數分別需要 ν > 1、ν > 2。F 的兩個門檻為分母自由度大於 2、大於 4，雙非中央 F 亦然。不存在有限動差時傳回 `nil`。貝他以兩個計數之和為條件，結合二項分配和全變異數公式。

參數慣例可對照 R 的 [t 分配](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/TDist.html)與[貝他分配](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Beta.html)。

## 卡方加權和與常態乘積

| 建構器 | 定義 | 支撐集 |
| --- | --- | --- |
| `WeightedChiSquareDistribution(weights:degreesOfFreedom:noncentralities:normalStandardDeviation:)` | Σ wᵢ χ²(νᵢ, δᵢ) + σZ，各項獨立，權重可正可負 | 權重皆正且 σ = 0 時為 [0, ∞) |
| `ProductNormalDistribution(means:standardDeviations:correlation:)` | 二元常態 (X, Y) 的乘積 XY，−1 < ρ < 1 | 全實數 |

- 常態二次型 (Z+b)ᵀA(Z+b) 的權重是 A 的特徵值，非中央參數是位移在對應特徵向量上的投影平方。特徵值由呼叫端計算。相同權重的項會合併，只剩一項時直接使用卡方分配。參數化與例子見[卡方加權和](cards/weighted-chi-square.md)與[常態乘積](cards/product-normal.md)的方法卡。
- 機率與密度都沿複數平面上的曲線反演動差母函數。曲線通過實軸上的鞍點，兩端彎向 exp(−sx) 衰減的方向，所以兩側的極小尾機率都直接計算。梯形法的步幅由 1/2 起減半，前後兩次的相對差小於 10⁻¹¹ 才停止，至多減半 12 次。
- 權重正負並存、沒有常態項而且自由度總和不大於 2 時，密度在原點發散，傳回正無窮。常態乘積一律如此。
- 以標準差為單位時，極接近原點（約 10⁻¹⁵⁰ 以內）的密度，以及權重正負並存、自由度總和只略大於 2 時的原點密度，可能回報數值錯誤或未收斂。常態乘積任一平均數超過標準差 10⁴ 倍時，兩項相消會損失有效位數。

## 學生化全距、相關係數與有限樣本 KS

以下使用 `TestStatisticDistribution`。

| 建構器 | 參數和定義 | 支撐集 |
| --- | --- | --- |
| `.studentizedRange(groups:degreesOfFreedom:)` | k ≥ 2 個獨立標準常態的全距除以獨立的 √(V/ν)，ν 為正數或正無窮 | [0, ∞) |
| `.dunnettOneSided(loadings:degreesOfFreedom:)` | 多對一比較的 max Tᵢ，任兩個 t 統計量的相關係數為 λᵢλⱼ，−1 < λᵢ < 1，ν 為正數或正無窮 | 全實數 |
| `.dunnettTwoSided(loadings:degreesOfFreedom:)` | 同上，取 max \|Tᵢ\|。λ 全為 0 時是學生化最大模數 | [0, ∞) |
| `.pearsonCorrelation(sampleSize:populationCorrelation:)` | 二元常態樣本相關係數，n ≥ 3，−1 < ρ < 1，預設 ρ = 0 | [−1, 1] |
| `.multipleRSquared(sampleSize:predictors:populationRSquared:)` | 含截距的隨機預測變數模型，所有變數聯合常態，1 ≤ k ≤ n−2，母體 R² 在 [0, 1)，預設為 0 | [0, 1] |
| `.kolmogorovSmirnovOneSided(sampleSize:)` | 單一樣本 D⁺ 或 D⁻，1 ≤ n ≤ 100,000 | [0, 1] |
| `.kolmogorovSmirnovTwoSided(sampleSize:)` | 單一樣本 max(D⁺, D⁻)，1 ≤ n ≤ 512 | [1/(2n), 1] |

### 學生化全距

組數型別為 `Int`。自由度可為非整數，指定 `.infinity` 時分母固定為 1。兩組時全距等於 √2 倍絕對 t 統計量。其餘情況先給定分母與最小值 z，再計算其他 k−1 個常態都落在 [z,z+w] 內或至少一個超過上界的機率。密度由兩端次序統計量的聯合密度積分。上尾夠遠時，若兩兩交集的相對上界 k(k−1) exp(−w²/12)/2 < exp(−40)/2，直接使用所有有序對的超越機率總和。動差存在條件與 t 相同。超過 64 組時，抽樣以均勻次序統計量的最小值和條件最大值產生全距。詳見 [SciPy 的學生化全距定義](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.studentized_range.html)。

### 多對一比較

`.dunnett(controlSize:treatmentSizes:degreesOfFreedom:twoSided:)` 由各組樣本數算出 λᵢ = √(nᵢ/(nᵢ+n₀))，可處理不等組樣本數。各組樣本數相同時可用 `.dunnett(comparisons:degreesOfFreedom:twoSided:)`，相關係數為 1/2。`.studentizedMaximumModulus(comparisons:degreesOfFreedom:)` 是 λ 全為 0 的雙尾情形。參數化與例子見[方法卡](cards/dunnett-maximum.md)。

給定共用常態 Z₀ 與分母 S 後，各統計量獨立。下尾是條件機率的乘積，上尾由各項超越機率的補數乘積計算，密度為逐項密度乘上其餘各項的機率。先對 Z₀ 積分，再對 log S 積分。y > 0 且 (1−ρ)/(1+ρ)·y²/2 > 40 + log k 時，兩兩同時超越的機率可忽略，直接相加各項，ρ 為最大的 |λᵢλⱼ|。只有一個比較時沿用 t 或常態。動差存在條件與 t 相同。自由度為正無窮且單尾觀測值小於 −10⁶ 時回報數值錯誤。

### 樣本相關係數

Pearson 相關係數使用 [Fisher 密度積分](https://mathworld.wolfram.com/CorrelationCoefficientBivariateNormalDistribution.html)。先把雙曲餘弦積分轉成有限角度區間，再於 atanh(r) − atanh(ρ) 尺度求尾機率與偏差動差。ρ = 0 時 (1+r)/2 是兩個形狀皆為 (n−2)/2 的貝他分配。ρ = ±1 會退化，故排除。

複相關係數平方適用於隨機抽取預測變數的母體模型。k 不含截距，令 a = k/2、b = (n−k−1)/2。母體 R² 為 p 時，給定形狀 a+b、成功率 1−p 的負二項計數 J，樣本 R² 服從 Beta(a+J,b)。同一固定設計矩陣下的迴歸檢定另用非中央 F。兩種樣本相關係數皆以常態投影和獨立卡方殘差抽樣。參閱 [AS 260 的模型定義](https://ir.lib.nycu.edu.tw/server/api/core/bitstreams/f8352e4b-c6d2-4cc1-96dd-c1868d5177c5/content)。

### KS

虛無分配須為連續且事前完全指定。兩種統計量皆未乘 √n。單側上尾採 [Smirnov 有限和](https://arxiv.org/abs/1802.06966)，密度逐項微分，動差以不完全貝他函數積分。雙側將次序統計量視為[給定總數的卜瓦松過程](https://arxiv.org/abs/1503.04363)，依序計算符合邊界條件與首次跨界的質量，密度由左右兩段碰觸邊界的機率取得。x ≥ 1/2 時超越事件互斥，上尾等於單側上尾的兩倍。在內部分段點採右方密度。動差逐段積分存活函數，抽樣直接排序均勻樣本。雙側實作保留非負機率，樣本數限制兼顧卜瓦松機率的可表示範圍與遞迴成本，超限回報錯誤。

## 適合度檢定的極限分配

以下四項皆為 `TestStatisticDistribution` 中無須參數的列舉值，支撐集為 [0, ∞)。適用於連續、事前完全指定的虛無分配。若從同一批資料估計母體參數，臨界值可能改變。這些分配不含有限樣本修正。

| 列舉值 | 統計量的極限表示 | 平均數 | 變異數 |
| --- | --- | --- | --- |
| `.cramerVonMisesLimit` | W²，布朗橋的平方積分 | 1/6 | 1/45 |
| `.andersonDarlingLimit` | A²，布朗橋的平方積分，權重為 1/[t(1−t)] | 1 | 2π²/3−6 |
| `.kuiperLimit` | √n (D⁺ + D⁻)，布朗橋全距 | √(π/2) | π²/6−π/2 |
| `.watsonU2Limit` | U²，布朗橋扣除其平均值後的平方積分 | 1/12 | 1/360 |

W² 與 A² 是獨立一自由度卡方的加權和，權重依序是 1/(πj)² 與 1/[j(j+1)]，j 從 1 起算。小 x 展開拉普拉斯轉換中的雙曲函數，逐項反演後對正半軸積分。大 x 使用負實軸的分支點，各為權重倒數的一半，在奇數至下一個偶數分支點之間以 sin² θ 代換消去端點奇異性，交錯加總存活函數或密度。W² 在 1/8、A² 在 1 切換。Kuiper 與 Watson U² 採 Jacobi θ 的兩種尺度及其導數，分別於 1.2 與 0.08 切換。四者均以分位數反函數抽樣。參閱 [Anderson 與 Darling 的極限理論](https://doi.org/10.1214/aoms/1177729437)及[均勻性檢定的分配公式](https://ami.nstu.ru/~headrd/seminar/publik_html/Awt_2_2016_eng.pdf)。

## 數值界限與核對

- 不完全貝他、不完全伽瑪及對數伽瑪的形狀參數須為正。沿用套件的連分數或級數，常態尾使用互補誤差函數與漸近展開。混合分配以相鄰項比值或剩餘權重估計誤差，兩尾均達相對門檻 exp(−38) 才停止。每一層上限 100,000 項，雙非中央分配每次求值最多 2,000,000 個貝他核。速率或負二項眾數已達上限時提前回報。抽樣不依賴這些展開。
- 正值積分先扣除峰值的對數，再用 7/15 點 Gauss–Kronrod 公式估計誤差。每次積分最多 8,192 個子區間，遞迴深度最多 30，無窮區間向每一側至多倍增 96 段。布朗橋級數至多 64 項。分位數先在變換尺度上擴張區間至多 16 次，再用割線法和二分法至多 256 次。
- 多對一比較採梯形法。先爬升找到峰值並決定步幅，兩端衰減的解析函數在步幅減半後，相對誤差約為原本的平方。前後兩次的相對差小於 10⁻¹¹ 才停止，至多減半 20 次。峰值的對數很大時，門檻隨捨入誤差放寬。這是誤差估計，不是可證明的誤差界。
- 超出可表示範圍或無法在上限內收斂時，回報 `ProbabilityError.numerical` 或 `.didNotConverge`。非常大的自由度、非中央參數與極端觀測同時出現時，積分節點或對數可能失去解析度。有限支撐集上非常靠近端點的分位數受相鄰 `Double` 間距限制。
- 一般建置和測試只需要 Swift。測試資料另以 SciPy、R、mpmath 與已知特例核對。三組學生化全距以殘差平面的極座標積分驗證，雙側 KS 密度使用 [Durbin 矩陣公式](https://www.jstatsoft.org/article/view/v008i18)的高精度微分，布朗橋二次型另以 de Hoog 法反演伽瑪乘積。
