# 正值與壽命分配

`PositiveDistribution` 提供 30 種正值分配，`LifetimeDistribution` 提供 13 種壽命、可靠度與超額損失分配。兩者都遵循 `ContinuousLaw`，可直接用對數密度計算概似，或由單一分配物件求雙尾、分位數、動差與固定種子樣本。

```swift
import StatSwiftDistributions

let lifetime = LifetimeDistribution.gompertzMakeham(rate: 0.003, growth: 0.09, constant: 0.001)
let survival = try lifetime.tails(at: 20).upper
let rare = try lifetime.quantile(1e-50, upperTail: true)
let logTail = try lifetime.tails(at: rare).logUpper

let amplitude = PositiveDistribution.rice(noncentrality: 2.6, scale: 1.3)
var rng = SimulationRNG(seed: 4815)
let sample = try amplitude.sample(count: 1_000, using: &rng)
let logLikelihood = try amplitude.logLikelihood(sample)

let ksTail = try PositiveDistribution.kolmogorov.tails(at: 1.36).upper
print(survival, logTail, logLikelihood, ksTail)
```

## 參數與邊界

- 除了表中另行標明的範圍，參數都須為有限正數。所有 `scale`、`spread`、`sd` 預設為 1。`powerLogNormal` 的 `logMean` 和 `logSD` 預設為 0 和 1。`doubleParetoLogNormal` 須明列兩者。建構列舉值後，計算時才檢查參數。
- 支撐集為 [0, ∞)。廣義 Pareto 在 ξ < 0 時為 [0, −s/ξ]。區間外密度為零，有限端點密度取內側極限。分位機率 0、1 回傳相應端點。觀測值不可為 NaN。上尾指 P(X > x)，下尾指 P(X ≤ x)。
- `tails(at:)` 同時提供一般與對數機率。若要 P(X > x) = 10⁻⁹⁰ 的解，直接用 `quantile(1e-90, upperTail: true)`。缺少解析反函數時，以較小一尾的對數機率為比較值，先擴大搜尋範圍，再二分至相鄰的可表示正數。
- 表中 F、S、h、H 依序為累積分配函數、生存函數、危險率與累積危險率，S = 1−F = exp(−H)。Φ 為標準常態累積分配函數。Z、C 分別為標準常態、標準柯西變數。G(a) 為形狀 a、率 1 的伽瑪變數。B′(a,b) = G(a)/G(b)。各表示式中的不同亂數相互獨立。
- Mₖ = E[Xᵏ]。表中「k < 上限」表示只有嚴格低於上限的正階動差存在。`moments()` 的 `mean` 為 M₁，`variance` 為 M₂−M₁²，各自在沒有有限值時回傳 `nil`。

## PositiveDistribution

### 極限分配、距離與振幅

| 分配與建構參數 | 定義或等價表示 | 正階動差 | 求值與抽樣方法 |
|---|---|---|---|
| 柯爾莫哥洛夫極限分配<br>`.kolmogorov` | 雙尾 KS 統計量 √n Dₙ 的極限 | μ = √(π/2) log 2，M₂ = π²/12 | 兩種級數，反函數抽樣 |
| 瑞利分配（Rayleigh）<br>`.rayleigh(scale: s)` | s √(2G(1)) | 所有正階均存在 | 伽瑪冪次，分位數有解析式 |
| χ 分配<br>`.chi(degreesOfFreedom: ν, scale: s)` | s √(2G(ν/2)) | 所有正階均存在 | 伽瑪冪次 |
| 馬克士威分配（Maxwell）<br>`.maxwell(scale: s)` | s √(2G(3/2)) | 所有正階均存在 | 伽瑪冪次 |
| 萊斯分配（Rice）<br>`.rice(noncentrality: d, scale: s)` | s √((Z₁+d)²+Z₂²)，d ≥ 0 | 所有正階均存在 | 卜瓦松混合，位移常態抽樣 |
| 非中央 χ 分配<br>`.noncentralChi(degreesOfFreedom: ν, noncentrality: d, scale: s)` | X²/s² 為自由度 ν、非中央參數 d² 的卡方，d ≥ 0 | 所有正階均存在 | 卜瓦松混合，依 ν 選常態或混合抽樣 |
| Nakagami 分配<br>`.nakagami(shape: m, spread: Ω)` | √(Ω G(m)/m)，m ≥ 1/2 | M₂ = Ω，所有正階均存在 | 伽瑪冪次 |
| Hoyt 分配<br>`.hoyt(shape: q, spread: Ω)` | √(Ω (Z₁²+q²Z₂²)/(1+q²))，0 ≤ q ≤ 1 | M₂ = Ω，所有正階均存在 | 極角積分，兩個常態抽樣 |

`kolmogorov` 適用於虛無假設已指定連續分配及其全部參數時的[雙尾 KS 漸近分配](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.kstwobign.html)。小於 0.85 時用 Jacobi 變換後的下尾級數，其他情形直接求交錯上尾級數。密度取逐項微分，兩式都先提出首項，讓機率下溢時仍可回報有限對數。有限樣本或以同一批資料估計分配參數時，臨界值可能不同。

`rice` 與 `noncentralChi` 的 d 是以標準差為單位的位移長度。若兩個軸的共同標準差是 s，實際位移長度是 δ，請傳入 `noncentrality: δ / s`。計算雙尾和密度時，先給定 J 服從率 d²/2 的卜瓦松分配，再對自由度 ν+2J 的中央卡方加權。大位移時分段重用伽瑪遞迴，動差採全變異數公式。抽樣在自由度至少為 1 時，將一個位移常態與其餘獨立卡方合併。

`hoyt` 的 q 為兩軸標準差中較小者除以較大者。q = 0 為半常態，q = 1 為瑞利。固定極角後，平方振幅是指數變數。依尾端調整極角的積分變數，可減少小軸比時的誤差。相關表示見 [Romero-Jerez 與 López-Martínez 的 Hoyt 變換](https://arxiv.org/abs/1403.0537)。

### 伽瑪冪次、半分配與摺疊分配

| 分配與建構參數 | 定義或等價表示 | 正階動差 | 求值與抽樣方法 |
|---|---|---|---|
| 廣義伽瑪分配<br>`.generalizedGamma(shape: a, power: p, scale: s)` | s G(a)^(1/p) | 所有正階均存在 | 伽瑪冪次 |
| 逆廣義伽瑪分配<br>`.inverseGeneralizedGamma(shape: a, power: p, scale: s)` | s G(a)^(−1/p) | k < ap | 伽瑪負冪 |
| 逆卡方分配<br>`.inverseChiSquare(degreesOfFreedom: ν, scale: s)` | s/(2G(ν/2))，尺度未乘自由度 | k < ν/2 | 伽瑪負冪 |
| Lévy 分配<br>`.levy(scale: s)` | s/(2G(1/2)) | k < 1/2 | 伽瑪負冪 |
| 半常態分配<br>`.halfNormal(scale: s)` | s abs(Z) | 所有正階均存在 | 伽瑪冪次 |
| 半廣義常態分配<br>`.halfGeneralizedNormal(shape: a, scale: s)` | s G(1/a)^(1/a)，a = 2 時半常態尺度為 s/√2 | 所有正階均存在 | 伽瑪冪次 |
| 半 Student t 分配<br>`.halfStudentT(degreesOfFreedom: ν, scale: s)` | s √(ν B′(1/2,ν/2)) | k < ν | 貝他勝算，伽瑪比值抽樣 |
| 半柯西分配<br>`.halfCauchy(scale: s)` | s abs(C) | k < 1 | 反正切雙尾，柯西取絕對值 |
| 半邏輯斯分配<br>`.halfLogistic(scale: s)` | F(x) = tanh(x/(2s)) | μ = 2s log 2，M₂ = π²s²/3 | 反函數抽樣 |
| 摺疊常態分配<br>`.foldedNormal(mean: m, sd: σ)` | abs(m+σZ)，m 為任意有限實數 | M₂ = m²+σ²，所有正階均存在 | 常態區間機率，常態取絕對值 |
| 摺疊柯西分配<br>`.foldedCauchy(location: m, scale: s)` | abs(m+sC)，m 為任意有限實數 | k < 1 | 反正切雙尾，柯西取絕對值 |

若 X = s G(a)ᵗ，Mₖ = sᵏ Γ(a+kt)/Γ(a)。計算密度時加上變數變換的導數因子，t < 0 時交換上下尾。抽樣在對數尺度取冪，避免中間的伽瑪亂數先下溢。集中分配的變異數以對數伽瑪的二階差分求得。

`inverseChiSquare` 若要套用尺度參數 τ²、自由度 ν 的縮放逆卡方，請傳入 `scale: degreesOfFreedom * tauSquared`。摺疊常態在原點附近以對稱區間的積分級數取代兩個近似機率相減。摺疊柯西使用反正切的差角公式。`halfGeneralizedNormal` 與[半廣義常態](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.halfgennorm.html)相同，形狀 2 的尺度須換算後才能和半常態直接比較。

### 貝他勝算、雙 Pareto 與對數常態冪次

| 分配與建構參數 | 定義或等價表示 | 正階動差 | 求值與抽樣方法 |
|---|---|---|---|
| 第二類貝他分配（Beta prime）<br>`.betaPrime(alpha: a, beta: b, scale: s)` | s B′(a,b) | k < b | 貝他勝算，伽瑪比值抽樣 |
| 廣義第二類貝他分配（GB2）<br>`.generalizedBetaPrime(alpha: a, beta: b, power: p, scale: s)` | s B′(a,b)^(1/p) | k < bp | 貝他勝算，伽瑪比值抽樣 |
| 對數邏輯斯分配<br>`.logLogistic(shape: a, scale: s)` | s B′(1,1)^(1/a) | k < a | 貝他勝算，解析分位數 |
| Burr 第十二型分配<br>`.burrXII(shape: a, tail: b, scale: s)` | S(x) = (1+(x/s)^a)^(−b) | k < ab | 貝他勝算，解析分位數 |
| Dagum 分配<br>`.dagum(shape: a, power: b, scale: s)` | F(x) = (1+(x/s)^(−a))^(−b) | k < a | 貝他勝算，解析分位數 |
| 雙 Pareto 分配<br>`.doublePareto(upperShape: a, lowerShape: b, scale: s)` | s exp(D(a,b)) | k < a | 兩段冪次，選邊後抽指數 |
| 雙 Pareto 對數常態分配<br>`.doubleParetoLogNormal(logMean: m, logSD: σ, upperShape: a, lowerShape: b)` | exp(m+σZ+D(a,b))，m 為任意有限實數 | k < a | 單側指數與常態的摺積，獨立抽樣後相加 |
| 冪次對數常態分配<br>`.powerLogNormal(power: p, logMean: m, logSD: σ)` | S(x) = Φ((m−log x)/σ)^p，m 為任意有限實數 | 所有正階均存在，數值積分 | 反解常態尾，反函數抽樣 |

若 X = s B′(a,b)ᵗ，Mₖ = sᵏ B(a+kt,b−kt)/B(a,b)。計算時分開保留勝算兩邊的對數，避免極端尾機率因四捨五入而消失。半 Student t、Lomax、對數邏輯斯、Burr 第十二型與 Dagum 都使用同一組貝他勝算方法，抽樣由兩個伽瑪亂數的對數差取得。形狀差異很大、連分數的引數過於接近 1 時，改用對數勝算積分。[GB2 參數說明](https://cran.r-project.org/web/packages/GB2/GB2.pdf)

D(a,b) 以機率 b/(a+b) 取率 a 的正指數變數，其餘取率 b 的指數變數之負值。雙 Pareto 的 Mₖ = sᵏ ab/((a−k)(b+k))。若另加常態項，便將 sᵏ 換成 exp(km+k²σ²/2)。雙尾分成兩個單側摺積，直接用常態尾比值計算。參數可對照 [SciPy 雙 Pareto 對數常態](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.dpareto_lognorm.html)。

[冪次對數常態](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.powerlognorm.html)將生存函數取冪。整數 p 對應 p 個獨立對數常態的最小值。動差在標準化的對數尺度積分，p 很小時再按 √p 縮放。

### 逆高斯族

| 分配與建構參數 | 定義或等價表示 | 正階動差 | 求值與抽樣方法 |
|---|---|---|---|
| 逆高斯分配<br>`.inverseGaussian(mean: μ, shape: λ)` | f(x) = √(λ/(2πx³)) exp(−λ(x−μ)²/(2μ²x)) | 平均數 μ，變異數 μ³/λ | 常態尾比值，兩根擇一抽樣 |
| 逆高斯倒數分配<br>`.reciprocalInverseGaussian(mean: μ, shape: λ)` | 逆高斯 IG(μ,λ) 的倒數 | 平均數 1/μ+1/λ，變異數 1/(μλ)+2/λ² | 交換逆高斯雙尾，取倒數抽樣 |
| 廣義逆高斯分配<br>`.generalizedInverseGaussian(order: p, concentration: b, scale: s)` | y = x/s，f 正比於 y^(p−1) exp(−b(y+1/y)/2)，p 為任意有限實數 | 所有實數階均存在，數值積分 | 對數尺度分段積分，拒絕抽樣 |

逆高斯上尾的兩個常態項可能非常接近。先把標準常態上尾機率除以密度得到 Mills 比值，再由連分數同時計算兩個比值的除差。抽樣使用 [Michael、Schucany 與 Haas 的兩根變換](https://doi.org/10.1080/00031305.1976.10479147)，在對數尺度選根。`reciprocalInverseGaussian` 的兩個參數描述取倒數前的變數。

[廣義逆高斯](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.geninvgauss.html)若採密度正比於 x^(p−1) exp(−(χ/x+ψx)/2) 的記號，請設 b = √(χψ)、s = √(χ/ψ)。這裡 χ 與 ψ 皆須為正。在 u = log(x/s) 上，對數密度為 pu−b cosh(u) 加常數。以眾數為中心分別積分左右，極端尾從查詢點重新定錨。抽樣用常數與指數組成的分段包絡。動差用改變階數的積分比，分配高度集中時直接積分中心動差。

## LifetimeDistribution

### 超額損失、極值與疲勞壽命

| 分配與建構參數 | 定義或等價表示 | 正階動差 | 求值與抽樣方法 |
|---|---|---|---|
| Lomax 分配<br>`.lomax(shape: a, scale: s)` | S(x) = (1+x/s)^(−a) | k < a | 貝他勝算，解析分位數 |
| 廣義 Pareto 分配<br>`.generalizedPareto(shape: ξ, scale: s)` | S(x) = (1+ξx/s)^(−1/ξ)，ξ 為任意有限實數，ξ = 0 取指數極限 | ξ ≤ 0 全部存在，ξ > 0 時 k < 1/ξ | 反函數抽樣 |
| Fréchet 分配<br>`.frechet(shape: a, scale: s)` | F(x) = exp(−(x/s)^(−a)) | k < a | 伽瑪負冪，解析分位數 |
| Birnbaum–Saunders 疲勞壽命分配<br>`.birnbaumSaunders(shape: a, scale: s)` | s exp(2 asinh(aZ/2)) | 平均數 s(1+a²/2)，變異數 s²a²(1+5a²/4) | 常態變換與抽樣 |

廣義 Pareto 的平均數為 s/(1−ξ)，變異數為平均數平方除以 1−2ξ，各自在存在時適用。ξ 接近零時以 `log1p` 與 `expm1` 保留低階項。ξ < 0 且 x 接近右端時，直接計算到端點的距離。Birnbaum–Saunders 由常態與反雙曲正弦的單調變換求得。

### 危險率模型與等待時間

| 分配與建構參數 | 定義或等價表示 | 正階動差 | 求值與抽樣方法 |
|---|---|---|---|
| Gompertz 分配<br>`.gompertz(rate: r, growth: g)` | h(x) = r exp(gx)，g ≥ 0 | 所有正階均存在，生存函數積分 | 解析分位數，反函數抽樣 |
| Gompertz–Makeham 分配<br>`.gompertzMakeham(rate: r, growth: g, constant: c)` | h(x) = c+r exp(gx)，r、g、c 非負，r+c > 0 | 所有正階均存在，生存函數積分 | 獨立 Gompertz 與指數取最小值 |
| 線性失效率分配<br>`.linearFailureRate(rate: r, slope: b)` | h(x) = r+bx，r、b 非負，r+b > 0 | 所有正階均存在，生存函數積分 | 穩定的二次方程解，反函數抽樣 |
| 廣義指數分配<br>`.generalizedExponential(rate: r, increment: b, speed: c)` | h(x) = r+b(1−exp(−cx))，三者非負，r+bc > 0 | 所有正階均存在，生存函數積分 | 反函數抽樣 |
| 冪次 Weibull 分配<br>`.exponentiatedWeibull(shape: a, power: b, scale: s)` | F(x) = (1−exp(−(x/s)^a))^b | 所有正階均存在，指數變數積分 | 解析分位數，反函數抽樣 |
| Chen 分配<br>`.chen(shape: a, rate: r)` | H(x) = r(exp(x^a)−1) | 所有正階均存在，指數變數積分 | 解析分位數，反函數抽樣 |
| Lindley 分配<br>`.lindley(rate: r)` | S(x) = (1+rx/(1+r)) exp(−rx) | 所有正階均存在 | 兩個伽瑪成分混合 |
| 冪次 Lindley 分配<br>`.powerLindley(shape: a, rate: r)` | X^a 服從率 r 的 Lindley | 所有正階均存在 | 伽瑪混合取冪次 |
| 串聯指數分配<br>`.hypoexponential(rates: [r₁,…,rₙ])` | n ≥ 1 個獨立指數等待時間之和，率可重複 | 平均數 Σ 1/rᵢ，變異數 Σ 1/rᵢ² | 卜瓦松時鐘，逐階段抽樣相加 |

- [Gompertz–Makeham](https://openacttextdev.github.io/LifeCon/C-ModelingLifeTimes.html) 的 c 是固定危險率。g = 0 時退化為率 r+c 的指數分配。成長率為負時可能留下永不失效的機率，因此此介面限 g ≥ 0。線性失效率允許零截距或零斜率。[廣義指數](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.genexpon.html) 的危險率由 r 趨近 r+b，c = 0 時恆為 r。
- 上述非遞減危險率模型用 H(x) = 1 的解當時間單位。平均數積分 S，變異數在平均數兩側分別積分距離加權後的 F 和 S，減少相消。H = 56 後省略的機率質量為 exp(−56)。
- [Chen 分配](https://home.iitk.ac.in/~kundu/Chen_Revised.pdf) 在 0 < a < 1 時具有浴缸形危險率。Chen 和冪次 Weibull 都能由單一指數亂數反解。動差改在指數亂數的對數尺度積分。
- [冪次 Lindley](https://pmc.ncbi.nlm.nih.gov/articles/PMC7512286/) 的 Xᵃ 以機率 r/(1+r) 取 G(1)/r，其餘取 G(2)/r。令 t = k/a，則 Mₖ = Γ(1+t)(1+t/(1+r))/rᵗ。Lindley 為 a = 1。
- [串聯指數分配](https://pmc.ncbi.nlm.nih.gov/articles/PMC6800873/) 的等待時間由多階段串聯而成。同率時使用伽瑪分配。不同率時取最大率作為共同時鐘，在第 i 個階段以機率 rᵢ/max(r) 前進。按卜瓦松事件數加權求出各狀態機率，直接取吸收機率為下尾、未吸收機率之和為上尾，最後階段機率乘末階段率為密度。長時間可先求短時間矩陣，再反覆平方。

## 計算限制與測試

分配參數合法仍可能超出 `Double` 或數值演算法可處理的範圍。一般機率可能下溢為零，可查詢對數機率。分位數接近有限端點時可能捨入到端點。無法表示的正值樣本、分位數或過大動差會擲錯。既有伽瑪與貝他方法的收斂限制也適用於上述變換。

- 非中央 χ 混合從主要項向兩側各最多走 100,000 項。極大位移或極遠觀測可能超出索引精度或迭代上限。
- 數值積分用 [8 點 Gauss–Legendre 公式](https://dlmf.nist.gov/3.5)，每段比較整段與兩個半段的結果，最多細分 28 層或估算 50,000 段。廣義逆高斯拒絕抽樣最多試 10,000 次。
- 串聯指數在階段數超過 128 時用線性記憶體遞推。若預估 n(n+4x max(r)+32) 超過 50,000,000，查詢回報未收斂。同率的伽瑪捷徑、動差與直接抽樣不受這項限制。
- [數值與抽樣測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveReferenceTests.swift) 對 43 種分配逐一核對對數密度、雙尾、分位數、動差、概似及固定種子樣本。[邊界測試](../Tests/StatSwiftDistributionsTests/Positive/PositiveBoundaryTests.swift) 涵蓋無效參數、支撐集、動差門檻與極小機率。[精度測試](../Tests/StatSwiftDistributionsTests/Positive/PositivePrecisionTests.swift) 另檢查極端軸比、位移、速率、時間單位與等價參數。參考值取自 SciPy 1.17、mpmath 高精度運算、變數變換及獨立數值積分。建置、使用與測試都不需 Python 或 R。
