import Foundation

/// 由獨立和、差、隨機群聚或隨機卜瓦松率得到的計數分配。
public enum CompoundCountDistribution: IntegerLaw, Equatable {
    /// 兩個獨立卜瓦松計數之差。
    case skellam(positiveRate: Double, negativeRate: Double)
    /// 單次事件數加上每群固定 clusterSize 個事件的群聚總數。
    case hermite(singleRate: Double, clusterRate: Double, clusterSize: Int = 2)
    /// 卜瓦松計數與獨立負二項失敗數之和。
    case delaporte(poissonRate: Double, successes: Double, probability: Double)
    /// 群數服從卜瓦松，每群大小是從 1 開始的幾何變數。
    case polyaAeppli(rate: Double, probability: Double)
    /// 群數與每群大小分別服從卜瓦松。
    case neymanTypeA(rate: Double, clusterMean: Double)
    /// 以 Lindley 分配混合卜瓦松率。
    case poissonLindley(rate: Double)
    /// 以平均數 μ、形狀 λ 的逆高斯分配混合卜瓦松率。
    case poissonInverseGaussian(mean: Double, shape: Double)
    /// 任意非負整數損失額的獨立和，事件次數服從卜瓦松。
    case compoundPoisson(rate: Double, severity: DiscreteMassTable)

    private func bounds() throws -> (Int?, Int?) {
        func checkRate(_ rate: Double) throws {
            guard rate >= 0, rate.isFinite else { throw ProbabilityError.invalidParameter("卜瓦松率") }
        }
        let zero: Bool
        switch self {
        case .skellam(let a, let b):
            try checkRate(a)
            try checkRate(b)
            return (b == 0 ? 0 : nil, a == 0 ? 0 : nil)
        case .hermite(let a, let b, let m):
            try checkRate(a)
            try checkRate(b)
            guard (2...DiscreteMath.limit).contains(m) else { throw ProbabilityError.invalidParameter("群大小") }
            zero = a == 0 && b == 0
        case .delaporte(let a, let r, let p):
            try checkRate(a)
            _ = try CountDistribution.negativeBinomial(successes: r, probability: p).bounds()
            zero = a == 0 && p == 1
        case .polyaAeppli(let a, let p):
            try checkRate(a)
            guard p > 0, p <= 1 else { throw ProbabilityError.invalidParameter("幾何成功率") }
            zero = a == 0
        case .neymanTypeA(let a, let b):
            try checkRate(a)
            try checkRate(b)
            zero = a == 0 || b == 0
        case .poissonLindley(let rate):
            try ProbabilityMath.positive(rate)
            zero = false
        case .poissonInverseGaussian(let m, let s):
            try ProbabilityMath.positive(m, s)
            zero = false
        case .compoundPoisson(let rate, let severity):
            try checkRate(rate)
            guard let first = severity.support.first, first >= 0,
                  let last = severity.support.last, last <= DiscreteMath.maxTerms else {
                throw ProbabilityError.invalidParameter("非負整數損失額或製表上限")
            }
            zero = rate == 0 || last == 0
        }
        return (0, zero ? 0 : nil)
    }

    public func logProbability(of k: Int) throws -> Double {
        let (low, high) = try bounds()
        if k < (low ?? Int.min) || k > (high ?? Int.max) { return -.infinity }
        if low == high && low != nil { return 0 }
        try DiscreteMath.checkIndex(k)
        return try DiscreteMath.checkedLog(logEvent(at: k, event: .point))
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        let (low, high) = try bounds()
        if let low, k < low { return .below }
        if let high, k >= high { return .above }
        try DiscreteMath.checkIndex(k)
        switch self {
        case .poissonLindley(let r):
            let n = Double(k + 1)
            if n * r < 1e-140 { return try .fromLog(log(n * (n + 3) / 2) + 2 * log(r)) }
            let u = r / (1 + r) / (1 + r)
            let residual = r < 0.01 ? r * r * (2 + r) / (1 + r) / (1 + r) - ProbabilityMath.logRemainder(r)
                : log1p(r) - u
            return try .fromLog(-n * residual - ProbabilityMath.logRemainder(n * u), upper: true)
        case .skellam(let a, let b) where k < 0:
            return try Self.skellam(positiveRate: b, negativeRate: a).tails(at: -k - 1).reversed
        default:
            let upperFirst: Bool
            switch self {
            case .compoundPoisson, .poissonInverseGaussian: upperFirst = false
            default: upperFirst = true
            }
            return try DiscreteMath.directTails(upperFirst: upperFirst) {
                try logEvent(at: k, event: $0 ? .upper : .lower)
            }
        }
    }

    private func logEvent(at k: Int, event: CompoundEvent) throws -> Double {
        switch self {
        case .skellam(let a, let b):
            if k < 0 { return try Self.skellam(positiveRate: b, negativeRate: a).logProbability(of: -k) }
            return try CompoundSeries.mixture(rate: b, event: event) { i in
                try event.logValue(.poisson(rate: a), at: k + i)
            }
        case .hermite(let a, let b, let m):
            if a == 0 {
                if event == .point && k % m != 0 { return -.infinity }
                return try event.logValue(.poisson(rate: b), at: k / m)
            }
            return try CompoundSeries.mixture(rate: b, end: k / m, event: event) { i in
                try event.logValue(.poisson(rate: a), at: k - i * m)
            }
        case .delaporte(let a, let r, let p):
            if p == 1 { return try event.logValue(.poisson(rate: a), at: k) }
            return try CompoundSeries.mixture(rate: a, end: k, event: event) { i in
                try event.logValue(.negativeBinomial(successes: r, probability: p), at: k - i)
            }
        case .polyaAeppli(let a, let p):
            if p == 1 { return try event.logValue(.poisson(rate: a), at: k) }
            return try CompoundSeries.mixture(rate: a, end: k, event: event) { i in
                let d: CountDistribution = i == 0 ? .poisson(rate: 0) : .negativeBinomial(successes: Double(i), probability: p)
                return try event.logValue(d, at: k - i)
            }
        case .neymanTypeA(let a, let b):
            return try CompoundSeries.mixture(rate: a, event: event) { i in
                try event.logValue(.poisson(rate: Double(i) * b), at: k)
            }
        case .poissonLindley(let r):
            return -2 * ProbabilityMath.softplus(-log(r)) + log1p(Double(k + 1) / (1 + r)) - Double(k) * log1p(r)
        case .poissonInverseGaussian(let m, let s):
            return try CompoundSeries.inverseGaussian(mean: m, shape: s, k: k, event: event)
        case .compoundPoisson(let r, let d):
            return try CompoundSeries.panjer(rate: r, severity: d, k: k, event: event)
        }
    }

    public func moments() throws -> DistributionMoments {
        _ = try bounds()
        switch self {
        case .skellam(let a, let b): return try .init(a - b, a + b)
        case .hermite(let a, let b, let m):
            let x = Double(m)
            return try .init(a + b * x, a + b * x * x)
        case .delaporte(let a, let r, let p):
            let mean = r * (1 - p) / p
            return try .init(a + mean, a + mean / p)
        case .polyaAeppli(let a, let p): return try .init(a / p, a / p * (2 - p) / p)
        case .neymanTypeA(let a, let b): return try .init(a * b, a * b * (1 + b))
        case .poissonLindley(let r):
            let weight = 1 / (1 + r), mean = (1 + weight) / r
            return try .init(mean, mean * (1 + 1 / r) + weight * weight / r)
        case .poissonInverseGaussian(let m, let s):
            let extra = exp(3 * log(m) - log(s))
            return try .init(m, m + extra)
        case .compoundPoisson(let r, let d):
            let stats = try d.moments()
            guard let mean = stats.mean, let variance = stats.variance else {
                throw ProbabilityError.numerical("單次損失額動差")
            }
            return try .init(r * mean, r * (mean * mean + variance))
        }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let (low, high) = try bounds()
        return try DiscreteMath.quantile(p, upper: upperTail, low: low, high: high, tails: tails)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        let (low, high) = try bounds()
        if low == 0 && high == 0 { return 0 }
        func add(_ x: Int, _ y: Int, times: Int = 1) throws -> Int {
            guard x <= DiscreteMath.limit, y <= (DiscreteMath.limit - x) / times else {
                throw ProbabilityError.numerical("複合計數超過整數範圍")
            }
            return x + y * times
        }
        switch self {
        case .skellam(let a, let b): return try rng.poisson(rate: a) - rng.poisson(rate: b)
        case .hermite(let a, let b, let m): return try add(rng.poisson(rate: a), rng.poisson(rate: b), times: m)
        case .delaporte(let a, let r, let p):
            let d = CountDistribution.negativeBinomial(successes: r, probability: p)
            return try add(rng.poisson(rate: a), d.sample(using: &rng))
        case .polyaAeppli(let a, let p):
            let n = try rng.poisson(rate: a)
            if n == 0 { return 0 }
            let d = CountDistribution.negativeBinomial(successes: Double(n), probability: p)
            return try add(n, d.sample(using: &rng))
        case .neymanTypeA(let a, let b):
            let n = try rng.poisson(rate: a)
            return try rng.poisson(rate: Double(n) * b)
        case .poissonLindley(let r):
            let shape = rng.uniform() < 1 / (1 + r) ? 2.0 : 1.0
            let rate = try rng.gamma(shape: shape, rate: r)
            return try rng.poisson(rate: rate)
        case .poissonInverseGaussian(let m, let s):
            // Michael–Schucany–Haas 變換。根與其倒數用對數表示，避免兩個近似值相減。
            let z = rng.standardNormal()
            let logT = log(m) - log(s) + 2 * log(abs(z)) - log(2.0)
            let logRoot = logT > 700 ? logT + log(2.0) : 2 * asinh(exp((logT - log(2.0)) / 2))
            let shift = rng.uniform() < 1 / (1 + exp(-logRoot)) ? -logRoot : logRoot
            return try rng.poisson(rate: exp(log(m) + shift))
        case .compoundPoisson(let r, let d):
            // 按單次金額分組，各組件數是獨立卜瓦松，可略過金額為零的組。
            var total = 0
            for x in d.support where x > 0 {
                let n = try rng.poisson(rate: exp(log(r) + d.logProbability(of: x)))
                total = try add(total, n, times: x)
            }
            return total
        }
    }
}
