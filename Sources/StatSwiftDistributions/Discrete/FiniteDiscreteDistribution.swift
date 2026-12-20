import Foundation

/// 解析計算的有限整數分配。需預先製表的分配可用 DiscreteMassTable。
public enum FiniteDiscreteDistribution: IntegerLaw, Equatable {
    case pointMass(value: Int)
    case bernoulli(probability: Double)
    case uniform(lower: Int, upper: Int)
    /// 從母體不放回抽樣，取得 target 個標記前抽到的未標記數。
    case negativeHypergeometric(population: Int, marked: Int, target: Int)
    /// 先抽一次貝他成功率，所有二項試驗共用該成功率。
    case betaBinomial(trials: Int, alpha: Double, beta: Double)

    private func bounds() throws -> (Int, Int) {
        switch self {
        case .pointMass(let x): return (x, x)
        case .bernoulli(let p):
            guard (0...1).contains(p) else { throw ProbabilityError.invalidParameter("伯努利成功率") }
            return (p == 1 ? 1 : 0, p == 0 ? 0 : 1)
        case .uniform(let l, let h):
            guard l <= h else { throw ProbabilityError.invalidParameter("離散均勻上下界") }
            return (l, h)
        case .negativeHypergeometric(let n, let m, let r):
            guard (1...DiscreteMath.limit).contains(n), (0...n).contains(m), (0...m).contains(r) else {
                throw ProbabilityError.invalidParameter("負超幾何母體、標記數或目標數")
            }
            return (0, r == 0 ? 0 : n - m)
        case .betaBinomial(let n, let a, let b):
            try ProbabilityMath.positive(a, b, a + b)
            guard (0...DiscreteMath.limit).contains(n) else {
                throw ProbabilityError.invalidParameter("貝他－二項試驗數")
            }
            return (0, n)
        }
    }

    public func logProbability(of k: Int) throws -> Double {
        let (l, h) = try bounds()
        if k < l || k > h { return -.infinity }
        if l == h { return 0 }
        switch self {
        case .pointMass: return 0
        case .bernoulli(let p): return k == 0 ? log1p(-p) : log(p)
        case .uniform: return -log(Double(UInt(bitPattern: h &- l)) + 1)
        case .negativeHypergeometric(let n, let m, let r):
            let d = CountDistribution.hypergeometric(population: n, marked: m, draws: k + r)
            return try d.logProbability(of: r) - log1p(Double(k) / Double(r))
        case .betaBinomial(let n, let a, let b):
            return try DiscreteMath.betaBinomialLog(k, n, a, b)
        }
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        let (l, h) = try bounds()
        if k < l { return .below }
        if k >= h { return .above }
        switch self {
        case .pointMass: return .above
        case .bernoulli(let p): return try .fromLog(log(p), upper: true)
        case .uniform:
            let left = Double(UInt(bitPattern: k &- l)) + 1, right = Double(UInt(bitPattern: h &- k))
            return try .fromLog(log(min(left, right) / (left + right)), upper: right < left)
        case .negativeHypergeometric(let n, let m, let r):
            // 前 k+r 次抽樣至少取得 r 個標記，等價於等待期間至多出現 k 個未標記。
            let d = CountDistribution.hypergeometric(population: n, marked: m, draws: k + r)
            return try d.tails(at: r - 1).reversed
        case .betaBinomial(let n, let a, let b):
            return try DiscreteMath.betaBinomialTails(k, n, a, b)
        }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let (l, h) = try bounds()
        guard (0...1).contains(p) else { throw ProbabilityError.invalidParameter("分位機率") }
        if l == h || p == (upperTail ? 1 : 0) { return l }
        if p == (upperTail ? 0 : 1) { return h }
        if case .bernoulli(let chance) = self {
            return (upperTail ? chance <= p : p <= 1 - chance) ? 0 : 1
        }
        if case .uniform = self {
            // 直接取 p × 格數的整數部，避免完整 Int 範圍中的相鄰點轉成相同的 Double。
            let width = UInt64(bitPattern: Int64(h &- l))
            if width < 1 << 53 {
                let size = Double(width + 1), jump = (p * size).rounded()
                if jump >= 1 && p == jump / size {
                    let rank = upperTail ? size - 1 - jump : jump - 1
                    return l + Int(rank)
                }
            }
            let significand = p.significandBitPattern | (1 << 52)
            let product = width == .max
                ? (high: significand, low: UInt64(0))
                : (width + 1).multipliedFullWidth(by: significand)
            let shift = 52 - p.exponent
            let integer = product.high << (64 - shift) | product.low >> shift
            let exact = integer << shift == product.low && integer >> (64 - shift) == product.high
            let rank = upperTail ? width - integer : integer - (exact ? 1 : 0)
            return l &+ Int(truncatingIfNeeded: rank)
        }
        return try DiscreteMath.quantile(p, upper: upperTail, low: l, high: h, tails: tails)
    }

    public func moments() throws -> DistributionMoments {
        let (l, h) = try bounds()
        if l == h { return try .init(Double(l), 0) }
        switch self {
        case .pointMass: return try .init(Double(l), 0)
        case .bernoulli(let p): return try .init(p, p * (1 - p))
        case .uniform:
            let span = Double(UInt(bitPattern: h &- l))
            let sum = l < 0 && h >= 0 ? Double(l + h) : Double(l) + Double(h)
            return try .init(sum / 2, span * (span + 2) / 12)
        case .negativeHypergeometric(let n, let m, let r):
            let mean = Double(n - m) * Double(r) / Double(m + 1)
            let variance = mean * (Double(m - r + 1) / Double(m + 1)) * Double(n + 1) / Double(m + 2)
            return try .init(mean, variance)
        case .betaBinomial(let n, let a, let b):
            let s = a + b, mean = Double(n) * (a / s)
            return try .init(mean, mean * (b / s) * ((s + Double(n)) / (s + 1)))
        }
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        let (l, h) = try bounds()
        if l == h { return l }
        switch self {
        case .pointMass: return l
        case .bernoulli(let p): return try rng.bernoulli(probability: p) ? 1 : 0
        case .uniform:
            let size = UInt64(bitPattern: Int64(h &- l)) &+ 1
            if size == 0 { return Int(truncatingIfNeeded: rng.next()) }
            let threshold = (0 &- size) % size
            for _ in 0..<100_000 {
                let word = rng.next()
                if word >= threshold { return l &+ Int(truncatingIfNeeded: word % size) }
            }
            throw ProbabilityError.didNotConverge("離散均勻抽樣")
        case .negativeHypergeometric: return try quantile(rng.uniform())
        case .betaBinomial(let n, let a, let b):
            let p = try rng.beta(alpha: a, beta: b)
            return try CountDistribution.binomial(trials: n, probability: p).sample(using: &rng)
        }
    }
}
