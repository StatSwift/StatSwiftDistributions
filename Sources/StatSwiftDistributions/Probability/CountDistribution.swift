import Foundation

/// 非負整數分配。負二項使用達成目標成功次數前的失敗數，超幾何使用母體標記數。
public enum CountDistribution: Sendable, Equatable {
    case binomial(trials: Int, probability: Double)
    case poisson(rate: Double)
    case negativeBinomial(successes: Double, probability: Double)
    case hypergeometric(population: Int, marked: Int, draws: Int)

    /// 保留相鄰整數在 Double 內的可區分性。上界為 nil 表示沒有有限上界。
    static let largestCount = 9_007_199_254_740_990
    func bounds() throws -> (Int,Int?) {
        switch self {
        case .binomial(let n,let p):
            guard (0...Self.largestCount).contains(n), (0...1).contains(p) else {
                throw ProbabilityError.invalidParameter("二項試驗數或成功率")
            }
            return (p == 1 ? n : 0, p == 0 ? 0 : n)
        case .poisson(let rate):
            guard rate >= 0, rate.isFinite else { throw ProbabilityError.invalidParameter("卜瓦松平均數") }
            return (0, rate == 0 ? 0 : nil)
        case .negativeBinomial(let r,let p):
            guard r.isFinite, r > 0, p > 0, p <= 1 else {
                throw ProbabilityError.invalidParameter("負二項形狀或成功率")
            }
            return (0,p == 1 ? 0 : nil)
        case .hypergeometric(let n,let k,let m):
            guard (1...Self.largestCount).contains(n), (0...n).contains(k), (0...n).contains(m) else {
                throw ProbabilityError.invalidParameter("母體、標記數或抽取數")
            }
            return (max(0,m - (n - k)), min(m, k))
        }
    }

    public func probability(of k: Int) throws -> Double {
        exp(try logProbability(of: k))
    }

    public func logProbability(of k: Int) throws -> Double {
        let (l,h) = try bounds()
        if k < l || k > (h ?? Int.max) { return -.infinity }
        if l == h { return 0 }
        guard k <= Self.largestCount else { throw ProbabilityError.invalidObservation("無法區分相鄰整數") }
        let lp: Double
        switch self {
        case .binomial(let n,let p):
            lp = Self.binomialMass(k, n, logP: log(p), logQ: log1p(-p))
        case .poisson(let rate):
            if k == 0 { return -rate }
            let j = Double(k)
            lp = ProbabilityMath.gammaFront(j, z: rate, logZ: log(rate)) - log(j)
        case .negativeBinomial(let r,let p):
            if k == 0 { return r * log(p) }
            // Γ(r+k)/(Γ(r)Γ(k+1))。r 為整數時是 C(r+k−1,k)。
            let j = Double(k)
            lp = ProbabilityMath.betaFront(r, j, logX: log(p), logY: log1p(-p)) - log(j)
        case .hypergeometric(let n,let marked,let draws):
            // 給定兩組獨立二項計數的總和後，條件分配為超幾何。
            // 選共同抽中率 draws/n，避免大母體中心位置三個巨大對數組合數相減。
            let a = Double(draws), b = Double(n - draws)
            let logP = -log1p(b / a), logQ = -log1p(a / b)
            lp = Self.binomialMass(k, marked, logP: logP, logQ: logQ)
               + Self.binomialMass(draws - k, n - marked, logP: logP, logQ: logQ)
               - Self.binomialMass(draws, n, logP: logP, logQ: logQ)
        }
        guard lp <= 1e-10 else { throw ProbabilityError.numerical("計數對數機率") }
        return min(0, lp)
    }

    static func binomialMass(_ k: Int, _ n: Int, logP: Double, logQ: Double) -> Double {
        if k == 0 { return Double(n) * logQ }
        if k == n { return Double(n) * logP }
        let a = Double(k), b = Double(n - k)
        return ProbabilityMath.betaFront(a, b, logX: logP, logY: logQ) + log(Double(n)) - log(a) - log(b)
    }

    public func moments() throws -> DistributionMoments {
        _ = try bounds()
        switch self {
        case .binomial(let n,let p):
            let mean = Double(n) * p
            return try .init(mean, mean * (1 - p))
        case .poisson(let rate): return try .init(rate,rate)
        case .negativeBinomial(let r,let p):
            let mean = r * (1 - p) / p
            return try .init(mean, mean / p)
        case .hypergeometric(let n,let k,let m):
            let mean = Double(m) * (Double(k) / Double(n))
            let variance = n == 1 ? 0 : mean * (Double(n - k) / Double(n)) * (Double(n - m) / Double(n - 1))
            return try .init(mean,variance)
        }
    }
}
