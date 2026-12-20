import Foundation

/// 支撐集可無界、相鄰質量比遞減的整數分配。建構時預先計算眾數、正規化常數與動差。
public struct LatticeDistribution: IntegerLaw, Equatable {
    private enum Kernel: Sendable, Equatable {
        case cmp(Double, Double)
        case hyper(Double, Double)
        case bessel(Double, Double)
        case normal(Double, Double)

        var low: Int? {
            if case .normal = self { return nil }
            return 0
        }

        /// log(w(k+1)/w(k))。
        func step(_ k: Int) -> Double {
            let x = Double(k)
            switch self {
            case .cmp(let rate, let nu):
                if nu == 1 { return ProbabilityMath.logRatio(rate, x + 1) }
                return log(rate) - nu * log(x + 1)
            case .hyper(let rate, let shape): return ProbabilityMath.logRatio(rate, x + shape)
            case .bessel(let order, let scale):
                return log(scale) * 2 - log(4.0) - log(x + 1) - log((x + 1) + order)
            case .normal(let m, let s): return -((x - m) + 0.5) / s / s
            }
        }

        /// 用 Γ 函數的偏差項求遠離眾數的對數權重，避免逐點加總到 k。
        func relativeLog(_ k: Int, mode: Int) -> Double {
            if k == mode { return 0 }
            let delta = Double(k - mode)
            if case .normal(let m, let s) = self {
                return -0.5 * delta * (delta + 2 * (Double(mode) - m)) / s / s
            }
            if abs(k - mode) < 32 {
                let terms = (min(k, mode)..<max(k, mode)).lazy.map { step($0) }
                return (k < mode ? -1 : 1) * compensatedSum(terms)
            }
            func remainder(_ shift: Double) -> Double {
                let x = Double(k) + shift, y = Double(mode) + shift
                return ProbabilityMath.gammaFront(x, z: y, logZ: log(y))
                    - ProbabilityMath.gammaFront(y, z: y, logZ: log(y))
            }
            let base = delta * step(mode)
            switch self {
            case .cmp(_, let nu): return base + nu * remainder(1)
            case .hyper(_, let shape): return base + remainder(shape)
            case .bessel(let order, _): return base + remainder(1) + remainder(1 + order)
            case .normal: return 0
            }
        }

        /// 自起點向外遞推相對質量。後續比值至多為 q，故二階餘項有等比級數上界。
        func outward(from start: Int, direction: Int) throws -> (z: Double, first: Double, second: Double) {
            var sum = CompensatedSum(), first = CompensatedSum(), second = CompensatedSum()
            var k = start, logTerm = CompensatedSum()
            for i in 1...DiscreteMath.maxTerms {
                if i & 4095 == 0 { try Task.checkCancellation() }
                if direction < 0 && k == low { break }
                let ratio = direction > 0 ? step(k) : -step(k - 1)
                if ratio == -.infinity { break }
                guard ratio.isFinite && ratio < 1e-7 else { throw ProbabilityError.numerical("整數眾數") }
                logTerm.add(ratio)
                let weight = exp(logTerm.value), j = Double(i)
                if weight == 0 { break }
                sum.add(weight)
                first.add(j * weight)
                second.add(j * j * weight)
                let gap = -expm1(ratio)
                if gap > 0 {
                    let radius = j + 2 / gap
                    if weight * radius * radius <= Double.ulpOfOne * gap * second.value { break }
                }
                if i == DiscreteMath.maxTerms { throw ProbabilityError.didNotConverge("相鄰質量比級數") }
                k += direction
            }
            return (sum.value, first.value, second.value)
        }
    }

    private let kernel: Kernel
    private let mode: Int
    private let logZ: Double
    private let summary: DistributionMoments

    private init(kernel: Kernel, center: Double) throws {
        guard let m = Int(exactly: center), abs(center) <= Double(DiscreteMath.limit) else {
            throw ProbabilityError.numerical("整數眾數")
        }
        self.kernel = kernel
        self.mode = m
        if case .cmp(let rate, let nu) = kernel, nu == 0 || rate == 0 {
            let p = 1 - rate
            logZ = -log1p(-rate)
            summary = try .init(rate / p, rate / p / p)
            return
        }
        let l = try kernel.outward(from: m, direction: -1), r = try kernel.outward(from: m, direction: 1)
        logZ = log1p(l.z + r.z)
        let z = 1 + (l.z + r.z), offset = (r.first - l.first) / z
        summary = try .init(Double(m) + offset, (l.second + r.second) / z - offset * offset)
    }

    /// Conway–Maxwell–Poisson。權重 λᵏ/(k!)ᵛ，v 為 0 時須 λ < 1。
    public static func conwayMaxwellPoisson(rate: Double, dispersion: Double) throws -> Self {
        guard rate.isFinite, rate >= 0, dispersion.isFinite, dispersion >= 0, dispersion > 0 || rate < 1 else {
            throw ProbabilityError.invalidParameter("Conway–Maxwell–Poisson 率或離散參數")
        }
        let mode = dispersion == 0 || rate == 0 ? 0 : floor(exp(log(rate) / dispersion))
        return try .init(kernel: .cmp(rate, dispersion), center: mode)
    }

    /// 超卜瓦松。權重為 λᵏ/Γ(k + shape)。
    public static func hyperPoisson(rate: Double, shape: Double) throws -> Self {
        try ProbabilityMath.positive(rate, shape)
        return try .init(kernel: .hyper(rate, shape), center: max(0, ceil(rate - shape)))
    }

    /// Bessel 分配。權重為 (scale/2)²ᵏ / (k! Γ(k + order + 1))。
    public static func bessel(order: Double, scale: Double) throws -> Self {
        try ProbabilityMath.positive(scale)
        guard order > -1, order.isFinite else { throw ProbabilityError.invalidParameter("Bessel 階數") }
        let h = hypot(order, scale)
        let root = order > 0 ? (scale / 2) * (scale / (h + order)) : (h - order) / 2
        return try .init(kernel: .bessel(order, scale), center: floor(root))
    }

    /// 將常態密度在所有整數上的函數值正規化，位置與標準差指原連續密度的參數。
    public static func discreteNormal(location: Double, standardDeviation: Double) throws -> Self {
        try ProbabilityMath.positive(standardDeviation)
        guard location.isFinite else { throw ProbabilityError.invalidParameter("離散常態位置") }
        return try .init(kernel: .normal(location, standardDeviation), center: location.rounded())
    }

    private var high: Int? {
        if case .cmp(0, _) = kernel { return 0 }
        return nil
    }

    public func logProbability(of k: Int) throws -> Double {
        if k < (kernel.low ?? Int.min) || k > (high ?? Int.max) { return -.infinity }
        try DiscreteMath.checkIndex(k)
        if high == 0 { return 0 }
        if case .cmp(let rate, 0) = kernel { return Double(k) * log(rate) - logZ }
        return try DiscreteMath.checkedLog(kernel.relativeLog(k, mode: mode) - logZ)
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        if let low = kernel.low, k < low { return .below }
        if high == 0 { return .above }
        try DiscreteMath.checkIndex(k)
        if case .cmp(let rate, 0) = kernel { return try .fromLog(Double(k + 1) * log(rate), upper: true) }
        let upper = k >= mode, start = upper ? k + 1 : k
        let rest = try kernel.outward(from: start, direction: upper ? 1 : -1)
        let lp = kernel.relativeLog(start, mode: mode) + log1p(rest.z) - logZ
        return try .fromLog(DiscreteMath.checkedLog(lp), upper: upper)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        try DiscreteMath.quantile(p, upper: upperTail, low: kernel.low, high: high, tails: tails)
    }

    public func moments() throws -> DistributionMoments { summary }
    public func sample(using rng: inout SimulationRNG) throws -> Int { try quantile(rng.uniform()) }
}
