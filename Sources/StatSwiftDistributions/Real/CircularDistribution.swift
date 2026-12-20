import Foundation

/// 第一個三角動差。均勻分配的平均方向沒有定義。
public struct CircularMoments: Sendable, Equatable {
    public let meanDirection: Double?
    public let resultantLength: Double
    public let circularVariance: Double
}

/// 角度以弧度表示。對稱分配在方向 μ 的前後各取 π，纏繞指數由 origin 起取一圈。
/// 使用 periodicDensity(at:) 查詢其他圈的週期密度。
public enum CircularDistribution: ContinuousLaw, Sendable, Equatable {
    case vonMises(direction: Double = 0, concentration: Double)
    case wrappedCauchy(direction: Double = 0, concentration: Double)
    case cardioid(direction: Double = 0, concentration: Double)
    case wrappedNormal(direction: Double = 0, sd: Double)
    case wrappedLaplace(direction: Double = 0, scale: Double)
    /// 密度正比於 (1 + cos(θ−μ))^shape。
    case powerCosine(direction: Double = 0, shape: Double)
    case wrappedExponential(origin: Double = 0, rate: Double)

    func parameters() throws -> (direction: Double, lower: Double, upper: Double) {
        let m: Double, l: Double, r: Double
        switch self {
        case .wrappedExponential(let origin,let rate):
            try ProbabilityMath.positive(rate)
            (m,l,r) = (origin,origin,origin + 2 * .pi)
        case .vonMises(let center,let k), .wrappedCauchy(let center,let k), .cardioid(let center,let k),
             .wrappedNormal(let center,let k), .wrappedLaplace(let center,let k), .powerCosine(let center,let k):
            guard k.isFinite, k >= 0 else { throw ProbabilityError.invalidParameter("圓形分配形狀或尺度") }
            switch self {
            case .wrappedCauchy where k >= 1: throw ProbabilityError.invalidParameter("纏繞柯西濃度")
            case .cardioid where k > 0.5: throw ProbabilityError.invalidParameter("心形濃度")
            case .wrappedLaplace, .wrappedNormal: try ProbabilityMath.positive(k)
            default: break
            }
            (m,l,r) = (center,center - .pi,center + .pi)
        }
        guard m.isFinite, l < r else { throw ProbabilityError.invalidParameter("圓形分配方向") }
        return (m,l,r)
    }

    /// 週期延伸後的密度。纏繞指數在每圈接點取新一圈的起始值。
    public func periodicDensity(at x: Double) throws -> Double {
        let (m,_,_) = try parameters()
        guard x.isFinite else { throw ProbabilityError.invalidObservation("角度") }
        let t = (x - m).remainder(dividingBy: 2 * .pi)
        if case .wrappedExponential = self, t < 0 {
            return try density(at: m + (2 * .pi + t))
        }
        return try density(at: m + t)
    }

    public func logDensity(at x: Double) throws -> Double {
        let (m,l,r) = try parameters()
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x < l || x > r { return -.infinity }
        let t = abs(x - m), d = min(x - l,r - x)
        let cosHalf = t < .pi / 2 ? cos(t / 2) : sin(d / 2)
        let logValue: Double
        switch self {
        case .vonMises(_,let k):
            let law = try VonMisesLaw(k)
            logValue = -law.loss(t) - law.logNorm
        case .wrappedCauchy(_,let p):
            let y = 2 * sqrt(p) * sin(t / 2)
            logValue = log1p(-p) + log1p(p) - log(2 * Double.pi) - 2 * log(hypot(1 - p,y))
        case .cardioid(_,let p): logValue = log((1 - 2 * p) + 4 * p * cosHalf * cosHalf) - log(2 * Double.pi)
        case .wrappedNormal(_,let s): logValue = WrappedNormalLaw(sd: s).logDensity(t)
        case .wrappedLaplace(_,let b):
            let norm = try RealLawMath.exponentialTails(log(2 * Double.pi) - log(b))
            logValue = -t / b + log1p(exp(-2 * d / b)) - RealLawMath.logTwo - log(b) - norm.logLower
        case .powerCosine(_,let a):
            let power = a == 0 ? 0 : 2 * a * log(cosHalf)
            logValue = power + DistributionFunctions.logBetaNormalizer(0.5,a + 0.5) - RealLawMath.logTwo
        case .wrappedExponential(_,let rate):
            let norm = try RealLawMath.exponentialTails(log(2 * Double.pi) + log(rate))
            logValue = log(rate) - rate * (x - l) - norm.logLower
        }
        guard !logValue.isNaN else { throw ProbabilityError.numerical("圓形對數密度") }
        return logValue
    }

    /// t 是離開中心的角距，d 是到較近端點的角距。
    private func logTail(_ t: Double, _ d: Double, vonMises: VonMisesLaw? = nil) throws -> Double {
        if t == 0 { return -RealLawMath.logTwo }
        switch self {
        case .vonMises(_,let k):
            let law = try vonMises ?? VonMisesLaw(k)
            return try law.logTail(t,d)
        case .wrappedCauchy(_,let p):
            let factor = (1 - p) / (1 + p)
            let angle = t < .pi / 2 ? atan2(factor * cos(t / 2),sin(t / 2)) : atan2(factor * sin(d / 2),cos(d / 2))
            return log(angle) - RealLawMath.logPi
        case .cardioid(_,let p):
            let flat = log1p(-2 * p) + log(d)
            let curve = log(2 * p) + RealLawMath.logAngleDifference(d)
            return ProbabilityMath.logAdd(flat,curve) - log(2 * Double.pi)
        case .wrappedNormal(_,let s): return try WrappedNormalLaw(sd: s).logTail(t,d)
        case .wrappedLaplace(_,let b):
            let norm = try RealLawMath.exponentialTails(log(2 * Double.pi) - log(b))
            let mass = try RealLawMath.exponentialTails(log(2 * d) - log(b))
            return -RealLawMath.logTwo - t / b + mass.logLower - norm.logLower
        case .powerCosine(_,let a):
            let u = t < .pi / 2 ? sin(t / 2) : cos(d / 2)
            let v = t < .pi / 2 ? cos(t / 2) : sin(d / 2)
            let beta = try ProbabilityMath.betaTails(a + 0.5,0.5,logX: 2 * log(v),logY: 2 * log(u))
            return beta.logLower - RealLawMath.logTwo
        case .wrappedExponential: throw ProbabilityError.numerical("非對稱圓形分配")
        }
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        let (m,l,r) = try parameters()
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= l { return .below }
        if x >= r { return .above }
        if case .wrappedExponential(_,let rate) = self {
            let norm = try RealLawMath.exponentialTails(log(2 * Double.pi) + log(rate))
            let left = try RealLawMath.exponentialTails(log(x - l) + log(rate)).logLower - norm.logLower
            if left <= -RealLawMath.logTwo { return try .fromLog(left) }
            let right = try RealLawMath.exponentialTails(log(r - x) + log(rate)).logLower - norm.logLower
            return try .fromLog(right - rate * (x - l),upper: true)
        }
        return try .fromLog(logTail(abs(x - m),min(x - l,r - x)),upper: x >= m)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        let (m,l,r) = try parameters(), q = try RealQuantile(p,upperTail: upperTail)
        if q.u == 0 { return q.upper ? r : l }
        if case .wrappedExponential(_,let rate) = self {
            let total = 2 * .pi * rate
            let y: Double
            if total < 1e-16 { y = 2 * .pi * exp(q.logLower) }
            else if total < 0.5 || !q.upper { y = -log1p(exp(q.logLower) * expm1(-total)) / rate }
            else { y = -ProbabilityMath.logAdd(q.logUpper,q.logLower - total) / rate }
            return min(r,max(l,l + y))
        }
        if q.u == 0.5 { return m }
        let t: Double
        if case .wrappedCauchy(_,let rho) = self {
            let factor = (1 - rho) / (1 + rho)
            t = 2 * atan2(factor * sin(.pi * (0.5 - q.u)),sin(.pi * q.u))
        } else {
            let law: VonMisesLaw?
            if case .vonMises(_,let k) = self { law = try VonMisesLaw(k) }
            else { law = nil }
            t = try RealLawMath.bisect(0,.pi) { x in
                try logTail(x,.pi - x,vonMises: law) > q.logU
            }
        }
        return min(r,max(l,m + q.sign * t))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        let (m,l,r) = try parameters()
        let t: Double
        switch self {
        case .vonMises(_,let k):
            // 1 − cos t ≥ 2t²/π²。濃度高時用常態包絡，濃度低時用均勻包絡。
            for _ in 0..<10_000 {
                let v = k < 1 ? .pi * (2 * rng.uniform() - 1) : (.pi / 2 / sqrt(k)) * rng.standardNormal()
                if abs(v) > .pi { continue }
                let y = sqrt(k) * sin(v / 2), z = k < 1 ? 0 : sqrt(k) * v / .pi
                if log(rng.uniform()) <= 2 * (z * z - y * y) { return min(r,max(l,m + v)) }
            }
            throw ProbabilityError.didNotConverge("von Mises 拒絕抽樣")
        case .wrappedNormal(_,let s): t = try RandomMath.finite(s * rng.standardNormal()).remainder(dividingBy: 2 * .pi)
        case .wrappedLaplace(_,let s): t = try rng.laplace(scale: s).remainder(dividingBy: 2 * .pi)
        case .powerCosine(_,let a):
            let sign = rng.uniform() < 0.5 ? -1.0 : 1.0
            t = try sign * 2 * asin(sqrt(rng.beta(alpha: 0.5,beta: a + 0.5)))
        case .cardioid(_,let rho):
            for _ in 0..<10_000 {
                let v = .pi * (2 * rng.uniform() - 1)
                if rng.uniform() * (1 + 2 * rho) <= 1 + 2 * rho * cos(v) { return min(r,max(l,m + v)) }
            }
            throw ProbabilityError.didNotConverge("心形分配拒絕抽樣")
        case .wrappedCauchy, .wrappedExponential: return try quantile(rng.uniform())
        }
        return min(r,max(l,m + t))
    }
}
