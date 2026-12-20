import Foundation

/// 偏斜常態與偏斜 t 共用的二維選取表示式。df 為 nil 時用常態。
struct SkewLaw {
    let shape: Double
    let df: Double?

    func logDensity(_ z: Double) throws -> Double {
        let base: Double, selected: ProbabilityTails
        if let n = df {
            base = try ContinuousDistribution.studentT(degreesOfFreedom: n).logDensity(at: z)
            let t = shape * (z / hypot(sqrt(n),z)) * sqrt(n + 1)
            selected = try ContinuousDistribution.studentT(degreesOfFreedom: n + 1).tails(at: t)
        } else {
            base = RealLawMath.logNormal(z)
            selected = try ProbabilityMath.normalTails(shape * z)
        }
        return RealLawMath.logTwo + base + selected.logLower
    }

    /// z ≥ 0、a ≥ 0，求偏斜參數為 −a 的上尾。
    /// 極座標中，楔形區域的機率是 ∫[a,∞) K(z√(1+v²)) dv / [π(1+v²)]。
    /// 除掉積分起點的徑向尾機率 K，再按衰減速度選擇步幅，避免相減及下溢。
    private func logWedge(_ z: Double, _ a: Double) throws -> Double {
        if z == 0 { return log(atan2(1,a)) - RealLawMath.logPi }
        let r = hypot(1,a), b = a / r, distance = z * r
        let front: Double, h: Double
        if let n = df {
            let logR = 2 * (log(z) + log(r)) - log(n)
            front = -0.5 * n * ProbabilityMath.softplus(logR)
            h = exp(0.5 * (log(n) - ProbabilityMath.softplus(-logR)))
        } else {
            front = -0.5 * distance * distance
            h = distance
        }
        if front == -.infinity { return front }
        let step = min(1,(1 / h) / (1 + b * h))
        if step == 0 { return -.infinity }
        // v = a + r·step·(exp(t) − 1)。t > 40 的相對貢獻小於浮點捨入誤差。
        let area = try RealQuadrature.integrate([0,1,3,6,12,20,30,40]) { t in
            let e = exp(-t), u = step * (-expm1(-t))
            let y = h * step * expm1(t)
            let d = y * (2 * b * h + y)
            let loss: Double
            if let n = df { loss = 0.5 * n * log1p(d / n) }
            else { loss = 0.5 * d }
            return e * exp(-loss) / (e * e + 2 * b * e * u + u * u)
        }
        return front + log(step) - log(r) - RealLawMath.logPi + log(area)
    }

    func tails(_ x: Double) throws -> ProbabilityTails {
        if shape == 0 {
            if let n = df { return try ContinuousDistribution.studentT(degreesOfFreedom: n).tails(at: x) }
            return try ProbabilityMath.normalTails(x)
        }
        let z = abs(x), a = x < 0 ? -shape : shape
        let wedge = try logWedge(z,abs(a))
        if a < 0 { return try .fromLog(wedge,upper: x >= 0) }
        // 正偏時，上尾是對稱分配兩尾之和減去楔形。靠近中心直接加總其補集。
        let half = df.map { TwoPieceLaw.Half.studentT($0) } ?? .normal
        let t = try half.tails(z)
        if t.logUpper > -RealLawMath.logTwo {
            return try .fromLog(ProbabilityMath.logAdd(t.logLower,wedge),upper: x < 0)
        }
        return try .fromLog(RealLawMath.logDifference(t.logUpper,wedge),upper: x >= 0)
    }

    func moments(_ m: Double, _ s: Double) throws -> DistributionMoments {
        let half = df.map { TwoPieceLaw.Half.studentT($0) } ?? .normal
        let (first,second) = half.rawMoments()
        guard let first else { return try .init(nil,nil) }
        let shift = first * (shape / hypot(1,shape))
        return try .init(m.addingProduct(s,shift),second.map { ($0 - shift * shift) * s * s })
    }

    func sample(_ rng: inout SimulationRNG) throws -> Double {
        let r = hypot(1,shape)
        let z = (shape / r) * abs(rng.standardNormal()) + rng.standardNormal() / r
        if let n = df { return try z * rng.studentScale(n) }
        return z
    }
}

/// 常態與指數的摺積。u 是標準化後的指數率。
struct ExGaussianLaw {
    let u: Double
    let logRate: Double

    init(_ rate: Double, _ scale: Double) {
        u = rate * scale
        logRate = log(rate) + log(scale)
    }

    /// M(t) = Φ(−t)/φ(t)。尾端用連分數直接求 1/M(t) − t。
    private func residual(_ t: Double) throws -> Double {
        if t < 5 {
            return try exp(RealLawMath.logNormal(t) - ProbabilityMath.normalTails(-t).logLower) - t
        }
        var d = 0.0
        for k in (1...40).reversed() { d = Double(k) / (t + d) }
        return d
    }

    /// log[exp(u²/2 − u z) Φ(z − u)]。右側兩個大數抵銷時改用 Mills 比。
    private func term(_ z: Double) throws -> Double {
        let t = u - z
        if t >= 5 { return try RealLawMath.logNormal(z) - log(t + residual(t)) }
        return try -u * (z - 0.5 * u) + ProbabilityMath.normalTails(-t).logLower
    }

    func logDensity(_ z: Double) throws -> Double {
        if !u.isFinite { return RealLawMath.logNormal(z) }
        return try logRate + term(z)
    }

    func tails(_ z: Double) throws -> ProbabilityTails {
        let normal = try ProbabilityMath.normalTails(z)
        if !u.isFinite { return normal }
        let b = try term(z)
        let upper = ProbabilityMath.logAdd(normal.logUpper,b)
        if upper <= -RealLawMath.logTwo { return try .fromLog(upper,upper: true) }
        // Φ(z) 減去近乎相同的量時，積分 −d log M(t)/dt 以保留小差值。
        let gap = normal.logLower - b
        if gap < 0.1 || (z < -5 && u < -0.25 * z) {
            let average = try RealQuadrature.integrate([0,1]) { t in try residual(u * t - z) }
            let odds = try RealLawMath.exponentialTails(logRate + log(average))
            return try .fromLog(normal.logLower + odds.logLower)
        }
        return try .fromLog(RealLawMath.logDifference(normal.logLower,b))
    }
}

extension RealLawMath {
    /// 廣義 slash。先對縮放因子 U^(1/ν) 積分，將密度化為下不完全伽瑪函數。
    static func slashDensity(_ z: Double, _ n: Double) throws -> Double {
        if z == 0 { return -ProbabilityMath.halfLogTwoPi - ProbabilityMath.softplus(-log(n)) }
        let a = 0.5 * (n + 1), t = 0.5 * z * z, lt = 2 * log(abs(z)) - logTwo
        let gamma = try ProbabilityMath.gammaTails(a,z: t,logZ: lt)
        return log(n) - logTwo - ProbabilityMath.halfLogTwoPi + DistributionFunctions.logGammaPositive(a)
            + gamma.logLower - a * lt
    }
}

/// 兩個獨立指數亂數之差是兩側指數分配，分別與常態摺積後以兩側機率加權。
struct NormalLaplaceLaw {
    let left: ExGaussianLaw
    let right: ExGaussianLaw
    let logLeft: Double
    let logRight: Double

    init(_ sd: Double, _ l: Double, _ r: Double) {
        left = ExGaussianLaw(l,sd)
        right = ExGaussianLaw(r,sd)
        let odds = ProbabilityMath.logRatio(l,r)
        logLeft = -ProbabilityMath.softplus(odds)
        logRight = -ProbabilityMath.softplus(-odds)
    }

    func logDensity(_ z: Double) throws -> Double {
        try ProbabilityMath.logAdd(logLeft + left.logDensity(-z),logRight + right.logDensity(z))
    }

    func tails(_ z: Double) throws -> ProbabilityTails {
        let a = try left.tails(-z).reversed, b = try right.tails(z)
        let lower = ProbabilityMath.logAdd(logLeft + a.logLower,logRight + b.logLower)
        let upper = ProbabilityMath.logAdd(logLeft + a.logUpper,logRight + b.logUpper)
        return try .fromLog(min(lower,upper),upper: lower > upper)
    }
}
