import Foundation

/// U = log(X/scale) 的對數密度為 pU − b cosh(U) 加常數。
/// 在眾數 m 左右各以距離 t ≥ 0 表達密度，積分和抽樣都不必先算 K_p(b)。
struct PositiveGIG: PositiveKernel {
    private struct Side {
        let logA, logB: Double
        var logSlope = -Double.infinity

        /// exp(x) − 1 − x 的對數。靠近零時保留二次項。
        private static func residual(_ x: Double) -> Double {
            if abs(x) < 0.01 {
                var c = 1.0 / 40320
                for n in [5040.0, 720, 120, 24, 6, 2] { c = 1 / n + x * c }
                return 2 * log(abs(x)) + log(c)
            }
            return x > 42 ? x : log(expm1(x) - x)
        }

        /// 相對起點下降的對數密度量為凸函數，三項皆非負。
        func loss(_ t: Double) -> Double {
            if t == 0 { return 0 }
            let u = exp(logA + Self.residual(t))
            let v = exp(logB + Self.residual(-t))
            return u + v + exp(logSlope + log(t))
        }

        /// 移到尾端後重新定錨，直接積分很小的尾機率。
        func starting(at t: Double) -> Side {
            if t == 0 { return self }
            let u = logA + t + RandomMath.logComplement(-t)
            let v = logB + RandomMath.logComplement(-t)
            return Side(logA: logA + t, logB: logB - t, logSlope: ProbabilityMath.logAdd(u, v))
        }

        /// 尋找使 loss(w) ≥ level 的寬度，前半段仍保有可積的質量。
        func width(_ level: Double) throws -> Double {
            let curvature = 0.5 * ProbabilityMath.logAdd(logA, logB)
            var w = exp(-max(0, logSlope, curvature))
            guard w > 0 else { throw ProbabilityError.numerical("廣義逆高斯積分寬度") }
            for _ in 0..<64 {
                if loss(w) >= level {
                    if level > 1 {
                        // 極平坦的密度會在接近終點時陡降，縮緊範圍以免漏掉轉折。
                        var low = 0.0
                        for _ in 0..<16 {
                            let mid = 0.5 * (low + w)
                            if loss(mid) < level { low = mid } else { w = mid }
                        }
                    }
                    return w
                }
                w *= 2
            }
            throw ProbabilityError.didNotConverge("廣義逆高斯積分範圍")
        }

        /// 單調凸的 loss 使截斷處以外的積分不超過 w × exp(−64)/64。
        func integral(_ factor: (Double) -> Double = { _ in 1 }) throws -> Double {
            let w = try width(64)
            let v = try PositiveQuadrature.integrate(0, 1) { u in
                let t = u * w
                return exp(-loss(t)) * factor(t)
            }
            return w * v
        }
    }

    let order, concentration, scale: Double
    private let mode, curvature: Double
    private let left, rightSide: Side

    init(order p: Double, concentration b: Double, scale s: Double) throws {
        order = p
        concentration = b
        scale = s
        curvature = hypot(p, b)
        guard curvature.isFinite else { throw ProbabilityError.numerical("廣義逆高斯曲率") }
        let m = PositiveMath.asinhExp(log(abs(p)) - log(b))
        mode = p < 0 ? -m : m
        let a = log(b) - PositiveMath.logTwo
        left = Side(logA: a - mode, logB: a + mode)
        rightSide = Side(logA: a + mode, logB: a - mode)
    }

    /// log(2 K_p(b)) + b，K 為第二類修正貝索函數。b 很大時不必先算出極小的 K。
    static func logScaledBessel(order p: Double, _ b: Double) throws -> Double {
        if abs(p) == 0.5 { return ProbabilityMath.halfLogTwoPi - 0.5 * log(b) }
        let kernel = try PositiveGIG(order: abs(p), concentration: b, scale: 1), m = kernel.mode
        let half = sinh(0.5 * m)
        return try abs(p) * m - 2 * b * half * half + kernel.logMass()
    }

    private func logMass() throws -> Double { try log(left.integral() + rightSide.integral()) }

    private func loss(_ t: Double) -> Double { t < 0 ? left.loss(-t) : rightSide.loss(t) }

    func logPDF(_ x: Double) throws -> Double {
        if x == 0 { return -.infinity }
        let t = ProbabilityMath.logRatio(x, scale) - mode
        return try -loss(t) - logMass() - log(x)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        let t = ProbabilityMath.logRatio(x, scale) - mode
        let primary = t < 0 ? left : rightSide
        let opposite = t < 0 ? rightSide : left
        let d = primary.loss(abs(t))
        if d == .infinity { return t < 0 ? .below : .above }
        let total = try logMass()
        let tail = try log(primary.starting(at: abs(t)).integral()) - d - total
        if tail < -PositiveMath.logTwo { return try .fromLog(tail, upper: t >= 0) }
        // 眾數未必等於中位數。較短的一側從眾數往兩邊積分。
        let rest = try PositiveQuadrature.integrate(0, 1) { exp(-primary.loss($0 * abs(t))) } * abs(t)
        return try .fromLog(log(opposite.integral() + rest) - total, upper: t < 0)
    }

    func moments() throws -> DistributionMoments {
        let logCenter = log(scale) + mode
        let mass = try logMass()
        if curvature >= 10 {
            // 集中時直接在眾數附近積分中心動差，避免相近的貝索函數比值相減。
            let unit = 1 / sqrt(curvature)
            func moment(_ power: Int) throws -> Double {
                func value(_ t: Double) -> Double {
                    let z = expm1(t) / unit
                    return power == 1 ? z : z * z
                }
                let x = try left.integral { value(-$0) }
                let y = try rightSide.integral { value($0) }
                return (x + y) / exp(mass)
            }
            let m = try moment(1)
            let v = try moment(2) - m * m
            return try PositiveMath.fromLogMoments(logCenter + log1p(unit * m), 2 * logCenter - log(curvature) + log(v))
        }
        // 尾端較寬時乘上 exp(kU) 只會改變階數，將積分移到新眾數。
        func raw(_ k: Double) throws -> Double {
            let tilted = try PositiveGIG(order: order + k, concentration: concentration, scale: scale)
            let t = tilted.mode - mode
            return try k * t - loss(t) + tilted.logMass() - mass
        }
        let m = try raw(1), second = try raw(2)
        let logV = second + RandomMath.logComplement(2 * m - second)
        return try PositiveMath.fromLogMoments(logCenter + m, 2 * logCenter + logV)
    }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        // 凸性保證 loss(wu) ≥ u（u ≥ 1）。包絡在 [0,1] 為常數，之後為 exp(−u)。
        let l = try left.width(1), r = try rightSide.width(1)
        for _ in 0..<10_000 {
            let negative = rng.uniform() < l / (l + r)
            let v = rng.uniform() * (1 + exp(-1.0))
            let u = v <= 1 ? v : -log(v - 1)
            let t = u * (negative ? -l : r)
            if log(rng.uniform()) <= (v <= 1 ? 0 : u) - loss(t) { return PositiveMath.scaled(scale, mode + t) }
        }
        throw ProbabilityError.didNotConverge("廣義逆高斯拒絕抽樣")
    }
}
