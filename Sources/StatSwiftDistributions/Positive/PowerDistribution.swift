import Foundation

/// X = s Y^(1/p)。Y 為單位率伽瑪，或兩個獨立單位率伽瑪之比。
/// 將固定倍率保留在 log Y 中，例如 χ 分配用 log Y = 2 log(x/s) − log 2。
struct PositivePower: PositiveKernel {
    let a: Double
    let b: Double?
    let p, scale, offset: Double
    var logScale: Double { log(scale) - offset / p }

    init(_ a: Double, beta: Double? = nil, power: Double, scale: Double, offset: Double = 0) {
        self.a = a
        self.b = beta
        self.p = power
        self.scale = scale
        self.offset = offset
    }

    func logPDF(_ x: Double) throws -> Double {
        if x == 0 {
            if p < 0 { return -.infinity }
            let constant = b.map { DistributionFunctions.logBetaNormalizer(a, $0) }
                ?? -DistributionFunctions.logGammaPositive(a)
            return PositiveMath.atZero(a == 1 / p ? 1 : a * p, finite: log(p) + constant - logScale)
        }
        let z = p * ProbabilityMath.logRatio(x, scale) + offset
        let front: Double
        if let b {
            front = ProbabilityMath.betaFront(a, b, logX: -ProbabilityMath.softplus(-z), logY: -ProbabilityMath.softplus(z))
        } else {
            front = ProbabilityMath.gammaFront(a, z: exp(z), logZ: z)
        }
        return log(abs(p)) + front - log(x)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        let z = p * ProbabilityMath.logRatio(x, scale) + offset
        if let b {
            if a == 1 { return try PositiveMath.hazardTails(log(b) + PositiveMath.logSoftplus(z)) }
            if b == 1 { return try PositiveMath.hazardTails(log(a) + PositiveMath.logSoftplus(-z)).reversed }
            // 連分數若選到非常接近 1 的引數，改在對數勝算尺度直接積分短尾。
            let pivot = log1p(a) - log1p(b)
            if z < -9 && z > pivot { return try Self.oddsTail(a, b, z) }
            if z > 9 && z <= pivot { return try Self.oddsTail(b, a, -z).reversed }
            return try ProbabilityMath.betaTails(a, b, logX: -ProbabilityMath.softplus(-z), logY: -ProbabilityMath.softplus(z))
        }
        let t = try ProbabilityMath.gammaTails(a, z: exp(z), logZ: z)
        return p < 0 ? t.reversed : t
    }

    /// 從 z 向右的對數密度降幅為 (a+b) log(1+u expm1(t)) − at，u = logistic(z)。
    /// 以端點斜率或曲率調整寬度，避免大自由度的半 t 在狹窄尾端失去精度。
    private static func oddsTail(_ a: Double, _ b: Double, _ z: Double) throws -> ProbabilityTails {
        let logU = -ProbabilityMath.softplus(-z), logV = -ProbabilityMath.softplus(z)
        let u = exp(logU), coefficient = (a + b) * u
        let slope = b * u * -expm1(ProbabilityMath.logRatio(a, b) - z)
        let width = 1 / max(slope, sqrt(coefficient * (1 - u)))
        let area = try PositiveQuadrature.integrate(0, 56) { v in
            let t = v * width, q = u * expm1(t)
            let loss: Double
            if t < 0.01 {
                let remainder = 0.5 + t * (1.0 / 6 + t * (1.0 / 24 + t * (1.0 / 120 + t * (1.0 / 720 + t / 5040))))
                loss = slope * t + coefficient * t * t * remainder - (a + b) * ProbabilityMath.logRemainder(q)
            } else {
                loss = (a + b) * log1p(q) - a * t
            }
            return exp(-loss)
        }
        let front = ProbabilityMath.betaFront(a, b, logX: logU, logY: logV)
        return try .fromLog(front + log(width) + log(area), upper: true)
    }

    func inverse(_ t: PositiveTarget) throws -> Double {
        let z: Double
        if let b, a == 1 {
            z = PositiveMath.logExpm1Exp(log(-t.logUpper) - log(b))
        } else if b == 1 {
            z = -PositiveMath.logExpm1Exp(log(-t.logLower) - log(a))
        } else if a == 1 {
            z = log(-(p < 0 ? t.logLower : t.logUpper))
        } else { return try bisect(t) }
        return PositiveMath.scaled(scale, (z - offset) / p)
    }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        var logY = try rng.logUnitGamma(a)
        if let b { logY -= try rng.logUnitGamma(b) }
        return PositiveMath.scaled(scale, (logY - offset) / p)
    }

    func moments() throws -> DistributionMoments {
        let step = 1 / p
        if step == .infinity && b == nil { throw ProbabilityError.numerical("廣義伽瑪動差階數") }
        if a + step <= 0 || (b ?? .infinity) <= step { return try .init(nil, nil) }
        let mu = logScale + PositiveMath.gammaRatio(a, step) + (b.map { PositiveMath.gammaRatio($0, -step) } ?? 0)
        if a + 2 * step <= 0 || (b ?? .infinity) <= 2 * step { return try .init(exp(mu), nil) }
        var logDelta = PositiveMath.logGammaCurvature(a, step)
        if let b { logDelta = ProbabilityMath.logAdd(logDelta, PositiveMath.logGammaCurvature(b, -step)) }
        return try PositiveMath.fromLogMoments(mu, 2 * mu + PositiveMath.logExpm1Exp(logDelta))
    }
}

extension PositiveMath {
    /// log Γ(a+h) − log Γ(a)。先遞推到 Stirling 展開可用的區域。
    static func gammaRatio(_ a: Double, _ h: Double) -> Double {
        if h < 0 { return -gammaRatio(a + h, -h) }
        if h == 1 { return log(a) }
        var x = a, result = 0.0
        while x < 12 {
            result -= ProbabilityMath.softplus(log(h) - log(x))
            x += 1
        }
        let r = h / x
        if r > 1 {
            return result + (DistributionFunctions.logGammaPositive(x + h) - DistributionFunctions.logGammaPositive(x))
        }
        let loss = x * ProbabilityMath.logRemainder(r)
        let adjustment = ProbabilityMath.correction(x + h) - ProbabilityMath.correction(x)
        return result + h * log(x) + (h - 0.5) * log1p(r) - loss + adjustment
    }

    /// log [log Γ(a+2h) − 2 log Γ(a+h) + log Γ(a)]。變異數小時直接算二階差分。
    static func logGammaCurvature(_ a: Double, _ h: Double) -> Double {
        let d = abs(h)
        var x = min(a, a + 2 * h)
        if d <= 1e-7 * x {
            // 以中點的三伽瑪函數乘 h²，遺漏項的相對量級為 (h/x)²。
            var sum = 0.0
            x += d
            if x < 1e-140 { return 2 * (log(d) - log(x)) }
            while x < 12 {
                sum += 1 / x / x
                x += 1
            }
            let r = 1 / x, r2 = r * r
            var poly = 5.0 / 66
            poly = -1.0 / 30 + r2 * poly
            poly = 1.0 / 42 + r2 * poly
            poly = -1.0 / 30 + r2 * poly
            poly = 1.0 / 6 + r2 * poly
            return 2 * log(d) + log(sum + r * (1 + r * (0.5 + r * poly)))
        }
        if d > 0.1 * x { return log(gammaRatio(x + d, d) - gammaRatio(x, d)) }

        var sum = 0.0
        while x < 12 {
            sum += log1p((d / x) * (d / (x + 2 * d)))
            x += 1
        }
        let y = x + d, r = d / y, q = log1p(-r * r)
        sum += (y - 0.5) * q + d * (log1p(r) - log1p(-r))
        // 同時計算 Stirling 餘項的對稱二階差分，避免三個近似值相減。
        let coefficients = [1.0 / 12, -1.0 / 360, 1.0 / 1260, -1.0 / 1680, 1.0 / 1188, -691.0 / 360360]
        var power = 1 / y
        for (i, c) in coefficients.enumerated() {
            let k = Double(2 * i + 1)
            let t = expm1(-0.5 * k * q), z = sinh(0.5 * k * atanh(r))
            sum += 2 * c * power * (t + 2 * (1 + t) * z * z)
            power /= y * y
        }
        return log(sum)
    }
}
