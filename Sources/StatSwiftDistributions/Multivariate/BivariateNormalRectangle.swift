import Foundation

/// 二元標準常態的矩形機率與對數機率梯度。座標順序為列、欄。
public struct BivariateNormalRectangle: Sendable, Equatable {
    public let logProbability: Double
    public var probability: Double { exp(logProbability) }
    /// 分別對兩個下界、上界微分。無窮界限的導數以極限 0 表示。
    public let lowerGradient: [Double]
    public let upperGradient: [Double]
    public let correlationGradient: Double

    public init(lower: [Double], upper: [Double], correlation rho: Double) throws {
        guard abs(rho) < 1 else { throw ProbabilityError.invalidParameter("二元常態相關須介於 −1 與 1 之間") }
        guard lower.count == 2, upper.count == 2, lower[0] < upper[0], lower[1] < upper[1] else {
            throw ProbabilityError.invalidObservation("二元常態需要兩個正寬度區間")
        }
        let x = GaussianBand(lower[0], upper[0])
        let y = GaussianBand(lower[1], upper[1])
        let sd = sqrt((1 - rho) * (1 + rho))
        let lp = try Self.mass(x, y, rho, sd)
        guard lp.isFinite, lp <= 1e-12 else { throw ProbabilityError.numerical("二元常態矩形機率") }
        let logP = min(lp, 0)
        logProbability = logP
        func edge(_ t: Double, _ band: GaussianBand) throws -> Double {
            if !t.isFinite { return 0 }
            let line = try band.logMass(given: t, rho: rho, sd: sd)
            return exp(-0.5 * t * t - ProbabilityMath.halfLogTwoPi + line - logP)
        }
        lowerGradient = try [-edge(x.a, y), -edge(y.a, x)]
        upperGradient = try [edge(x.b, y), edge(y.b, x)]
        correlationGradient = Self.score(x, y, rho, sd, logP)
        guard (lowerGradient + upperGradient).allSatisfy({ $0.isFinite }), correlationGradient.isFinite else {
            throw ProbabilityError.numerical("二元常態矩形梯度")
        }
    }

    /// 僅傳入有限內部閾值。自動補上兩端無窮界限，回傳 [列][欄]。
    public static func table(
        rowThresholds: [Double], columnThresholds: [Double], correlation: Double
    ) throws -> [[Self]] {
        func bounds(_ t: [Double]) throws -> [Double] {
            guard t.allSatisfy({ $0.isFinite }), zip(t, t.dropFirst()).allSatisfy({ $0 < $1 }) else {
                throw ProbabilityError.invalidParameter("內部閾值須有限且嚴格遞增")
            }
            return [-Double.infinity] + t + [Double.infinity]
        }
        guard rowThresholds.count < 1_000_000 / (columnThresholds.count + 1) else {
            throw ProbabilityError.invalidParameter("閾值表超過一百萬格")
        }
        let r = try bounds(rowThresholds), c = try bounds(columnThresholds)
        return try (1..<r.count).map { i in
            try (1..<c.count).map { j in
                if j == 1 || j.isMultiple(of: 256) { try Task.checkCancellation() }
                return try Self(lower: [r[i - 1], c[j - 1]], upper: [r[i], c[j]], correlation: correlation)
            }
        }
    }

    private static func mass(_ x: GaussianBand, _ y: GaussianBand, _ r: Double, _ s: Double) throws -> Double {
        if r == 0 || x.unbounded || y.unbounded {
            return try x.logMass() + y.logMass()
        }
        if let sx = x.halfAxis, let sy = y.halfAxis {
            // acos 避免反向象限在 |ρ| 靠近 1 時的相消。
            return log(acos(-sx * sy * r) / (2 * .pi))
        }
        // 在較窄的一軸積分，另一軸採條件常態的對數區間機率。
        if y.b - y.a < x.b - x.a { return try mass(y, x, r, s) }
        let origin = x.project(r * y.project(0))
        let base = try y.logMass(given: origin, rho: r, sd: s)
        let anchor = -0.5 * origin * origin - ProbabilityMath.halfLogTwoPi + base
        guard anchor.isFinite else { throw ProbabilityError.numerical("二元常態積分基準") }
        func scaledLog(_ delta: Double) throws -> Double {
            let l = try y.logMass(given: origin, offset: delta, rho: r, sd: s)
            return (l - base) - delta * (origin + 0.5 * delta)
        }
        var remaining = 8192
        func side(_ edge: Double) throws -> Double {
            if edge == origin { return -.infinity }
            let sign = edge > origin ? 1.0 : -1.0
            // 從矩形內聯合密度最大的點出發。縮短遠端區間，避免窄峰落在所有節點外。
            var length = min(14, abs(edge - origin))
            for _ in 0..<128 {
                if try scaledLog(sign * 0.5 * length) >= -48 { break }
                length *= 0.5
            }
            guard length > 0 else { throw ProbabilityError.numerical("二元常態積分寬度") }
            let step = sign * length
            var knots = [0.0, 1.0]
            // |ρ| 接近 1 時，條件機率可在遠比主積分區間狹窄的帶狀區域內改變。
            for h in [y.a, y.b] where h.isFinite {
                let residual = h.addingProduct(-r, origin)
                for z in [-10.0, 0.0, 10.0] {
                    let t = residual.addingProduct(z, s) / (r * step)
                    if t > 0 && t < 1 { knots.append(t) }
                }
            }
            knots.sort()
            var result = CompensatedSum()
            for (a, b) in zip(knots, knots.dropFirst()) where a < b {
                let accuracy = max(4e-15, 8 * anchor.ulp)
                let area = try StatisticIntegral.integrate(a, b, tolerance: accuracy, remaining: &remaining) {
                    exp(try scaledLog($0 * step))
                }
                result.add(area)
            }
            guard result.value > 0 else { throw ProbabilityError.numerical("二元常態積分節點") }
            return log(length) + log(result.value)
        }
        return try anchor + ProbabilityMath.logAdd(side(x.a), side(x.b))
    }

    // Plackett 恆等式。以密度最大的角落為基準，
    // 1−exp(u)−exp(v)+exp(u+v+w) = expm1(u)expm1(v)+exp(u+v)expm1(w)。
    // 先因式分解，避免相近閾值使四個角落的密度互相抵消。
    private static func score(
        _ x: GaussianBand, _ y: GaussianBand, _ r: Double, _ s: Double, _ logP: Double
    ) -> Double {
        let xx = [x.a, x.b], yy = [y.a, y.b]
        func logDensity(_ a: Double, _ b: Double) -> Double {
            let z = b.addingProduct(-r, a) / s
            return -0.5 * (a * a + z * z) - log(2 * .pi * s)
        }
        var best = -Double.infinity, i = 0, j = 0
        for k in 0..<2 where xx[k].isFinite {
            for l in 0..<2 where yy[l].isFinite {
                let value = logDensity(xx[k], yy[l])
                if value > best { (best, i, j) = (value, k, l) }
            }
        }
        if best == -.infinity { return 0 }
        let a = xx[i], b = xx[1 - i], c = yy[j], d = yy[1 - j]
        let dx = b - a, dy = d - c, v = s * s
        let u1 = b.isFinite ? dx * ((-a).addingProduct(r, c) - 0.5 * dx) / v : -.infinity
        let u2 = d.isFinite ? dy * ((-c).addingProduct(r, a) - 0.5 * dy) / v : -.infinity
        let l1 = log(-expm1(min(0, u1))) + log(-expm1(min(0, u2)))
        var value = exp(best - logP + l1)
        if r != 0 && b.isFinite && d.isFinite {
            let w = r * dx * dy / v
            let factor = w > 0 ? logDensity(b, d) : best + u1 + u2
            let logTerm = w == 0 ? log(abs(r)) + log(abs(dx)) + log(abs(dy)) - log(v)
                : log(-expm1(-abs(w)))
            let magnitude = exp(factor - logP + logTerm)
            value += w.sign == .minus ? -magnitude : magnitude
        }
        return i == j ? value : -value
    }
}

/// 共用的條件常態區間。分開保留兩個界限，窄區間另保留原始寬度。
struct GaussianBand {
    let a: Double
    let b: Double
    init(_ lower: Double, _ upper: Double) { a = lower; b = upper }
    var unbounded: Bool { a == -.infinity && b == .infinity }
    var halfAxis: Double? {
        if a == 0 && b == .infinity { return 1 }
        if a == -.infinity && b == 0 { return -1 }
        return nil
    }
    func project(_ x: Double) -> Double { min(max(x, a), b) }

    func logMass(given x: Double = 0, offset: Double = 0, rho: Double = 0, sd: Double = 1) throws -> Double {
        if unbounded { return 0 }
        let lo = a.addingProduct(-rho, x).addingProduct(-rho, offset) / sd
        let hi = b.addingProduct(-rho, x).addingProduct(-rho, offset) / sd
        if a == -.infinity { return try ProbabilityMath.normalTails(hi).logLower }
        if b == .infinity { return try ProbabilityMath.normalTails(lo).logUpper }
        let width = (b - a) / sd
        if width * (1 + abs(lo)) < 0.002 {
            return try ProbabilityMath.normalInterval(lo + width / 2, width, log(width))
        }
        let left = try ProbabilityMath.normalTails(lo)
        let right = try ProbabilityMath.normalTails(hi)
        return try DiscreteMath.difference(left, right)
    }
}
