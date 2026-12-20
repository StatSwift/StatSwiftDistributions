import Foundation

/// 對稱 Gauss–Legendre 公式。節點為勒讓德多項式正根，權重為 2 / [(1−x²)P′(x)²]。
enum CompositeQuadrature {
    typealias Rule = [(Double, Double)]
    static let eight: Rule = [
        (0.183434642495649805, 0.362683783378361983),
        (0.525532409916328986, 0.313706645877887287),
        (0.796666477413626740, 0.222381034453374471),
        (0.960289856497536232, 0.101228536290376259)
    ]
    static let sixteen: Rule = [
        (0.0950125098376374402, 0.189450610455068496),
        (0.281603550779258913, 0.182603415044923589),
        (0.458016777657227386, 0.169156519395002538),
        (0.617876244402643748, 0.149595988816576732),
        (0.755404408355003034, 0.124628971255533872),
        (0.865631202387831744, 0.095158511682492785),
        (0.944575023073232576, 0.062253523938647893),
        (0.989400934991649933, 0.027152459411754095)
    ]

    /// 積分 ∫₀¹ exp(f(u)) du，避免稀有事件的機率或密度在轉換尺度時下溢。
    static func logIntegral(_ f: (Double) throws -> Double) throws -> Double {
        var remaining = 8_192
        return try logIntegral(tolerance: 1e-11, remaining: &remaining, f)
    }

    static func logIntegral(
        tolerance: Double, remaining: inout Int, _ f: (Double) throws -> Double
    ) throws -> Double {
        func integrate(_ a: Double, _ b: Double) throws -> Double {
            guard remaining >= 24 else { throw ProbabilityError.didNotConverge("窄區間積分") }
            remaining -= 24
            let width = b - a
            func estimate(_ rule: Rule) throws -> Double {
                var total = -Double.infinity
                for (node, w) in rule {
                    let left = a.addingProduct(width, 0.5 * (1 - node))
                    let right = b.addingProduct(-width, 0.5 * (1 - node))
                    let value = try CompositeProbability.logSum(f(left), f(right))
                    total = CompositeProbability.logSum(total, value + log(w))
                }
                guard total < .infinity else { throw ProbabilityError.numerical("窄區間密度") }
                return total + log(0.5 * width)
            }
            let coarse = try estimate(eight), fine = try estimate(sixteen)
            if coarse == fine || abs(coarse - fine) <= max(tolerance, 32 * fine.ulp) { return fine }
            let middle = 0.5 * (a + b)
            guard a < middle, middle < b else { throw ProbabilityError.didNotConverge("窄區間積分") }
            return try ProbabilityMath.logAdd(integrate(a, middle), integrate(middle, b))
        }
        return try integrate(0, 1)
    }
}
