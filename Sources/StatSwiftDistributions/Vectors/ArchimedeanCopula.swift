import Foundation

/// 多維阿基米德連接函數。用共用的正隨機變數產生各座標，並以正係數多項式計算高階導數。
public struct ArchimedeanCopula: CopulaLaw {
    public let dimension: Int
    public let theta: Double
    private enum Family: Sendable { case independent, clayton, gumbel, frank }
    private let family: Family
    private let coefficients: [Double]

    public static func clayton(dimension: Int, theta: Double) throws -> Self {
        guard (0...1e6).contains(theta) else { throw ProbabilityError.invalidParameter("Clayton 參數") }
        return try Self(dimension,theta,theta == 0 ? .independent : .clayton)
    }

    public static func gumbel(dimension: Int, theta: Double) throws -> Self {
        guard (1...1e4).contains(theta) else { throw ProbabilityError.invalidParameter("Gumbel 參數") }
        return try Self(dimension,theta,theta == 1 ? .independent : .gumbel)
    }

    public static func frank(dimension: Int, theta: Double) throws -> Self {
        guard (0...30).contains(theta) else { throw ProbabilityError.invalidParameter("Frank 參數") }
        return try Self(dimension,theta,theta == 0 ? .independent : .frank)
    }

    private init(_ d: Int, _ theta: Double, _ family: Family) throws {
        guard (2...256).contains(d) else { throw ProbabilityError.invalidParameter("阿基米德連接函數維度") }
        dimension = d
        self.theta = theta
        self.family = family
        // Gumbel 的導數多項式 Pₙ₊₁=(n+αx)Pₙ−αxPₙ′，Frank 使用第 d−1 階 Eulerian 多項式。
        var c = [0.0]
        switch family {
        case .gumbel:
            let alpha = 1 / theta
            for n in 0..<d {
                var next = [Double](repeating: -.infinity, count: n+2)
                for j in 0...n {
                    let a = Double(n) - alpha * Double(j)
                    if a > 0 { next[j] = ProbabilityMath.logAdd(next[j], c[j] + log(a)) }
                    next[j+1] = c[j] + log(alpha)
                }
                c = next
            }
        case .frank:
            for n in 1..<(d-1) {
                var next = [Double](repeating: -.infinity, count: n+1)
                for j in 0..<n {
                    next[j] = ProbabilityMath.logAdd(next[j], c[j] + log(Double(j+1)))
                    next[j+1] = c[j] + log(Double(n-j))
                }
                c = next
            }
        default: break
        }
        coefficients = c
    }

    private func logPolynomial(_ logX: Double) -> Double {
        var value = -Double.infinity
        for i in coefficients.indices {
            value = ProbabilityMath.logAdd(value, coefficients[i] + Double(i) * logX)
        }
        return value
    }

    private func claytonSum(_ u: [Double]) -> Double {
        let x = u.map { -theta * log($0) }
        if x.allSatisfy({ $0 < 600 }) { return log1p(compensatedSum(x.lazy.map { expm1($0) })) }
        return x.reduce(0.0) { ProbabilityMath.logAdd($0, $1 + RandomMath.logComplement(-$1)) }
    }

    private func gumbelSum(_ u: [Double]) -> Double {
        u.reduce(-Double.infinity) { ProbabilityMath.logAdd($0, theta * log(-log($1))) }
    }

    private func frankTerms(_ u: [Double]) -> (logV: Double, logJacobian: Double) {
        let base = RandomMath.logComplement(-theta)
        var argument = CompensatedSum(base), jacobian = CompensatedSum()
        for value in u {
            let z = theta * value
            let term = z == 0 ? log(theta) + log(value) : RandomMath.logComplement(-z)
            argument.add(term - base)
            jacobian.add(log(theta) - z - term)
        }
        return (argument.value,jacobian.value)
    }

    public func cdf(_ x: [Double]) throws -> Double {
        try VectorMath.check(x, count: dimension)
        if x.contains(where: { $0 <= 0 }) { return 0 }
        let u = x.map { min(1,$0) }
        if u.allSatisfy({ $0 == 1 }) { return 1 }
        let value: Double
        switch family {
        case .independent: value = u.reduce(1,*)
        case .clayton: value = exp(-claytonSum(u) / theta)
        case .gumbel: value = exp(-exp(gumbelSum(u) / theta))
        case .frank: value = -RandomMath.logComplement(frankTerms(u).logV) / theta
        }
        return min(1,try VectorMath.finite(value))
    }

    public func logDensity(at u: [Double]) throws -> Double {
        try VectorMath.check(u, count: dimension)
        guard u.allSatisfy({ $0 > 0 && $0 < 1 }) else { return -.infinity }
        let d = Double(dimension)
        switch family {
        case .independent: return 0
        case .clayton:
            let total = claytonSum(u)
            let constant = compensatedSum((1..<dimension).lazy.map { log1p(Double($0) * theta) })
            let logs = compensatedSum(u.lazy.map { log($0) })
            return try VectorMath.logValue(constant - (theta+1) * logs - d * total - total / theta)
        case .gumbel:
            let total = gumbelSum(u), logX = total / theta
            let jacobian = compensatedSum(u.lazy.map { log(theta) + (theta - 1) * log(-log($0)) - log($0) })
            return try VectorMath.logValue(jacobian - exp(logX) - d * total + logPolynomial(logX))
        case .frank:
            let (v,jacobian) = frankTerms(u)
            let derivative = v + logPolynomial(v) - d * RandomMath.logComplement(v) - log(theta)
            return try VectorMath.logValue(jacobian + derivative)
        }
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        switch family {
        case .independent: return (0..<dimension).map { _ in rng.uniform() }
        case .clayton:
            let shape = 1 / theta
            guard shape.isFinite else { throw ProbabilityError.numerical("Clayton 伽瑪形狀") }
            let logScale = try rng.logUnitGamma(shape)
            return try (0..<dimension).map { _ in
                let t = log(-log(rng.uniform())) - logScale
                return try CopulaMath.interior(exp(-ProbabilityMath.softplus(t) / theta))
            }
        case .gumbel:
            // 正穩定分配 V 的拉氏轉換為 exp(−sᵅ)。只需計算 α log V。
            let a = 1 / theta, b = 1 - a, angle = Double.pi * rng.uniform()
            let logScale = a * log(sin(a * angle)) - log(sin(angle))
                         + b * (log(sin(b * angle)) - log(-log(rng.uniform())))
            return try (0..<dimension).map { _ in
                let z = a * log(-log(rng.uniform())) - logScale
                return try CopulaMath.interior(exp(-exp(z)))
            }
        case .frank:
            let scale = Double(try rng.logarithmicSeries(probability: exp(-theta)))
            let base = RandomMath.logComplement(-theta)
            return try (0..<dimension).map { _ in
                let z = base + log(rng.uniform()) / scale
                return try CopulaMath.interior(-RandomMath.logComplement(z) / theta)
            }
        }
    }
}
