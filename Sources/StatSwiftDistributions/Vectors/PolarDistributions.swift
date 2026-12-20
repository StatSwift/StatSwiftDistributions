import Foundation

/// 球面上以 μ 為軸、其餘方向對稱的分配。第一個座標先放在極點，最後才做 Householder 反射。
private struct PolarAxis: Sendable {
    let direction: [Double]
    let projectionMean: Double
    let parallel: Double
    let perpendicular: Double

    static func validate(_ mu: [Double], _ k: Double) throws {
        guard (2...1024).contains(mu.count), abs(SphereMath.length(mu) - 1) <= 1e-12,
              (0...1e12).contains(k) else { throw ProbabilityError.invalidParameter("球面平均方向或集中度") }
    }

    var mean: [Double] { direction.map { $0 * projectionMean } }

    var covariance: [[Double]] {
        direction.indices.map { i in
            direction.indices.map { j in
                let product = direction[i] * direction[j]
                return parallel * product + perpendicular * ((i == j ? 1.0 : 0) - product)
            }
        }
    }

    func sample(projection: Double, tangent: Double, using rng: inout SimulationRNG) throws -> [Double] {
        let sign = direction[0] >= 0 ? 1.0 : -1.0
        var u = direction
        u[0] += sign
        let equator = try SphereMath.direction(direction.count - 1, using: &rng)
        let x = [-sign * projection] + equator.map { $0 * tangent }
        let coefficient = 2 * VectorMath.dot(x,u) / VectorMath.dot(u,u)
        return x.indices.map { x[$0].addingProduct(-coefficient,u[$0]) }
    }
}

/// 單位球面的 von Mises–Fisher 分配，密度與 exp(κ μᵀx) 成正比。
public struct VonMisesFisherDistribution: VectorLaw {
    public let concentration: Double
    public var meanDirection: [Double] { axis.direction }
    public var mean: [Double] { axis.mean }
    public var covariance: [[Double]] { axis.covariance }
    private let axis: PolarAxis
    private let logPeak: Double

    public init(meanDirection mu: [Double], concentration k: Double) throws {
        try PolarAxis.validate(mu,k)
        let (peak,m,v,w) = try Self.constants(mu.count,k)
        concentration = k
        logPeak = peak
        axis = PolarAxis(direction: try SphereMath.normalize(mu), projectionMean: m, parallel: v, perpendicular: w)
    }

    /// 回傳眾數的對數密度、軸向平均、軸向變異數與任一正交方向的變異數。
    private static func constants(_ dimension: Int, _ k: Double) throws -> (Double,Double,Double,Double) {
        let d = Double(dimension), half = d / 2
        if k == 0 { return (-SphereMath.logArea(dimension),0,1/d,1/d) }
        if k >= max(64,half * half) {
            // DLMF 10.40.1。對去除指數成長後的修正貝塞爾級數求兩次導數。
            let mu = (d - 2) * (d - 2), a = (d - 1) / 2
            var f = CompensatedSum(1), g = CompensatedSum(), h = CompensatedSum(), term = 1.0
            for j in 1...64 {
                let n = Double(j), odd = 2 * n - 1
                term *= (odd * odd - mu) / (8 * k * n)
                f.add(term)
                g.add(-n * term)
                h.add(n * (n + 1) * term)
                if abs(term) < Double.ulpOfOne * 0.01 {
                    let derivative = g.value / f.value
                    let peak = a * (log(k) - log(2 * Double.pi)) - log(f.value)
                    let m = 1 + (derivative - a) / k
                    let variance = (a + h.value / f.value - derivative * derivative) / k / k
                    return (peak,m,variance,m/k)
                }
            }
        } else {
            // 球面平均 exp(κ μᵀx) = ₀F₁(; d/2; κ²/4)。兩組正項同時縮放。
            var term = 1.0, f = CompensatedSum(1), derivative = CompensatedSum(1 / d), offset = 0.0
            for j in 1...300_000 {
                let n = Double(j)
                term *= (k / (2 * n)) * (k / (2 * (half + n - 1)))
                f.add(term)
                derivative.add(term / (d + 2 * n))
                if term < Double.ulpOfOne * f.value {
                    let peak = k - SphereMath.logArea(dimension) - offset - log(f.value)
                    let w = derivative.value / f.value, m = k * w
                    return (peak,m,max(0,1 - (d - 1) * w - m * m),w)
                }
                if f.value > 1e120 {
                    f = CompensatedSum(f.value * 1e-120)
                    derivative = CompensatedSum(derivative.value * 1e-120)
                    term *= 1e-120
                    offset += log(1e120)
                }
            }
        }
        throw ProbabilityError.didNotConverge("von Mises–Fisher 正規化")
    }

    public func logDensity(at x: [Double]) throws -> Double {
        guard try SphereMath.onUnitSphere(x,meanDirection.count) else { return -.infinity }
        let delta = x.indices.map { x[$0] - meanDirection[$0] }
        return logPeak - 0.5 * concentration * VectorMath.dot(delta,delta)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        if concentration == 0 { return try SphereMath.direction(meanDirection.count,using: &rng) }
        // Wood 拒絕法。以 b 與 z 改寫接受條件，避免集中度大時兩個接近 1 的量相減。
        let m = Double(meanDirection.count - 1), twice = 2 * concentration
        let b = m / (hypot(twice,m) + twice)
        for _ in 0..<100_000 {
            let z = try rng.beta(alpha: m / 2, beta: m / 2)
            let u = 1 - z, v = b * z, total = u + v
            let shift = twice * b * (1 - 2 * z) / ((1 + b) * total)
            let accept = shift + m * log((1 + b) / (2 * total))
            if log(rng.uniform()) <= accept {
                return try axis.sample(projection: (u - v) / total, tangent: 2 * sqrt(u * v) / total, using: &rng)
            }
        }
        throw ProbabilityError.didNotConverge("von Mises–Fisher 拒絕抽樣")
    }
}

/// 球面冪次分配，密度與 (1 + μᵀx)ᵏ 成正比。
public struct PowerSphericalDistribution: VectorLaw {
    public let concentration: Double
    public var meanDirection: [Double] { axis.direction }
    public var mean: [Double] { axis.mean }
    public var covariance: [[Double]] { axis.covariance }
    private let axis: PolarAxis
    private let logPeak: Double

    public init(meanDirection mu: [Double], concentration k: Double) throws {
        try PolarAxis.validate(mu,k)
        concentration = k
        let b = Double(mu.count - 1) / 2, a = b + k, s = a + b
        logPeak = -SphereMath.logArea(mu.count) + DistributionFunctions.logBetaNormalizer(a,b)
                  - DistributionFunctions.logBetaNormalizer(b,b)
        axis = PolarAxis(direction: try SphereMath.normalize(mu), projectionMean: k / s,
                         parallel: 4 * (a / s) * (b / s) / (s + 1), perpendicular: 2 * (a / s) / (s + 1))
    }

    public func logDensity(at x: [Double]) throws -> Double {
        guard try SphereMath.onUnitSphere(x,meanDirection.count) else { return -.infinity }
        if concentration == 0 { return logPeak }
        let aligned = VectorMath.dot(x,meanDirection) >= 0
        let delta = x.indices.map { aligned ? x[$0] - meanDirection[$0] : x[$0] + meanDirection[$0] }
        let z = 0.25 * VectorMath.dot(delta,delta)
        return logPeak + concentration * (aligned ? log1p(-z) : log(z))
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let b = Double(meanDirection.count - 1) / 2
        let ratio = try rng.logUnitGamma(b + concentration) - rng.logUnitGamma(b)
        let p = RandomMath.logistic(ratio), q = RandomMath.logistic(-ratio)
        return try axis.sample(projection: p - q, tangent: 2 * sqrt(p * q), using: &rng)
    }
}
