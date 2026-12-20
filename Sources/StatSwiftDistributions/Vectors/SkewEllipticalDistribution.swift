import Foundation

struct AffineVector: Sendable {
    let location: [Double]
    let scale: [[Double]]
    let factor: TriangularFactor

    init(_ location: [Double], _ scale: [[Double]]) throws {
        guard location.count == scale.count, location.allSatisfy(\.isFinite) else {
            throw ProbabilityError.invalidParameter("位置向量")
        }
        factor = try TriangularFactor(positiveDefinite: scale)
        self.location = location
        self.scale = scale
    }

    func whiten(_ x: [Double]) throws -> [Double] {
        try VectorMath.check(x,count: location.count)
        return try factor.solve(x.indices.map { [x[$0] - location[$0]] }).map { $0[0] }
    }

    func transform(_ z: [Double], multiplier: Double) throws -> [Double] {
        let y = try factor.multiply(z.map { [$0] })
        return try location.indices.map { try VectorMath.finite(location[$0].addingProduct(multiplier,y[$0][0])) }
    }
}

/// Azzalini–Capitanio 的多元偏態常態與偏態 t。偏態係數作用在逐座標標準化後的觀測值。
public struct SkewEllipticalDistribution: VectorLaw {
    public let slant: [Double]
    public var location: [Double] { base.location }
    public var scale: [[Double]] { base.scale }
    public var degreesOfFreedom: Double? { base.degreesOfFreedom }
    private let base: EllipticalDistribution
    private let affine: AffineVector
    private let coefficients: [Double]
    private let shift: [Double]?

    public static func normal(location: [Double], scale: [[Double]], slant: [Double]) throws -> Self {
        try Self(base: .normal(mean: location, covariance: scale),slant: slant)
    }

    public static func studentT(degreesOfFreedom n: Double, location: [Double],
                                scale: [[Double]], slant: [Double]) throws -> Self {
        try Self(base: .studentT(degreesOfFreedom: n, location: location, scale: scale),slant: slant)
    }

    private init(base: EllipticalDistribution, slant: [Double]) throws {
        guard slant.count == base.dimension, slant.allSatisfy(\.isFinite) else {
            throw ProbabilityError.invalidParameter("偏態係數")
        }
        let transform = try AffineVector(base.location,base.scale)
        let l = transform.factor.lower
        // 若 Ω = LLᵀ、D 為各尺度的平方根，αᵀD⁻¹L 即白化後的選擇係數。
        let w = try slant.indices.map { j in
            try VectorMath.finite(compensatedSum((j..<slant.count).lazy.map { i in
                slant[i] * (l[i][j] / sqrt(base.scale[i][i]))
            }))
        }
        let norm = try VectorMath.finite(hypot(1,SphereMath.length(w)))
        let delta = try transform.factor.multiply(w.map { [$0 / norm] }).map { $0[0] }
        if let n = base.degreesOfFreedom {
            if n > 1 {
                let logShift = 0.5 * (log(n) - log(Double.pi)) - VectorMath.gammaIncrement((n-1)/2, by: 0.5)
                shift = delta.map { $0 * exp(logShift) }
            } else { shift = nil }
        } else {
            shift = delta.map { $0 * sqrt(2 / Double.pi) }
        }
        self.slant = slant
        self.base = base
        affine = transform
        coefficients = w
    }

    public var mean: [Double]? {
        guard let shift else { return nil }
        return location.indices.map { location[$0] + shift[$0] }
    }

    public var covariance: [[Double]]? {
        guard let shift, let c = base.covariance else { return nil }
        return c.indices.map { i in c.indices.map { j in c[i][j].addingProduct(-shift[i],shift[j]) } }
    }

    public func logDensity(at x: [Double]) throws -> Double {
        let z = try affine.whiten(x)
        let selection: Double
        if let n = degreesOfFreedom {
            let degrees = n + Double(z.count)
            let root = hypot(sqrt(n),SphereMath.length(z))
            let a = VectorMath.dot(coefficients,z.map { $0 / root }) * sqrt(degrees)
            selection = try ContinuousDistribution.studentT(degreesOfFreedom: degrees).tails(at: a).logLower
        } else {
            selection = try ProbabilityMath.normalTails(VectorMath.dot(coefficients,z)).logLower
        }
        return try VectorMath.logValue(log(2.0) + base.logDensity(at: x) + selection)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let z = coefficients.map { _ in rng.standardNormal() }
        let test = try VectorMath.finite(VectorMath.dot(coefficients,z))
        var multiplier = rng.standardNormal() <= test ? 1.0 : -1.0
        if let n = degreesOfFreedom { multiplier *= try rng.studentScale(n) }
        return try affine.transform(z,multiplier: multiplier)
    }
}
