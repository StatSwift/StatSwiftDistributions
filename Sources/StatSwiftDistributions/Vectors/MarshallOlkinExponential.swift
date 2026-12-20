import Foundation

/// Marshall–Olkin 二元指數分配。參考測度為平面面積加上 t ↦ (t,t) 所誘導的 dt。
public struct MarshallOlkinExponentialDistribution: VectorLaw {
    public let firstRate: Double
    public let secondRate: Double
    public let sharedRate: Double

    public init(firstRate a: Double, secondRate b: Double, sharedRate c: Double) throws {
        guard a >= 0, b >= 0, c >= 0 else { throw ProbabilityError.invalidParameter("個別或共同衝擊率") }
        try ProbabilityMath.positive(a+c,b+c,a+b+c)
        firstRate = a
        secondRate = b
        sharedRate = c
    }

    public var tieProbability: Double { sharedRate / (firstRate + secondRate + sharedRate) }
    public var mean: [Double] { [1 / (firstRate + sharedRate),1 / (secondRate + sharedRate)] }
    public var covariance: [[Double]] {
        let m = mean, cross = tieProbability * m[0] * m[1]
        return [[m[0]*m[0],cross],[cross,m[1]*m[1]]]
    }

    private func logSurvival(_ a: Double, _ b: Double) -> Double {
        -firstRate * a - secondRate * b - sharedRate * max(a,b)
    }

    /// P(X₁ > x₁, X₂ > x₂)。
    public func survival(_ x: [Double]) throws -> Double {
        try VectorMath.check(x,count: 2)
        return exp(logSurvival(max(0,x[0]),max(0,x[1])))
    }

    public func cdf(_ x: [Double]) throws -> Double {
        try VectorMath.check(x,count: 2)
        let a = x[0], b = x[1]
        guard a > 0, b > 0 else { return 0 }
        let p = -expm1(-(firstRate + sharedRate) * a)
        let q = -expm1(-(secondRate + sharedRate) * b)
        return min(p,q,p*q - exp(logSurvival(a,b)) * expm1(-sharedRate * min(a,b)))
    }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x,count: 2)
        let a = x[0], b = x[1]
        guard a >= 0, b >= 0 else { return -.infinity }
        let s = logSurvival(a,b)
        if a == b { return log(sharedRate) + s }
        if a < b { return log(firstRate) + log(secondRate + sharedRate) + s }
        return log(secondRate) + log(firstRate + sharedRate) + s
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let common = sharedRate == 0 ? Double.infinity : try rng.exponential(rate: sharedRate)
        let first = firstRate == 0 ? Double.infinity : try rng.exponential(rate: firstRate)
        let second = secondRate == 0 ? Double.infinity : try rng.exponential(rate: secondRate)
        return [min(first,common),min(second,common)]
    }
}
