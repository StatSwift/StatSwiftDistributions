import Foundation

/// Connor–Mosimann 廣義 Dirichlet。每一類取剩餘量的獨立貝他比例，最後一類取得餘額。
public struct GeneralizedDirichletDistribution: VectorLaw {
    public let alpha: [Double]
    public let beta: [Double]
    public var dimension: Int { alpha.count + 1 }

    public init(alpha: [Double], beta: [Double]) throws {
        guard !alpha.isEmpty, alpha.count == beta.count else {
            throw ProbabilityError.invalidParameter("廣義 Dirichlet 形狀個數")
        }
        for i in alpha.indices { try ProbabilityMath.positive(alpha[i], beta[i], alpha[i] + beta[i]) }
        self.alpha = alpha
        self.beta = beta
    }

    public var mean: [Double] {
        var remaining = 1.0, result = [Double]()
        for i in alpha.indices {
            let total = alpha[i] + beta[i]
            result.append(remaining * (alpha[i] / total))
            remaining *= beta[i] / total
        }
        return result + [remaining]
    }

    public var covariance: [[Double]] {
        var c = VectorMath.diagonal(dimension, 0), meanR = 1.0, varianceR = 0.0
        for i in alpha.indices {
            let s = alpha[i] + beta[i], p = alpha[i] / s, q = beta[i] / s
            let conditional = (varianceR + meanR * meanR) * (p * q / (s + 1))
            c[i][i] = conditional + varianceR * p * p
            // 之後每一類只透過剩餘量與 Xᵢ 相關。
            var cross = varianceR * p * q - conditional
            for j in (i+1)..<alpha.count {
                let t = alpha[j] + beta[j]
                c[i][j] = cross * (alpha[j] / t)
                c[j][i] = c[i][j]
                cross *= beta[j] / t
            }
            c[i][alpha.count] = cross
            c[alpha.count][i] = cross
            varianceR = conditional + varianceR * q * q
            meanR *= q
        }
        c[alpha.count][alpha.count] = varianceR
        return c
    }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x, count: dimension)
        guard x.allSatisfy({ $0 > 0 && $0 <= 1 }), abs(compensatedSum(x) - 1) <= 1e-12 else {
            return -.infinity
        }
        var remaining = CompensatedSum(x[alpha.count]), value = CompensatedSum()
        for i in alpha.indices.reversed() {
            let ratio = ProbabilityMath.logRatio(x[i],remaining.value)
            let lp = -ProbabilityMath.softplus(-ratio), lq = -ProbabilityMath.softplus(ratio)
            remaining.add(x[i])
            let front = ProbabilityMath.betaFront(alpha[i], beta[i], logX: lp, logY: lq)
            if front == -.infinity { return -.infinity }
            value.add(front - lp - lq - log(remaining.value))
        }
        return try VectorMath.logValue(value.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        var remaining = 1.0, x = [Double]()
        for i in alpha.indices {
            let ratio = try rng.logUnitGamma(alpha[i]) - rng.logUnitGamma(beta[i])
            x.append(try RandomMath.positive(remaining * RandomMath.logistic(ratio)))
            remaining = try RandomMath.positive(remaining * RandomMath.logistic(-ratio))
        }
        return x + [remaining]
    }
}

/// R 為貝他、P 為獨立 Dirichlet。X = RP 的正座標總和小於 1。
public struct BetaLiouvilleDistribution: VectorLaw {
    public let concentrations: [Double]
    public let radialAlpha: Double
    public let radialBeta: Double
    private let proportions: DirichletDistribution
    private var radialMean: Double { radialAlpha / (radialAlpha + radialBeta) }

    public init(concentrations: [Double], radialAlpha: Double, radialBeta: Double) throws {
        try ProbabilityMath.positive(radialAlpha, radialBeta, radialAlpha + radialBeta)
        proportions = try DirichletDistribution(concentrations: concentrations)
        self.concentrations = concentrations
        self.radialAlpha = radialAlpha
        self.radialBeta = radialBeta
    }

    public var mean: [Double] { proportions.mean.map { $0 * radialMean } }

    public var covariance: [[Double]] {
        let p = proportions.mean, c = proportions.covariance, s = radialAlpha + radialBeta
        let variance = radialMean * (radialBeta / s) / (s + 1)
        let second = variance + radialMean * radialMean
        return p.indices.map { i in p.indices.map { j in second * c[i][j] + variance * p[i] * p[j] } }
    }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x, count: concentrations.count)
        guard x.allSatisfy({ $0 > 0 && $0 < 1 }) else { return -.infinity }
        let r = compensatedSum(x)
        guard r < 1 else { return -.infinity }
        let radial = ContinuousDistribution.beta(alpha: radialAlpha, beta: radialBeta)
        let lp = try radial.logDensity(at: r) + proportions.logDensity(at: x.map { $0 / r })
        return try VectorMath.logValue(lp - Double(x.count - 1) * log(r))
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let r = try rng.beta(alpha: radialAlpha, beta: radialBeta)
        let x = try proportions.sample(using: &rng).map { try RandomMath.positive($0 * r) }
        guard compensatedSum(x) < 1 else { throw ProbabilityError.numerical("貝他 Liouville 徑向比例") }
        return x
    }
}

/// 獨立伽瑪變數除以共用的伽瑪分母。支撐集為正象限。
public struct InvertedDirichletDistribution: VectorLaw {
    public let concentrations: [Double]
    public let denominatorShape: Double
    private let constant: Double
    private let total: Double

    public init(concentrations a: [Double], denominatorShape b: Double) throws {
        guard !a.isEmpty else { throw ProbabilityError.invalidParameter("反 Dirichlet 維度") }
        try ProbabilityMath.positive(b)
        var s = CompensatedSum(b), c = CompensatedSum()
        for shape in a {
            try ProbabilityMath.positive(shape)
            c.add(DistributionFunctions.logBetaNormalizer(s.value, shape))
            s.add(shape)
        }
        concentrations = a
        denominatorShape = b
        constant = try VectorMath.finite(c.value)
        total = try VectorMath.finite(s.value)
    }

    public var mean: [Double]? {
        if denominatorShape <= 1 { return nil }
        return concentrations.map { $0 / (denominatorShape - 1) }
    }

    public var covariance: [[Double]]? {
        guard denominatorShape > 2, let m = mean else { return nil }
        return m.indices.map { i in
            m.indices.map { j in m[i] * (m[j] + (i == j ? 1 : 0)) / (denominatorShape - 2) }
        }
    }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x, count: concentrations.count)
        guard x.allSatisfy({ $0 > 0 }) else { return -.infinity }
        var logSum = 0.0, value = CompensatedSum(constant)
        for i in x.indices {
            let z = log(x[i])
            logSum = ProbabilityMath.logAdd(logSum,z)
            value.add((concentrations[i] - 1) * z)
        }
        return try VectorMath.logValue(value.value - total * logSum)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let logDenominator = try rng.logUnitGamma(denominatorShape)
        return try concentrations.map { try RandomMath.positive(exp(rng.logUnitGamma($0) - logDenominator)) }
    }
}
