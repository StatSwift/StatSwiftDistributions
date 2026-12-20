import Foundation

/// 正值積分。先扣除峰值的對數，再從峰值向兩端以倍增步幅分段積分。
enum StatisticIntegral {
    // 7 點 Gauss 與 15 點 Kronrod 公式共用節點，負半軸的節點由對稱性得到。
    private static let nodes: [(Double, Double, Double)] = [
        (0.9914553711208126, 0.022935322010529225, 0),
        (0.9491079123427585, 0.06309209262997855, 0.1294849661688697),
        (0.8648644233597691, 0.10479001032225018, 0),
        (0.7415311855993945, 0.14065325971552592, 0.27970539148927667),
        (0.5860872354676911, 0.1690047266392679, 0),
        (0.4058451513773972, 0.1903505780647854, 0.38183005050511894),
        (0.20778495500789848, 0.20443294007529889, 0)
    ]

    static func integrate(
        _ l: Double, _ r: Double, tolerance: Double, remaining: inout Int,
        depth: Int = 0, _ f: (Double) throws -> Double
    ) throws -> Double {
        remaining -= 1
        guard remaining >= 0, depth <= 30 else { throw ProbabilityError.didNotConverge("Gauss–Kronrod 積分") }
        if remaining & 255 == 0 { try Task.checkCancellation() }
        let center = (l + r) / 2, width = (r - l) / 2
        let central = try f(center)
        var kronrod = central * 0.20948214108472783
        var gauss = central * 0.4179591836734694
        for (node, k, g) in nodes {
            let offset = width * node
            let total = try f(center + offset) + f(center - offset)
            kronrod += k * total
            gauss += g * total
        }
        guard kronrod.isFinite else { throw ProbabilityError.numerical("Gauss–Kronrod 積分") }
        if abs(kronrod - gauss) * width <= tolerance { return kronrod * width }
        let a = try integrate(l, center, tolerance: tolerance / 2, remaining: &remaining, depth: depth + 1, f)
        let b = try integrate(center, r, tolerance: tolerance / 2, remaining: &remaining, depth: depth + 1, f)
        return a + b
    }

    enum Domain { case both, symmetric, upper, lower }

    static func logIntegral(
        center: Double, width: Double, tolerance: Double = 2e-13, domain: Domain = .both,
        logFunction: (Double) throws -> Double
    ) throws -> Double {
        let peak = try logFunction(center)
        guard peak.isFinite, width.isFinite, width > 0 else { throw ProbabilityError.numerical("積分峰值或寬度") }
        var remaining = 8_192
        func side(_ sign: Double) throws -> Double {
            var step = width * sign
            for _ in 0..<80 {
                if try logFunction(center + step) >= peak - 4 { break }
                step /= 2
            }
            guard center + step != center else { throw ProbabilityError.numerical("積分節點間距") }
            func scaled(_ v: Double) throws -> Double { exp(try logFunction(center.addingProduct(step, v)) - peak) }
            var previous = 0.0, end = 1.0
            var sum = CompensatedSum()
            for _ in 0..<96 {
                let accuracy = max(tolerance, 8 * peak.ulp) * max(1, sum.value)
                let part = try integrate(previous, end, tolerance: accuracy, remaining: &remaining, scaled)
                sum.add(part)
                // 同時檢查最後一段和下一段起點，避免靠近峰值的單一節點左右不對稱。
                if previous > 0 && part < 2e-16 * sum.value {
                    let edge = try scaled(end)
                    if edge * end < 2e-16 * sum.value { return log(abs(step)) + log(sum.value) }
                }
                previous = end
                end *= 2
            }
            throw ProbabilityError.didNotConverge("無窮區間積分")
        }
        switch domain {
        case .both: return try peak + ProbabilityMath.logAdd(side(1), side(-1))
        case .symmetric: return try peak + side(1) + log(2.0)
        case .upper: return try peak + side(1)
        case .lower: return try peak + side(-1)
        }
    }
}

/// S = √(V/ν)，V 服從中央卡方。積分變數 u = log S，動差則使用 S 的倒數。
struct StudentScale {
    let df: Double
    private let constant: Double

    init(_ df: Double) {
        self.df = df
        let shape = df / 2
        constant = log(2.0) + ProbabilityMath.gammaFront(shape, z: shape, logZ: log(shape))
    }

    func logWeight(_ u: Double) -> Double {
        if abs(u) < 0.25 {
            return constant - (df / 2) * ProbabilityMath.logRemainder(expm1(2 * u))
        }
        return constant - (df / 2) * (expm1(2 * u) - 2 * u)
    }

    /// 以 log Γ 的餘項重排大自由度的比值，讓小變異數保留有效位數。
    private func logInverseMean() -> Double {
        let y = (df - 1) / 2
        if y < 10 {
            return 0.5 * (log(df / 2) - log(Double.pi)) - DistributionFunctions.logBetaNormalizer(y, 0.5)
        }
        let h = 0.5 / y
        return 0.5 * log1p(h) + y * ProbabilityMath.logRemainder(h)
            + ProbabilityMath.correction(y) - ProbabilityMath.correction(y + 0.5)
    }

    func moments(numeratorMean: Double, numeratorVariance: Double) throws -> DistributionMoments {
        guard df > 1 else { return try .init(nil, nil) }
        let logMean = logInverseMean()
        let mean = numeratorMean * exp(logMean)
        guard df > 2 else { return try .init(mean, nil) }
        let second = df / (df - 2)
        let variance = -second * expm1(2 * logMean - log1p(2 / (df - 2)))
        return try .init(mean, numeratorVariance * second + numeratorMean * (numeratorMean * variance))
    }
}
