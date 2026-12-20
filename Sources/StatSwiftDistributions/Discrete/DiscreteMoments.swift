import Foundation

extension DiscreteDistribution {
    public func moments() throws -> DistributionMoments {
        _ = try bounds()
        switch self {
        case .geometric(let p): return try .init((1 - p) / p, (1 - p) / p / p)
        case .betaNegativeBinomial(let r, let a, let b):
            guard a > 1 else { return try .init(nil, nil) }
            let mean = Double(r) * (b / (a - 1))
            let variance = mean * (1 + b / (a - 1)) * ((a + Double(r) - 1) / (a - 2))
            return try .init(mean, a > 2 ? variance : nil)
        case .logarithmicSeries(let p):
            let l = -log1p(-p), mean = (p / l) / (1 - p)
            let delta = p < 1e-12 ? p / 2 : ProbabilityMath.logRemainder(-p) / l
            return try .init(mean, mean * delta / (1 - p))
        case .yuleSimon(let s):
            guard s > 1 else { return try .init(nil, nil) }
            let mean = s / (s - 1)
            return try .init(mean, s > 2 ? mean * mean / (s - 2) : nil)
        case .sibuya(let s): return s == 1 ? try .init(1, 0) : try .init(nil, nil)
        case .gaussKuzmin: return try .init(nil, nil)
        case .zeta(let s, let offset):
            guard s > 2 else { return try .init(nil, nil) }
            let sums = DiscreteSeries.powerSums(s, 1 + offset, order: s > 3 ? 2 : 1)
            let shift = sums.first / sums.z
            return try .init(1 + shift, s > 3 ? sums.second / sums.z - shift * shift : nil)
        case .discreteLaplace(let m, let r, let left):
            let l = left ?? r
            let mean = Double(m) + (r - l) / ((1 - l) * (1 - r))
            let variance = r / (1 - r) / (1 - r) + l / (1 - l) / (1 - l)
            return try .init(mean, variance)
        case .discreteLomax(let shape, let scale):
            guard shape > 1 else { return try .init(nil, nil) }
            let sums = DiscreteSeries.powerSums(shape, 1 + scale, order: shape > 2 ? 1 : 0)
            let weight = exp(-shape * ProbabilityMath.softplus(-log(scale)))
            let mean = weight * sums.z
            return try .init(mean, shape > 2 ? weight * (2 * sums.first + sums.z) - mean * mean : nil)
        case .discreteWeibull, .discreteLogistic, .discreteLogNormal:
            return try roundedMoments()
        }
    }

    /// 以中位數為中心，使用 E[N²] = Σ(2j−1)P(N≥j) 分別加總左右兩側。
    /// 這三種分配在兩側的 S(2j)/S(j) 皆隨 j 遞減，可用等比級數界定剩餘的倍增區段。
    private func roundedMoments() throws -> DistributionMoments {
        let center = try quantile(0.5)
        var shift = CompensatedSum(), second = CompensatedSum()
        func sides(_ j: Int) throws -> (Double, Double) {
            try (tails(at: center - j).lower, tails(at: center + j - 1).upper)
        }
        for j in 1...DiscreteMath.maxTerms {
            if j & 1023 == 0 { try Task.checkCancellation() }
            let (l, r) = try sides(j)
            if j > 1 && j.nonzeroBitCount == 1 {
                let (l2, r2) = try sides(2 * j)
                let ratio = 4 * max(l == 0 ? 0 : l2 / l, r == 0 ? 0 : r2 / r)
                let bound = 4 * Double(j * j) * (l + r)
                if ratio < 1 && bound <= Double.ulpOfOne * second.value * (1 - ratio) {
                    return try .init(Double(center) + shift.value, second.value - shift.value * shift.value)
                }
            }
            shift.add(r - l)
            second.add(Double(2 * j - 1) * (l + r))
        }
        throw ProbabilityError.didNotConverge("取整分配的動差")
    }
}
