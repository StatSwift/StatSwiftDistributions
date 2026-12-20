import Foundation

/// 保留正權重的原始索引。極小權重即使轉成一般機率會下溢，仍參與對數運算及動差存在性判斷。
struct MixtureWeights: Sendable {
    let logs: [Double]
    let active: [Int]
    let sampler: DiscreteSampler

    init(count: Int, weights: [Double]) throws {
        guard let scale = weights.max(), scale > 0,
              weights.allSatisfy({ $0 >= 0 && $0.isFinite }) else {
            throw ProbabilityError.invalidParameter("非負混合權重")
        }
        try self.init(count: count, logWeights: weights.map {
            let ratio = $0 / scale
            return ratio.isNormal ? log(ratio) : log($0) - log(scale)
        }, original: weights)
    }

    init(count: Int, logWeights: [Double], original: [Double]? = nil) throws {
        guard count == logWeights.count,
              let pivot = logWeights.indices.max(by: { logWeights[$0] < logWeights[$1] }),
              logWeights[pivot].isFinite,
              logWeights.allSatisfy({ $0.isFinite || $0 == -.infinity }) else {
            throw ProbabilityError.invalidParameter("混合成分數或對數權重")
        }
        let indices = logWeights.indices.filter { logWeights[$0].isFinite }
        let shifted = logWeights.map { $0 - logWeights[pivot] }
        guard indices.allSatisfy({ shifted[$0].isFinite }) else {
            throw ProbabilityError.numerical("相對對數權重")
        }
        let rest = compensatedSum(indices.lazy.filter { $0 != pivot }.map { exp(shifted[$0]) })
        let total = log1p(rest)
        // 一般權重直接相除可保留可表示的跳躍點。總和溢位或比率下溢時才依比例計算。
        let rawTotal = original.map { compensatedSum($0) } ?? .infinity
        logs = shifted.indices.map { i in
            if let original, rawTotal.isFinite {
                let p = original[i] / rawTotal
                if p.isNormal && p < 1 { return log(p) }
            }
            return shifted[i] - total
        }
        active = indices
        sampler = try DiscreteSampler(logWeights: shifted)
    }

    func logarithm(_ value: (Int) throws -> Double) throws -> Double {
        var result = -Double.infinity
        for i in active {
            let term = try value(i)
            if term.isNaN { throw ProbabilityError.numerical("混合成分的對數值") }
            result = CompositeProbability.logSum(result, logs[i] + term)
        }
        return result
    }

    func tails(_ value: (Int) throws -> ProbabilityTails) throws -> ProbabilityTails {
        var lower = -Double.infinity, upper = -Double.infinity
        for i in active {
            let t = try value(i)
            lower = ProbabilityMath.logAdd(lower, logs[i] + t.logLower)
            upper = ProbabilityMath.logAdd(upper, logs[i] + t.logUpper)
        }
        // 兩尾均不小時，各自保留直接加總的數值，避免在離散跳躍點多做一次補機率換算。
        if max(lower, upper) < -0.1, abs(ProbabilityMath.logAdd(lower, upper)) <= 4 * Double.ulpOfOne {
            return ProbabilityTails(logLower: lower, logUpper: upper)
        }
        return try CompositeProbability.tails(lower, upper)
    }

    func posterior(_ value: (Int) throws -> Double) throws -> [Double] {
        var terms = logs
        for i in active { terms[i] += try value(i) }
        guard let maximum = terms.max(), maximum.isFinite else {
            throw ProbabilityError.numerical("成分後驗機率的分母")
        }
        let relative = terms.map { exp($0 - maximum) }
        let total = compensatedSum(relative)
        guard total > 0 else { throw ProbabilityError.numerical("成分後驗機率") }
        return relative.map { $0 / total }
    }

    /// 以組內與組間變異數之和避免兩個大數相減。
    func moments(_ value: (Int) throws -> DistributionMoments) throws -> DistributionMoments {
        if active.count == 1 { return try value(active[0]) }
        var means: [Double] = [], within = CompensatedSum(), varianceExists = true
        var total = CompensatedSum()
        func weighted(_ x: Double, _ logWeight: Double) -> Double {
            let w = exp(logWeight)
            if x == 0 || w.isNormal { return w * x }
            let v = exp(logWeight + log(abs(x)))
            return x < 0 ? -v : v
        }
        for i in active {
            let m = try value(i)
            guard let mu = m.mean else { return try .init(nil, nil) }
            means.append(mu)
            total.add(exp(logs[i]))
            if let v = m.variance { within.add(weighted(v, logs[i])) }
            else { varianceExists = false }
        }
        // 先平移再累加，避免兩個極大且相近的平均數在計算組間變異時捨入到同一點。
        var origin = means[0], largest = logs[active[0]]
        for (i, mu) in zip(active, means) where logs[i] > largest {
            origin = mu
            largest = logs[i]
        }
        if means.contains(where: { !($0 - origin).isFinite }) { origin = 0 }
        var average = CompensatedSum()
        for (i, mu) in zip(active, means) { average.add(weighted(mu - origin, logs[i])) }
        let shift = average.value / total.value
        let mean = origin + shift
        if !varianceExists { return try .init(mean, nil) }
        for (i, mu) in zip(active, means) {
            let distance = abs((mu - origin) - shift)
            if distance == 0 { continue }
            let squared = distance * distance
            if squared.isFinite {
                within.add(weighted(squared, logs[i]))
            } else {
                let logDistance = distance.isFinite ? log(distance)
                    : ProbabilityMath.logAdd(log(abs(mu)), log(abs(mean)))
                within.add(exp(logs[i] + 2 * logDistance))
            }
        }
        return try .init(mean, within.value / total.value)
    }
}
