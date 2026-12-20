import Foundation

/// 以 0、1 編碼的 Ising 分配，對數權重為 hᵀx + xᵀJx/2。小維度完整列舉配分函數。
public struct BinaryIsingDistribution: IntegerVectorLaw {
    public let fields: [Double]
    public let interactions: [[Double]]
    public let mean: [Double]
    public let covariance: [[Double]]
    private let logMass: [Double]
    private let sampler: DiscreteSampler

    public init(fields h: [Double], interactions j: [[Double]]) throws {
        let d = h.count
        guard (1...18).contains(d), h.allSatisfy(\.isFinite), j.count == d,
              j.allSatisfy({ $0.count == d && $0.allSatisfy(\.isFinite) }) else {
            throw ProbabilityError.invalidParameter("Ising 維度、外場或交互作用矩陣")
        }
        for i in h.indices {
            guard j[i][i] == 0, (0..<i).allSatisfy({ j[i][$0] == j[$0][i] }) else {
                throw ProbabilityError.invalidParameter("Ising 交互作用矩陣須為對稱且對角為零")
            }
        }
        fields = h
        interactions = j
        var logs = [Double](repeating: 0, count: 1 << d), peak = 0.0
        for mask in 1..<logs.count {
            let i = mask.trailingZeroBitCount, rest = mask & (mask-1)
            var value = CompensatedSum(logs[rest])
            value.add(h[i])
            var included = rest
            while included > 0 {
                value.add(j[i][included.trailingZeroBitCount])
                included &= included - 1
            }
            logs[mask] = try VectorMath.finite(value.value)
            peak = max(peak,logs[mask])
        }
        var sums = logs.map { exp($0 - peak) }
        let total = compensatedSum(sums), logTotal = log(total)
        logMass = logs.map { $0 - peak - logTotal }
        sampler = try DiscreteSampler(weights: sums)
        // 每一個子集合累計包含它的所有集合權重，一次取出各階聯合納入機率。
        for i in h.indices {
            let bit = 1 << i
            for mask in sums.indices where mask & bit == 0 { sums[mask] += sums[mask | bit] }
        }
        let m = h.indices.map { min(1,sums[1 << $0] / total) }
        mean = m
        covariance = h.indices.map { i in
            h.indices.map { k in
                if i == k { return m[i] * (1 - m[i]) }
                return sums[(1 << i) | (1 << k)] / total - m[i] * m[k]
            }
        }
    }

    public func logProbability(of x: [Int]) throws -> Double {
        try VectorCountMath.check(x,dimension: fields.count)
        var mask = 0
        for i in x.indices {
            guard x[i] == 0 || x[i] == 1 else { return -.infinity }
            mask |= x[i] << i
        }
        return logMass[mask]
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        let mask = sampler.sample(using: &rng)
        return fields.indices.map { (mask >> $0) & 1 }
    }
}

/// 有限行列式點過程的 L 模型，觀測值是各物件是否納入子集合的 0、1 向量。
public struct DeterminantalPointProcessDistribution: IntegerVectorLaw {
    public let lKernel: [[Double]]
    public let marginalKernel: [[Double]]
    private let logNormalizer: Double

    /// 直接指定正定的 L 矩陣。若 L 為低秩，請改用特徵矩陣。
    public init(lKernel l: [[Double]]) throws {
        let factor = try TriangularFactor(positiveDefinite: l)
        try self.init(l: l,features: factor.lower)
    }

    /// 每一列代表一個物件的特徵，令 L = FFᵀ，允許不同物件的特徵線性相依。
    public init(features f: [[Double]]) throws {
        guard let first = f.first, !first.isEmpty, f.count <= 4096, first.count <= 4096,
              f.allSatisfy({ $0.count == first.count && $0.allSatisfy(\.isFinite) }) else {
            throw ProbabilityError.invalidParameter("點過程特徵矩陣")
        }
        try self.init(l: VectorMath.gram(f),features: f)
    }

    private init(l: [[Double]], features f: [[Double]]) throws {
        let t = VectorMath.transpose(f)
        var s = VectorMath.gram(t)
        for i in s.indices { s[i][i] += 1 }
        guard let factor = try? TriangularFactor(positiveDefinite: s) else {
            throw ProbabilityError.numerical("點過程正規化矩陣")
        }
        // K = F(I+FᵀF)⁻¹Fᵀ，可直接得到一、二階納入機率。
        let k = try VectorMath.gram(VectorMath.transpose(factor.solve(t)))
        guard k.indices.allSatisfy({ k[$0][$0] >= 0 && k[$0][$0] <= 1 + 1e-12 }) else {
            throw ProbabilityError.numerical("點過程邊際核矩陣")
        }
        lKernel = l
        marginalKernel = k
        logNormalizer = 2 * factor.logDeterminant
    }

    public var mean: [Double] { lKernel.indices.map { min(1,marginalKernel[$0][$0]) } }

    public var covariance: [[Double]] {
        let m = mean
        return m.indices.map { i in
            m.indices.map { j in i == j ? m[i] * (1 - m[i]) : -marginalKernel[i][j] * marginalKernel[i][j] }
        }
    }

    public func logProbability(of x: [Int]) throws -> Double {
        try VectorCountMath.check(x,dimension: lKernel.count)
        guard x.allSatisfy({ $0 == 0 || $0 == 1 }) else { return -.infinity }
        let selected = x.indices.filter { x[$0] == 1 }
        if selected.isEmpty { return -logNormalizer }
        let minor = selected.map { i in selected.map { j in lKernel[i][j] } }
        guard let factor = try? TriangularFactor(positiveDefinite: minor) else { return -.infinity }
        return try VectorCountMath.checkedLogMass(2 * factor.logDeterminant - logNormalizer)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        var k = marginalKernel, x = [Int]()
        for i in k.indices {
            let p = k[i][i]
            guard p >= -1e-12 && p <= 1 + 1e-12 else {
                throw ProbabilityError.numerical("點過程條件機率")
            }
            let included = rng.uniform() < p
            x.append(included ? 1 : 0)
            // 納入時以 Kᵢᵢ、排除時以 Kᵢᵢ−1 為樞紐更新剩餘的條件核矩陣。
            let pivot = included ? p : p - 1
            for j in (i+1)..<k.count {
                let multiplier = k[j][i] / pivot
                for h in (i+1)...j {
                    k[j][h] = k[j][h].addingProduct(-multiplier,k[h][i])
                }
            }
        }
        return x
    }
}
