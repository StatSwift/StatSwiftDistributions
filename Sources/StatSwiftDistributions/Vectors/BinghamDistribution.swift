import Foundation

/// Bingham 軸向分配。每列為一條正交單位軸，密度與 exp(Σ λᵢ (uᵢᵀx)²) 成正比。
public struct BinghamDistribution: VectorLaw {
    public let concentrations: [Double]
    public let axes: [[Double]]
    public var dimension: Int { concentrations.count }
    public var mean: [Double] { [Double](repeating: 0, count: dimension) }
    private let penalties: [Double]
    private let variances: [Double]
    private let logPeak: Double
    private let envelope: Double
    private let scales: [Double]

    public init(concentrations lambda: [Double], axes: [[Double]]? = nil) throws {
        let d = lambda.count
        guard (2...512).contains(d), lambda.allSatisfy(\.isFinite),
              let lo = lambda.min(), let hi = lambda.max(), hi - lo <= 500 else {
            throw ProbabilityError.invalidParameter("Bingham 維度、集中度或集中度全距")
        }
        if let axes {
            guard axes.count == d, axes.allSatisfy({ $0.count == d && $0.allSatisfy(\.isFinite) }) else {
                throw ProbabilityError.invalidParameter("Bingham 軸向矩陣")
            }
            for i in axes.indices {
                for j in 0...i {
                    let target = i == j ? 1.0 : 0
                    guard abs(VectorMath.dot(axes[i],axes[j]) - target) <= 1e-12 else {
                        throw ProbabilityError.invalidParameter("Bingham 正交單位軸")
                    }
                }
            }
        }
        self.axes = axes ?? VectorMath.diagonal(d)
        concentrations = lambda
        let a = lambda.map { hi - $0 }
        penalties = a
        let (logZ,v) = try Self.series(lambda.map { $0 - lo },spread: hi - lo)
        variances = v
        logPeak = (hi - lo) - logZ - SphereMath.logArea(d)
        // Kent、Ganeiber 與 Mardia 的角中央高斯包絡，令 Σ 1/(b+2aᵢ) = 1。
        var lower = 1.0, upper = Double(d)
        for _ in 0..<60 {
            let mid = (lower + upper) / 2
            if compensatedSum(a.lazy.map { 1 / (mid + 2 * $0) }) > 1 { lower = mid }
            else { upper = mid }
        }
        envelope = upper
        scales = a.map { 1 / sqrt(upper + 2 * $0) }
    }

    /// 均勻方向的平方座標服從 Dirichlet(½,…,½)。展開 ∏(1−λᵢt)⁻¹ᐟ²，
    /// 將第 n 項除以 (d/2) 的 n 階上升階乘，同步計算各軸二階動差的分子。
    private static func series(_ a: [Double], spread: Double) throws -> (Double,[Double]) {
        let d = Double(a.count)
        var partial = [Double](repeating: 1, count: a.count)
        var moments = [CompensatedSum](repeating: CompensatedSum(1 / d), count: a.count)
        var total = CompensatedSum(1)
        for n in 1...2_000 {
            let k = Double(n), divisor = d / 2 + k - 1
            let term = VectorMath.dot(a,partial) / (2 * k * divisor)
            total.add(term)
            for i in a.indices {
                partial[i] = term + a[i] * partial[i] / divisor
                moments[i].add(partial[i] / (d + 2 * k))
            }
            if k > spread && term <= 0.01 * Double.ulpOfOne * total.value {
                return (log(total.value),moments.map { $0.value / total.value })
            }
        }
        throw ProbabilityError.didNotConverge("Bingham 正規化")
    }

    public var covariance: [[Double]] {
        var result = VectorMath.diagonal(dimension,0)
        for i in axes.indices {
            for j in 0...i {
                let value = compensatedSum(axes.indices.lazy.map { variances[$0] * axes[$0][i] * axes[$0][j] })
                result[i][j] = value
                result[j][i] = value
            }
        }
        return result
    }

    public func logDensity(at x: [Double]) throws -> Double {
        guard try SphereMath.onUnitSphere(x,dimension) else { return -.infinity }
        let squares = axes.map { axis in
            let projection = VectorMath.dot(axis,x)
            return projection * projection
        }
        return logPeak - VectorMath.dot(penalties,squares)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let d = Double(dimension)
        for _ in 0..<100_000 {
            let y = try SphereMath.normalize(scales.map { $0 * rng.standardNormal() })
            let energy = VectorMath.dot(penalties,y.map { $0 * $0 })
            let delta = (envelope + 2 * energy - d) / d
            if log(rng.uniform()) <= -0.5 * d * ProbabilityMath.logRemainder(delta) {
                return axes.indices.map { j in compensatedSum(axes.indices.lazy.map { axes[$0][j] * y[$0] }) }
            }
        }
        throw ProbabilityError.didNotConverge("Bingham 拒絕抽樣")
    }
}
