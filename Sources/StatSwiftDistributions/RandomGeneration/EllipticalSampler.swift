import Foundation

/// 附錄 A.1、A.4。固定位置與正定尺度矩陣，重複抽樣時共用 Cholesky 分解。
public struct EllipticalSampler: Sendable {
    public let location: [Double]
    let lower: [[Double]]

    public init(location: [Double], scale: [[Double]]) throws {
        let n = location.count
        guard n > 0, scale.count == n, scale.allSatisfy({ $0.count == n }) else {
            throw RandomGenerationError.invalidDimension
        }
        guard location.allSatisfy(\.isFinite) else { throw RandomGenerationError.invalidLocation }
        guard scale.indices.allSatisfy({ scale[$0][$0].isFinite && scale[$0][$0] > 0 }) else {
            throw RandomGenerationError.invalidMatrix
        }
        // 先分解相關矩陣，最後才還原各列的尺度。
        let scales = scale.indices.map { sqrt(scale[$0][$0]) }
        var rows = [[Double]]()
        for i in 0..<n {
            var row = [Double]()
            for j in 0...i {
                guard scale[i][j].isFinite, scale[i][j] == scale[j][i] else {
                    throw RandomGenerationError.invalidMatrix
                }
                var value = i == j ? 1 : (scale[i][j] / scales[i]) / scales[j]
                for k in 0..<j {
                    let other = i == j ? row[k] : rows[j][k]
                    value = value.addingProduct(-row[k], other)
                }
                // 分解的捨入誤差可能把零樞紐變成微小正數，無法判定正定性時拒絕抽樣。
                let uncertainty = 8 * Double(j + 1) * Double.ulpOfOne
                guard value.isFinite, i != j || value > uncertainty else { throw RandomGenerationError.invalidMatrix }
                row.append(i == j ? sqrt(value) : value / rows[j][j])
            }
            rows.append(row)
        }
        self.location = location
        lower = rows.indices.map { i in rows[i].map { $0 * scales[i] } }
    }

    public func normal(using rng: inout SimulationRNG) throws -> [Double] {
        try sample(multiplier: 1, using: &rng)
    }

    /// 所有維度共用一個逆卡方平方根。自由度 ν > 2 時，共變異數為 ν/(ν−2) 倍的尺度矩陣。
    public func studentT(degreesOfFreedom nu: Double, using rng: inout SimulationRNG) throws -> [Double] {
        let multiplier = try rng.studentScale(nu)
        return try sample(multiplier: multiplier, using: &rng)
    }

    private func sample(multiplier: Double, using rng: inout SimulationRNG) throws -> [Double] {
        var normals = [Double]()
        normals.reserveCapacity(location.count)
        while normals.count < location.count {
            let pair = rng.boxMullerPair()
            normals.append(pair.0)
            if normals.count < location.count { normals.append(pair.1) }
        }
        return try location.indices.map { i in
            var dot = 0.0
            for k in 0...i { dot = dot.addingProduct(lower[i][k], normals[k]) }
            return try RandomMath.finite(location[i].addingProduct(dot, multiplier))
        }
    }
}

extension SimulationRNG {
    public mutating func multivariateNormal(mean: [Double], covariance: [[Double]]) throws -> [Double] {
        try EllipticalSampler(location: mean, scale: covariance).normal(using: &self)
    }

    public mutating func multivariateStudentT(
        degreesOfFreedom: Double, location: [Double], scale: [[Double]]
    ) throws -> [Double] {
        try EllipticalSampler(location: location, scale: scale).studentT(degreesOfFreedom: degreesOfFreedom, using: &self)
    }
}
