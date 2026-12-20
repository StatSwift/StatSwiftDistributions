import Foundation
import StatSwiftDistributions
import Testing

@Test("附錄 A.1 多元常態的中心、共變異數及重播符合指定矩陣")
func multivariateNormalSampling() throws {
    var rng = SimulationRNG(seed: 501), replay = rng
    let mean = [1.0, -2.0], covariance = [[4.0, 1.5], [1.5, 2.0]]
    let sampler = try EllipticalSampler(location: mean, scale: covariance)
    let first = try sampler.normal(using: &rng)
    #expect(try replay.multivariateNormal(mean: mean, covariance: covariance) == first)
    var xx = 0.0, xy = 0.0
    try checkSample(threshold: -2, probability: 0.5, mean: -2, variance: 2) {
        let point = try sampler.normal(using: &rng)
        xx += (point[0] - 1) * (point[0] - 1)
        xy += (point[0] - 1) * (point[1] + 2)
        return point[1]
    }
    #expect(abs(xx / 20_000 - 4) < 0.15)
    #expect(abs(xy / 20_000 - 1.5) < 0.09)
    let extreme = try rng.multivariateNormal(mean: [0, 0], covariance: [[1e-300, 0.2], [0.2, 1e300]])
    #expect(extreme.allSatisfy { $0.isFinite && $0 != 0 })
}

@Test("附錄 A.4 多元 t 分量共用卡方尺度，單位尺度矩陣的平方半徑除以維度為 F")
func multivariateStudentSampling() throws {
    var rng = SimulationRNG(seed: 504), replay = rng
    let location = [3.0, -2]
    let scale = [[1.0, 0.0], [0.0, 1.0]]
    let sampler = try EllipticalSampler(location: location, scale: scale)
    let first = try sampler.studentT(degreesOfFreedom: 5, using: &rng)
    #expect(try replay.multivariateStudentT(degreesOfFreedom: 5, location: location, scale: scale) == first)
    var cross = 0.0
    try checkSample(count: 40_000, threshold: 1, probability: 1 - pow(5.0 / 7, 2.5)) {
        let x = try sampler.studentT(degreesOfFreedom: 5, using: &rng)
        let a = x[0] - 3, b = x[1] + 2
        cross += a * b
        return (a * a + b * b) / 2
    }
    #expect(abs(cross / 40_000) < 0.08)
    try checkSample(threshold: 3, probability: 0.5, mean: 3, variance: 1.2) {
        try sampler.studentT(degreesOfFreedom: 12, using: &rng)[0]
    }
}

@Test("多元亂數拒絕非對稱、半正定、非有限及維度不符的輸入")
func ellipticalParameterErrors() throws {
    #expect(throws: RandomGenerationError.invalidDimension) { try EllipticalSampler(location: [], scale: []) }
    #expect(throws: RandomGenerationError.invalidDimension) {
        try EllipticalSampler(location: [0, 0], scale: [[1, 0], [0]])
    }
    #expect(throws: RandomGenerationError.invalidLocation) { try EllipticalSampler(location: [.nan], scale: [[1]]) }
    for matrix: [[Double]] in [
        [[1, 1], [1, 1]], [[1, 2], [2, 1]], [[1, 0.4], [0.5, 1]],
        [[0, 0], [0, 1]], [[1, 0], [0, .infinity]], [[1e-20, 1e-21], [0, 1e-20]]
    ] {
        #expect(throws: RandomGenerationError.invalidMatrix) { try EllipticalSampler(location: [0, 0], scale: matrix) }
    }
}

@Test("對角線平方根的捨入不得把奇異矩陣誤認為正定")
func singularMatrixRoundoff() {
    for matrix: [[Double]] in [
        [[2, 2], [2, 2]],
        [[2, 1, 1], [1, 2, -1], [1, -1, 2]]
    ] {
        #expect(throws: RandomGenerationError.invalidMatrix) {
            try EllipticalSampler(location: Array(repeating: 0, count: matrix.count), scale: matrix)
        }
    }
}
