import Foundation
import StatSwiftDistributions
import Testing

@Test("廣義反函數回傳跳躍點，有限區間沒有涵蓋目標機率時會報錯")
func inverseTransformMethods() throws {
    let x = try SimulationRNG.generalizedInverse(probability: 0.3, lower: -1, upper: 2) { x in
        x < 0.25 ? 0 : x < 1 ? 0.3 : 1
    }
    #expect(x == 0.25)
    var rng = SimulationRNG(seed: 203), replay = rng
    let u = replay.uniform()
    #expect(try rng.inverseTransform { sqrt($0) } == sqrt(u))
    let v = replay.uniform()
    let y = try rng.inverseTransform(lower: 0, upper: 1) { $0 * $0 }
    #expect(abs(y - sqrt(v)) <= 2 * sqrt(v).ulp)
    let z = try SimulationRNG.generalizedInverse(
        probability: 0.1, lower: -.greatestFiniteMagnitude, upper: .greatestFiniteMagnitude
    ) { $0 < 0 ? 0 : 1 }
    #expect(z == 0)
    #expect(throws: RandomGenerationError.unbracketedProbability) {
        try SimulationRNG.generalizedInverse(probability: 0.99, lower: 0, upper: 1) { $0 / 2 }
    }
    #expect(throws: RandomGenerationError.invalidCDF) {
        try SimulationRNG.generalizedInverse(probability: 0.4, lower: 0, upper: 1) { _ in .nan }
    }
    #expect(throws: RandomGenerationError.attemptLimitExceeded(1)) {
        try SimulationRNG.generalizedInverse(probability: 0.35, lower: 0, upper: 1, maxIterations: 1) { $0 }
    }
    #expect(throws: SimulationError.numericalOverflow) { try rng.inverseTransform { _ in .infinity } }
}

@Test("離散反函數跳過零權重，支援極端尺度、有限與連續混合")
func discreteAndMixtureSampling() throws {
    let sampler = try DiscreteSampler(weights: [0, .greatestFiniteMagnitude, 0, .greatestFiniteMagnitude, 0])
    #expect(try sampler.quantile(0.5) == 1)
    #expect(try sampler.quantile(0.5.nextUp) == 3)
    #expect(try sampler.quantile(1) == 3)
    var rng = SimulationRNG(seed: 42)
    checkSample(threshold: 2, probability: 0.5, mean: 2, variance: 1) {
        Double(sampler.sample(using: &rng))
    }
    try checkSample(threshold: 0, probability: 0.25, mean: 0.75, variance: 0.1875) {
        try rng.mixture(weights: [1, 3]) { index, _ in Double(index) }
    }
    try checkSample(threshold: 0, probability: 0.5, mean: 0, variance: 2) {
        try rng.mixture(latent: { $0.standardNormal() }) { mean, rng in
            try rng.normal(mean: mean, standardDeviation: 1)
        }
    }
    for weights: [Double] in [[], [0, 0], [-1], [.nan], [.infinity]] {
        #expect(throws: RandomGenerationError.invalidWeights) { try DiscreteSampler(weights: weights) }
    }
    #expect(throws: SimulationError.invalidProbability) { try sampler.quantile(0) }
}

@Test("梯形面積混合能準確抽取分段線性密度，涵蓋斜率正負、零與零面積")
func piecewiseLinearSampling() throws {
    let density = try PiecewiseLinearDensity(knots: [0, 1, 2, 3, 4], heights: [0, 0, 2, 2, 0])
    var rng = SimulationRNG(seed: 85)
    checkSample(threshold: 1.5, probability: 0.0625, mean: 2.5, variance: 5.0 / 12) {
        density.sample(using: &rng)
    }
    #expect(throws: SimulationError.invalidBounds) {
        try PiecewiseLinearDensity(knots: [0, 1, 1], heights: [1, 2, 0])
    }
    #expect(throws: RandomGenerationError.invalidWeights) {
        try PiecewiseLinearDensity(knots: [0, 1], heights: [0, 0])
    }
}

@Test("反函數分布以同一組均勻亂數逐筆驗證尺度、速率與尾端")
func namedInverseDistributions() throws {
    var rng = SimulationRNG(seed: 4), replay = rng
    func near(_ value: Double, _ reference: Double) -> Bool {
        abs(value - reference) <= 1e-12 * max(1, abs(reference))
    }
    #expect(try near(rng.uniform(lower: -2, upper: 5), -2 + 7 * replay.uniform()))
    let p = replay.uniform()
    #expect(try near(rng.logistic(location: 1, scale: 3), 1 + 3 * log(p / (1 - p))))
    let q = replay.uniform()
    #expect(try near(rng.laplace(location: 1, scale: 2), 1 + (q < 0.5 ? 2 : -2) * log(2 * min(q, 1 - q))))
    #expect(try near(rng.cauchy(location: -1, scale: 0.2), -1 + 0.2 * tan(.pi * (replay.uniform() - 0.5))))
    #expect(try near(rng.weibull(shape: 2, rate: 3), sqrt(-log(replay.uniform()) / 3)))
    #expect(try near(rng.pareto(shape: 2, minimum: 5), 5 / sqrt(replay.uniform())))
    #expect(try near(rng.gumbel(location: 2, scale: 0.5), 2 - 0.5 * log(-log(replay.uniform()))))
    let sine = sin(0.5 * .pi * replay.uniform())
    #expect(near(rng.arcsine(), sine * sine))
    let r = replay.uniform()
    #expect(try near(rng.burr(shape: 2, coefficient: 3), sqrt(3 * r / (1 - r))))
    #expect(try near(rng.logNormal(logMean: -1, logStandardDeviation: 2), exp(-1 + 2 * replay.standardNormal())))
    #expect(throws: SimulationError.invalidBounds) { try rng.uniform(lower: 1, upper: 1.nextUp) }
    #expect(throws: RandomGenerationError.invalidScale) { try rng.logistic(scale: 0) }
    #expect(throws: RandomGenerationError.invalidLocation) { try rng.gumbel(location: .nan) }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.pareto(shape: -1, minimum: 1) }
    #expect(throws: SimulationError.invalidRate) { try rng.weibull(shape: 1, rate: .infinity) }
    #expect(throws: SimulationError.numericalOverflow) { try rng.logNormal(logMean: 1e10, logStandardDeviation: 1) }
}

@Test("Rényi 表示法保留最後一段指數間距，次序統計量與均勻排序一致")
func uniformOrderStatistics() throws {
    var rng = SimulationRNG(seed: 700)
    for method in [UniformOrderMethod.sorting, .exponentialSpacings] {
        try checkSample(threshold: 0.5, probability: 0.25, mean: 2.0 / 3, variance: 1.0 / 18) {
            try rng.uniformOrderStatistics(count: 2, method: method)[1]
        }
    }
    let spacings = try rng.dirichletBySpacings(counts: [2, 3, 5])
    #expect(spacings.count == 3 && spacings.allSatisfy { $0 > 0 })
    #expect(abs(spacings.reduce(0, +) - 1) < 1e-14)
    #expect(throws: SimulationError.invalidSampleCount) {
        try rng.uniformOrderStatistics(count: .max)
    }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.dirichletBySpacings(counts: [1, 0]) }
}

@Test("反函數在機率 1 應回傳最後一個有正機率的點")
func discreteEndpointPrecision() throws {
    let sampler = try DiscreteSampler(weights: [1, 1e-20, 0])
    #expect(try sampler.quantile(1) == 1)
    let logSampler = try DiscreteSampler(logWeights: [0, -1000, -.infinity])
    #expect(try logSampler.quantile(1) == 1)
}

@Test("有限的極端界限與機率補數仍可正確縮放")
func extremeTransformInputs() throws {
    var rng = SimulationRNG(seed: 838)
    let limit = Double.greatestFiniteMagnitude
    let u = try rng.uniform(lower: -limit, upper: limit)
    #expect(u.isFinite && u > -limit && u < limit)
    let logSampler = try DiscreteSampler(logWeights: [-.infinity, -1_000, -1_000, -.infinity])
    #expect(try logSampler.quantile(0.5) == 1)
    #expect(try logSampler.quantile(0.5.nextUp) == 2)
    #expect(throws: SimulationError.nonFiniteProposal(index: 0)) {
        try rng.acceptReject(proposal: { _ in [0.0, Double.nan] }, logEnvelope: { _ in 0 }, logTarget: { _ in 0 })
    }
}
