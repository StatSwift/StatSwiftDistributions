import Foundation
import StatSwiftDistributions
import Testing

@Test("A.14 Cheng–Feast 在形狀略大於 1、切換提議及大形狀時符合 Gamma 分布")
func chengFeastGamma() throws {
    var rng = SimulationRNG(seed: 14)
    // R 的 pgamma(shape, shape)。
    for (a, p) in [(1.01, 0.6314865429757607), (1.5, 0.6083748237289111),
                   (2.5, 0.5841198130044921), (2.51, 0.5839526905395431),
                   (4.3, 0.5641678015010817), (11, 0.5401112973063134), (100_000, 0.5004205221103651)] {
        try checkSample(threshold: a / 7, probability: p, mean: a / 7, variance: a / 49, varianceTolerance: 0.12) {
            try rng.gamma(shape: a, rate: 7, method: .chengFeast)
        }
    }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.gamma(shape: 1, method: .chengFeast) }
}

@Test("A.15 Ahrens–Dieter 的兩段提議僅用於形狀不超過 1")
func ahrensDieterGamma() throws {
    var rng = SimulationRNG(seed: 15)
    for (a, p) in [(0.2, 0.764434597502919), (0.7, 0.656589060259504), (1, 0.6321205588285577)] {
        try checkSample(count: 40_000, threshold: a, probability: p,
                        mean: a, variance: a, varianceTolerance: 0.16) {
            try rng.gamma(shape: a, method: .ahrensDieter)
        }
    }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.gamma(shape: 1.1, method: .ahrensDieter) }
}

@Test("Gamma 的指數和、提升形狀、Beta 混合、較厚尾 Gamma 提議與截短混合")
func gammaTransformations() throws {
    var rng = SimulationRNG(seed: 124)
    for method in [GammaGenerationMethod.shapeAugmentation, .betaExponential] {
        try checkSample(threshold: 0.7, probability: 0.656589060259504, mean: 0.7, variance: 0.7,
                        varianceTolerance: 0.14) {
            try rng.gamma(shape: 0.7, method: method)
        }
    }
    try checkSample(threshold: 1, probability: 1 - 3 * exp(-2.0), mean: 1, variance: 0.5) {
        try rng.erlang(shape: 2, rate: 2)
    }
    try checkSample(threshold: 4.3 / 6.2, probability: 0.5641678015010817, mean: 4.3 / 6.2, variance: 4.3 / (6.2 * 6.2)) {
        try rng.gammaByRejection(shape: 4.3, rate: 6.2, proposalShape: 4)
    }
    #expect(throws: RandomGenerationError.invalidEnvelope) {
        try rng.gammaByRejection(shape: 4.3, rate: 6.2, proposalShape: 4, proposalRate: 7)
    }
    for degree in [0, 6] {
        try checkSample(threshold: 0.1, probability: 0.08268475821642833) {
            try rng.rightTruncatedGamma(shape: 4.3, rate: 6.2, upper: 0.2, degree: degree)
        }
    }
    try checkSample(threshold: 1, probability: 1 - exp(-2.0)) {
        try rng.weibullByMixture(shape: 2, rate: 2)
    }
    try checkSample(threshold: 0, probability: 3 * exp(-2.0)) {
        try rng.generalizedGumbel(shape: 2)
    }
}

@Test("不同的 Beta 產生法與 Dirichlet 邊際分布在非對稱參數時相符")
func betaAndDirichletSampling() throws {
    var rng = SimulationRNG(seed: 314)
    for method in [BetaGenerationMethod.gammaRatio, .uniformRejection, .truncatedNormalRejection] {
        try checkSample(threshold: 0.5, probability: 0.8995991876721323, mean: 0.3, variance: 0.021) {
            try rng.beta(alpha: 2.7, beta: 6.3, method: method)
        }
    }
    for method in [BetaGenerationMethod.johnk, .gammaRatio] {
        try checkSample(threshold: 0.5, probability: 0.7606096686017922) {
            try rng.beta(alpha: 0.3, beta: 0.8, method: method)
        }
    }
    for method in [BetaGenerationMethod.orderStatistic, .exponentialSums] {
        try checkSample(threshold: 0.5, probability: 0.6875, mean: 0.4, variance: 0.04) {
            try rng.beta(alpha: 2, beta: 3, method: method)
        }
    }
    var maximumError = 0.0
    try checkSample(threshold: 0.5, probability: 0.6875, mean: 0.4, variance: 0.04) {
        let draw = try rng.dirichlet(concentrations: [2, 0.7, 2.3])
        maximumError = max(maximumError, abs(draw.reduce(0, +) - 1))
        return draw[0]
    }
    #expect(maximumError < 1e-14)
    let extreme = try rng.dirichlet(concentrations: [1e-100, 1e-100, 1e-100])
    #expect(extreme.reduce(0, +) == 1)
    #expect(try rng.beta(alpha: 1, beta: 1, method: .uniformRejection).isFinite)
    #expect(try rng.beta(alpha: 1, beta: 2, method: .truncatedNormalRejection).isFinite)
}

@Test("附錄 A 的卡方、非中央卡方、逆伽瑪與 F 分布會使用正確尺度")
func gammaDerivedDistributions() throws {
    var rng = SimulationRNG(seed: 315)
    try checkSample(threshold: 2, probability: 1 - exp(-1.0), mean: 2, variance: 4) {
        try rng.chiSquared(degreesOfFreedom: 2)
    }
    for method in [NoncentralChiSquaredMethod.normalShift, .poissonMixture] {
        try checkSample(threshold: 5, probability: 0.5934051800831557,
                        mean: 5, variance: 14, varianceTolerance: 0.12) {
            try rng.noncentralChiSquared(degreesOfFreedom: 3, noncentrality: 2, method: method)
        }
    }
    try checkSample(threshold: 1, probability: 0.5418033004857534) {
        try rng.fisherF(numeratorDegreesOfFreedom: 5, denominatorDegreesOfFreedom: 12)
    }
    try checkSample(threshold: 2, probability: 1 - exp(-1.0)) {
        1 / (try rng.inverseGamma(shape: 1, scale: 0.5))
    }
    #expect(try rng.noncentralChiSquared(degreesOfFreedom: 0.5, noncentrality: 1) > 0)
    #expect(try rng.noncentralChiSquared(degreesOfFreedom: 1, noncentrality: 0) > 0)
}

@Test("Gamma 家族錯誤參數、超出表示範圍與拒絕上限")
func gammaParameterErrors() throws {
    var rng = SimulationRNG(seed: 316)
    #expect(throws: RandomGenerationError.invalidShape) { try rng.gamma(shape: .nan) }
    #expect(throws: SimulationError.invalidRate) { try rng.gamma(shape: 1, rate: -1) }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.beta(alpha: 1, beta: 0) }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.beta(alpha: 1.1, beta: 3, method: .orderStatistic) }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.beta(alpha: 0.2, beta: 3, method: .uniformRejection) }
    #expect(throws: RandomGenerationError.attemptLimitExceeded(2)) {
        try rng.beta(alpha: 1e7, beta: 1e7, method: .johnk, maxAttempts: 2)
    }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.dirichlet(concentrations: []) }
    #expect(throws: RandomGenerationError.invalidShape) { try rng.dirichlet(concentrations: [2, -.infinity]) }
    #expect(throws: RandomGenerationError.invalidNoncentrality) {
        try rng.noncentralChiSquared(degreesOfFreedom: 1, noncentrality: -1)
    }
    #expect(throws: RandomGenerationError.invalidDegreesOfFreedom) {
        try rng.noncentralChiSquared(degreesOfFreedom: 0.5, noncentrality: 1, method: .normalShift)
    }
    #expect(throws: SimulationError.numericalOverflow) { try rng.gamma(shape: .leastNonzeroMagnitude) }
    #expect(throws: SimulationError.invalidBounds) { try rng.rightTruncatedGamma(shape: 2, rate: 3, upper: 0) }
    #expect(throws: RandomGenerationError.invalidAttemptLimit) { try rng.gamma(shape: 3, maxAttempts: 0) }
}

@Test("習題 2.6(c) 偶數自由度 F 可以完全從指數和重播")
func fisherFExponentialSums() throws {
    var rng = SimulationRNG(seed: 206), replay = rng
    let x = try rng.fisherFByExponentialSums(numeratorDegreesOfFreedom: 4, denominatorDegreesOfFreedom: 6)
    let a = try replay.erlang(shape: 2)
    let b = try replay.erlang(shape: 3)
    #expect(abs(x - (a / 2) / (b / 3)) < 1e-14)
    #expect(rng.next() == replay.next())
    #expect(throws: RandomGenerationError.invalidDegreesOfFreedom) {
        try rng.fisherFByExponentialSums(numeratorDegreesOfFreedom: 3, denominatorDegreesOfFreedom: 6)
    }
}

@Test("例 2.25 羅吉斯常態與習題 2.40 廣義逆高斯可以直接抽取原尺度")
func transformedModelDistributions() throws {
    var rng = SimulationRNG(seed: 240)
    try checkSample(threshold: 0.5, probability: 0.5) { try rng.logitNormal(mean: 0, standardDeviation: 1) }
    try checkSample(count: 8_000, threshold: 1, probability: 0.5432844251298138) {
        try rng.generalizedInverseGaussian(power: 0.5, linear: 2, reciprocal: 0.5)
    }
    #expect(throws: SimulationError.invalidRate) {
        try rng.generalizedInverseGaussian(power: 1, linear: -1, reciprocal: 1)
    }
}
