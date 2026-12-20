import Foundation
import StatSwiftDistributions
import Testing

@Test("A.17 機率按每段指數面積分配，正負斜率、水平線與兩側無窮尾端皆可反解")
func piecewiseExponentialSampling() throws {
    let sampler = try PiecewiseExponential(segments: [
        .init(lower: -.infinity, upper: 0, slope: 2, logHeight: 1_000),
        .init(lower: 0, upper: 1, slope: 0, logHeight: 1_000),
        .init(lower: 1, upper: .infinity, slope: -1, anchor: 1, logHeight: 1_000)
    ])
    #expect(abs(sampler.logNormalizer - (1_000 + log(2.5))) < 1e-12)
    #expect(abs(sampler.logDensity(at: -1) + 2 + log(2.5)) < 1e-12)
    var rng = SimulationRNG(seed: 17)
    try checkSample(threshold: 0, probability: 0.2, mean: 0.9, variance: 1.4233333333333333) {
        try sampler.sample(using: &rng)
    }
    let steep = try PiecewiseExponential(segments: [.init(lower: 0, upper: 1, slope: 1_000)])
    try checkSample(threshold: 0.999, probability: exp(-1.0), mean: 0.999, variance: 1e-6) {
        try steep.sample(using: &rng)
    }
    let almostFlat = try PiecewiseExponential(segments: [.init(lower: 0, upper: 1, slope: 1e-250)])
    try checkSample(threshold: 0.5, probability: 0.5, mean: 0.5, variance: 1.0 / 12) {
        try almostFlat.sample(using: &rng)
    }
    #expect(throws: RandomGenerationError.nonintegrableEnvelope) {
        try PiecewiseExponential(segments: [.init(lower: 0, upper: .infinity, slope: 0)])
    }
    #expect(throws: RandomGenerationError.invalidEnvelope) {
        try PiecewiseExponential(segments: [.init(lower: 0, upper: 1, slope: 0), .init(lower: 0.5, upper: 2, slope: 1)])
    }
}

@Test("A.7 以割線建立上、下界並重用節點，常態取樣逐漸減少目標求值")
func adaptiveRejectionSampling() throws {
    var rng = SimulationRNG(seed: 7)
    var ars = try AdaptiveRejectionSampler(initialPoints: [-2, 0, 2], maximumPoints: 50) { 900 - 0.5 * $0 * $0 }
    let initialArea = ars.logEnvelopeMass
    try checkSample(threshold: 1, probability: 0.8413447460685429, mean: 0, variance: 1) {
        try ars.sample(using: &rng)
    }
    #expect(ars.supportPoints.count == 50)
    #expect(ars.logEnvelopeMass < initialArea)
    #expect(ars.logEnvelopeMass >= 900 + 0.5 * log(2 * Double.pi))
    #expect(ars.squeezeAcceptances > 19_000)
    #expect(ars.densityEvaluations == 3 + ars.attempts - ars.squeezeAcceptances)
}

@Test("ARS 在有限及半無限區間不需導數，可以停用下界或凍結包絡")
func adaptiveRejectionBoundaries() throws {
    var rng = SimulationRNG(seed: 71)
    var flat = try AdaptiveRejectionSampler(
        lower: 0, upper: 2, initialPoints: [2, 0, 1], maximumPoints: 3
    ) { _ in -10_000 }
    try checkSample(threshold: 0.5, probability: 0.25, mean: 1, variance: 1.0 / 3) {
        try flat.sample(using: &rng)
    }
    #expect(flat.densityEvaluations == 3)
    var gamma = try AdaptiveRejectionSampler(
        lower: 0, initialPoints: [0.1, 1, 3], useSqueeze: false
    ) { log($0) - $0 }
    try checkSample(threshold: 1, probability: 1 - 2 * exp(-1.0), mean: 2, variance: 2) {
        try gamma.sample(using: &rng)
    }
    #expect(gamma.squeezeAcceptances == 0 && gamma.densityEvaluations == gamma.attempts + 3)
    var exponential = try AdaptiveRejectionSampler(lower: 0, initialPoints: [0, 1, 2]) { -$0 }
    try checkSample(threshold: 1, probability: 1 - exp(-1.0), mean: 1, variance: 1) {
        try exponential.sample(using: &rng)
    }
}

@Test("ARS 對不合法節點、不可積上界、違反對數凹性及超出提議上限均回報錯誤")
func adaptiveRejectionErrors() throws {
    #expect(throws: RandomGenerationError.invalidSupportPoints) {
        try AdaptiveRejectionSampler(initialPoints: [0, 0, 1]) { -$0 * $0 }
    }
    #expect(throws: RandomGenerationError.nonintegrableEnvelope) {
        try AdaptiveRejectionSampler(initialPoints: [0, 1, 2]) { -$0 * $0 }
    }
    #expect(throws: RandomGenerationError.nonconcaveLogDensity) {
        try AdaptiveRejectionSampler(lower: -1, upper: 1, initialPoints: [-1, 0, 1]) { $0 * $0 }
    }
    #expect(throws: RandomGenerationError.invalidDensity) {
        try AdaptiveRejectionSampler(initialPoints: [-1, 0, 1]) { _ in .nan }
    }
    var rng = SimulationRNG(seed: 72)
    var sharp = try AdaptiveRejectionSampler(initialPoints: [-20, 0, 20], maximumPoints: 3) { -$0 * $0 }
    #expect(throws: RandomGenerationError.attemptLimitExceeded(1)) {
        try sharp.sample(using: &rng, maxAttempts: 1)
    }
}

@Test("例 2.25、2.26 的捕捉再捕捉與 Poisson 迴歸條件抽樣和獨立積分相符")
func adaptiveRejectionPosteriorExamples() throws {
    var rng = SimulationRNG(seed: 725)
    // R 的 integrate 分別對未正規化密度、一次及二次動差做積分。
    var odds = try AdaptiveRejectionSampler.captureLogOdds(
        population: 1612, captures: 5, priorStandardDeviation: 2, initialPoints: [-10, -6, -3]
    )
    try checkSample(threshold: -5.5, probability: 0.5774486980834864,
                    mean: -5.6013530869600725, variance: 0.1617775016524803) {
        try odds.sample(using: &rng)
    }
    var intercept = try AdaptiveRejectionSampler.poissonRegressionCoefficient(
        counts: [1, 2, 3], predictor: [1, 1, 1], offset: [0, 0, 0], initialPoints: [-1, 0.5, 2]
    )
    try checkSample(threshold: 0.5, probability: 0.4546947246528477,
                    mean: 0.523762857472691, variance: 0.1629221707209705) {
        try intercept.sample(using: &rng)
    }
    var slope = try AdaptiveRejectionSampler.poissonRegressionCoefficient(
        counts: [1, 2, 3], predictor: [-1, 0, 1], offset: [0, 0, 0], initialPoints: [-1, 0.5, 2]
    )
    try checkSample(threshold: 0.5, probability: 0.4244757046416083,
                    mean: 0.5863423478969672, variance: 0.2758490788874879) {
        try slope.sample(using: &rng)
    }
}

@Test("習題 2.40、2.41 在對數尺度加入雅可比項，適用廣義逆高斯及階層模型速率")
func adaptiveRejectionLogScaleModels() throws {
    var rng = SimulationRNG(seed: 740)
    var gig = try AdaptiveRejectionSampler.logGeneralizedInverseGaussian(
        power: 0.5, linear: 2, reciprocal: 0.5, initialPoints: [-2, 0, 2]
    )
    try checkSample(threshold: 0, probability: 0.5432844251298138,
                    mean: -0.0952623971936305, variance: 0.3691306421028514) {
        try gig.sample(using: &rng)
    }
    var rate = try AdaptiveRejectionSampler.logGammaRate(latentRates: [1, 2], shape: 1)
    try checkSample(threshold: 1, probability: 0.8970020997439021, mean: 2.1 / 4, variance: 2.1 / 16) {
        exp(try rate.sample(using: &rng))
    }
    #expect(throws: RandomGenerationError.invalidPopulation) {
        try AdaptiveRejectionSampler.captureLogOdds(population: 5, captures: 6, initialPoints: [-1, 0, 1])
    }
    #expect(throws: RandomGenerationError.invalidDimension) {
        try AdaptiveRejectionSampler.poissonRegressionCoefficient(
            counts: [2], predictor: [1, 1], offset: [0], initialPoints: [-1, 0, 1]
        )
    }
}

@Test("對數凹性檢查涵蓋起始節點之間的違反，使用者提供的求值錯誤原樣拋出")
func adaptiveRejectionDynamicValidation() throws {
    var rng = SimulationRNG(seed: 707)
    var invalid = try AdaptiveRejectionSampler(lower: 0, upper: 1, initialPoints: [0, 0.5, 1], useSqueeze: false) {
        $0 == 0 || $0 == 0.5 || $0 == 1 ? 0 : 1
    }
    #expect(throws: RandomGenerationError.nonconcaveLogDensity) { try invalid.sample(using: &rng) }
    enum EvaluationError: Error { case failed }
    #expect(throws: EvaluationError.failed) {
        try AdaptiveRejectionSampler(initialPoints: [-1, 0, 1]) { _ in throw EvaluationError.failed }
    }
}

@Test("極端分段指數支撐集不會計算無窮大減無窮大")
func extremePiecewiseExponential() throws {
    let origin = 1e308
    let proposal = try PiecewiseExponential(segments: [
        .init(lower: origin, upper: .infinity, slope: -2, anchor: origin)
    ])
    #expect(abs(proposal.logNormalizer + log(2.0)) < 1e-15)
}
