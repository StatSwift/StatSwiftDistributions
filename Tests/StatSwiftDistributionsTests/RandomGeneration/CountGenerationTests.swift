import Foundation
import StatSwiftDistributions
import Testing

@Test("A.6 Atkinson 的邏輯斯提議在大速率仍能重現 Poisson 平均數、變異數及累積機率")
func atkinsonPoisson() throws {
    var rng = SimulationRNG(seed: 6)
    // R 的 ppois(lambda, lambda)，涵蓋直接計算階乘與取對數相減都會失準的尺度。
    for (rate, cdf) in [(30.0, 0.5483515125779113), (100, 0.5265621985299989),
                        (1e6, 0.5002659614862837), (1e12, 0.5000002659615203)] {
        try checkSample(threshold: rate, probability: cdf, mean: rate, variance: rate) {
            Double(try rng.poisson(rate: rate, method: .atkinson))
        }
    }
    #expect(throws: SimulationError.invalidRate) { try rng.poisson(rate: 2, method: .atkinson) }
    #expect(throws: RandomGenerationError.unsupportedMagnitude) { try rng.poisson(rate: 1e20) }
}

@Test("A.10 乘積法在對數尺度運作，速率超過指數下溢門檻仍有明確終止條件")
func productPoisson() throws {
    var rng = SimulationRNG(seed: 10)
    for method in [PoissonGenerationMethod.product, .inversion, .automatic] {
        try checkSample(threshold: 10, probability: 0.5830397501929854, mean: 10, variance: 10) {
            Double(try rng.poisson(rate: 10, method: method))
        }
    }
    try checkSample(count: 2_000, threshold: 1_000, probability: 0.5084093671685059,
                    mean: 1_000, variance: 1_000, varianceTolerance: 0.18) {
        Double(try rng.poisson(rate: 1_000, method: .product))
    }
    #expect(try rng.poisson(rate: 0) == 0)
    #expect(throws: SimulationError.invalidRate) { try rng.poisson(rate: .nan) }
    #expect(throws: RandomGenerationError.attemptLimitExceeded(2)) {
        try rng.poisson(rate: 100, method: .product, maxAttempts: 2)
    }
}

@Test("A.11 Knuth 二項法以更新後的條件機率抽完剩餘試驗")
func knuthBinomial() throws {
    var rng = SimulationRNG(seed: 11)
    for (n, p, k, cdf) in [(500, 0.001, 0.0, 0.6063789448611852), (30, 0.3, 10, 0.7303703863027233),
                            (100, 0.3, 30, 0.5491236007687905), (1_000, 0.3, 300, 0.5155935198141206),
                            (10_000, 0.3, 3_000, 0.5049329838192980)] {
        let mean = Double(n) * p
        try checkSample(threshold: k, probability: cdf, mean: mean, variance: mean * (1 - p), varianceTolerance: 0.12) {
            Double(try rng.binomial(trials: n, probability: p, method: .knuth()))
        }
    }
    for method in [BinomialGenerationMethod.knuth(cutoff: 0), .inversion, .bernoulli] {
        try checkSample(threshold: 30, probability: 0.5491236007687905, mean: 30, variance: 21) {
            Double(100 - (try rng.binomial(trials: 100, probability: 0.7, method: method)))
        }
        #expect(try rng.binomial(trials: 0, probability: 0.7, method: method) == 0)
        #expect(try rng.binomial(trials: 100, probability: 1, method: method) == 100)
    }
    #expect(throws: SimulationError.invalidTrialCount) {
        try rng.binomial(trials: 5, probability: 0.4, method: .knuth(cutoff: -1))
    }
    #expect(throws: RandomGenerationError.unsupportedMagnitude) {
        try rng.binomial(trials: .max, probability: 0.5, method: .knuth())
    }
}

@Test("多項分布總數固定，負二項計失敗次數，對數級數採書中的互補機率")
func mixtureCountDistributions() throws {
    var rng = SimulationRNG(seed: 412)
    var invalid = 0
    try checkSample(threshold: 30, probability: 0.5491236007687905, mean: 30, variance: 21) {
        let counts = try rng.multinomial(trials: 100, probabilities: [0, 0.3, 0.2, 0.5, 0])
        if counts[0] != 0 || counts[4] != 0 || counts.reduce(0, +) != 100 { invalid += 1 }
        return Double(counts[1])
    }
    #expect(invalid == 0)
    try checkSample(threshold: 5, probability: 0.68460544, mean: 4.5, variance: 11.25,
                    varianceTolerance: 0.13) {
        Double(try rng.negativeBinomial(successes: 3, probability: 0.4))
    }
    try checkSample(threshold: 0, probability: 0.4, mean: 1.5, variance: 3.75, varianceTolerance: 0.16) {
        Double(try rng.geometric(probability: 0.4))
    }
    for method in [LogarithmicSeriesMethod.geometricMixture, .inversion] {
        try checkSample(threshold: 1, probability: -0.8 / log(0.2)) {
            Double(try rng.logarithmicSeries(probability: 0.2, method: method))
        }
    }
    #expect(try rng.negativeBinomial(successes: 5, probability: 1) == 0)
    #expect(throws: SimulationError.invalidProbability) { try rng.negativeBinomial(successes: 5, probability: 0) }
    #expect(throws: SimulationError.invalidProbability) {
        try rng.multinomial(trials: 7, probabilities: [0.1, 0.2, 0.3])
    }
    #expect(throws: SimulationError.invalidProbability) { try rng.logarithmicSeries(probability: 1) }
}

@Test("超幾何的逐次不放回與反函數方法都能處理抽樣比例大於一半")
func hypergeometricSampling() throws {
    var rng = SimulationRNG(seed: 413)
    for method in [HypergeometricGenerationMethod.urn, .inversion] {
        try checkSample(threshold: 3, probability: 0.6594066947857975, mean: 3, variance: 84.0 / 49) {
            Double(try rng.hypergeometric(population: 50, successes: 15, draws: 10, method: method))
        }
        try checkSample(threshold: 3, probability: 0.6594066947857975, mean: 3, variance: 84.0 / 49) {
            Double(15 - (try rng.hypergeometric(population: 50, successes: 15, draws: 40, method: method)))
        }
        #expect(try rng.hypergeometric(population: 5, successes: 2, draws: 5, method: method) == 2)
        #expect(try rng.hypergeometric(population: 5, successes: 0, draws: 2, method: method) == 0)
    }
    #expect(throws: RandomGenerationError.invalidPopulation) {
        try rng.hypergeometric(population: 5, successes: 3, draws: 6)
    }
}

@Test("Atkinson 的保守指數傾斜上界和預設路徑跨速率均符合 Poisson 分布")
func conservativePoissonEnvelope() throws {
    var rng = SimulationRNG(seed: 106)
    for (rate, cdf) in [(30.0, 0.5483515125779113), (100, 0.5265621985299989),
                        (1e6, 0.5002659614862837), (1e12, 0.5000002659615203)] {
        try checkSample(threshold: rate, probability: cdf, mean: rate, variance: rate) {
            Double(try rng.poisson(rate: rate))
        }
    }
    var replay = rng
    #expect(try rng.poisson(rate: 31) == replay.poisson(rate: 31, method: .atkinsonConservative))
    #expect(throws: RandomGenerationError.attemptLimitExceeded(2)) {
        try rng.poisson(rate: 200, method: .inversion, maxAttempts: 2)
    }
}

@Test("超幾何查表保留非零下界與零權重，多項極端樣本數不會溢位")
func countDistributionEndpoints() throws {
    var rng = SimulationRNG(seed: 116)
    let table = try DiscreteSampler.hypergeometric(population: 10, successes: 8, draws: 6)
    #expect(table.lower == 4)
    #expect(try table.sampler.quantile(1) == 2)
    #expect(try rng.multinomial(trials: .max, probabilities: [0, 0, 1]) == [0, 0, Int.max])
    #expect(try rng.hypergeometric(population: .max, successes: .max, draws: .max) == Int.max)
    #expect(try rng.hypergeometric(population: .max, successes: .max, draws: .max, method: .inversion) == Int.max)
    #expect(throws: RandomGenerationError.unsupportedMagnitude) {
        try DiscreteSampler.binomial(trials: .max, probability: 0.3)
    }
}
