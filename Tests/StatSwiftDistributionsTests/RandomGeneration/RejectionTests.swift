import Foundation
import StatSwiftDistributions
import Testing

@Test("A.4 接受拒絕法可抽未正規化密度及向量，嘗試次數的期望值符合包絡常數")
func rejectionSampling() throws {
    var rng = SimulationRNG(seed: 44)
    var attempts = 0
    try checkSample(threshold: 0.5, probability: 0.25, mean: 2.0 / 3, variance: 1.0 / 18) {
        let draw = try rng.acceptReject(
            proposal: { [$0.uniform(), $0.uniform()] },
            logEnvelope: { _ in -900 },
            logTarget: { log($0[0]) - 900 }
        )
        attempts += draw.attempts
        return draw.value[0]
    }
    #expect(abs(Double(attempts) / 20_000 - 2) < 0.05)
    try checkSample(threshold: 0.5, probability: 0.25, mean: 2.0 / 3, variance: 1.0 / 18) {
        try rng.differenceMixture(weight: 0.5, proposal: { $0.uniform() }) { log(2 * (1 - $0)) }.value
    }
    try checkSample(threshold: 0, probability: 0.5) {
        try rng.cauchyPriorNormalPosterior(observation: 0).value
    }
}

@Test("A.5 以同一個均勻亂數檢查下界及真值，命中下界時無須計算密度")
func squeezedRejectionSampling() throws {
    var rng = SimulationRNG(seed: 45), replay = rng
    var evaluations = 0, skipped = 0
    for _ in 0..<10_000 {
        let squeezed = try rng.squeezedRejection(
            proposal: { $0.uniform() }, logEnvelope: { _ in 0 },
            logLowerBound: { 2 * log($0) }, logTarget: { x in
                evaluations += 1
                return log(x)
            }
        )
        let plain = try replay.acceptReject(
            proposal: { $0.uniform() }, logEnvelope: { _ in 0 }, logTarget: { log($0) }
        )
        if squeezed.acceptedBySqueeze { skipped += 1 }
        #expect(squeezed.value == plain.value && squeezed.attempts == plain.attempts)
        #expect(squeezed.densityEvaluations == squeezed.attempts - (squeezed.acceptedBySqueeze ? 1 : 0))
    }
    #expect(skipped > 6_000 && evaluations < 15_000)
    #expect(rng.next() == replay.next())
}

@Test("A.16 依序更換提議分布時各輪必須共用同一個目標密度")
func generalizedRejectionSampling() throws {
    var rng = SimulationRNG(seed: 46)
    var firstTry = 0
    try checkSample(threshold: 0.5, probability: 0.25, mean: 2.0 / 3, variance: 1.0 / 18) {
        let draw = try rng.generalizedRejection(
            proposal: { iteration, rng -> (value: Double, logEnvelope: Double) in
                if iteration == 1 { return (rng.uniform(), log(4)) }
                let x = sqrt(rng.uniform())
                return (x, log(2 * x))
            },
            logTarget: { log(2 * $0) }
        )
        if draw.attempts == 1 { firstTry += 1 }
        return draw.value
    }
    #expect(abs(Double(firstTry) / 20_000 - 0.25) < 0.015)
}

@Test("A.13 截短均勻分布會拒絕超過上限者，無法接受時清楚回報")
func restrictedUniformRejection() throws {
    var rng = SimulationRNG(seed: 47)
    try checkSample(threshold: 0.05, probability: 0.5, mean: 0.05, variance: 0.01 / 12) {
        try rng.uniformByRejection(upperBound: 0.1).value
    }
    #expect(try rng.uniformByRejection(upperBound: 1).attempts == 1)
    #expect(throws: SimulationError.invalidBounds) { try rng.uniformByRejection(upperBound: 0) }
    #expect(throws: RandomGenerationError.attemptLimitExceeded(3)) {
        try rng.uniformByRejection(upperBound: .leastNonzeroMagnitude, maxAttempts: 3)
    }
}

@Test("拒絕法遇到無效上下界、負權重、無效提議與用盡次數會擲錯")
func rejectionFailures() throws {
    var rng = SimulationRNG(seed: 48)
    #expect(throws: RandomGenerationError.invalidEnvelope) {
        try rng.acceptReject(proposal: { $0.uniform() }, logEnvelope: { _ in -2 }, logTarget: { _ in -1 })
    }
    #expect(throws: RandomGenerationError.invalidEnvelope) {
        try rng.squeezedRejection(
            proposal: { $0.uniform() }, logEnvelope: { _ in 0 },
            logLowerBound: { _ in 0.1 }, logTarget: { _ in 0 }
        )
    }
    #expect(throws: RandomGenerationError.invalidDensity) {
        try rng.acceptReject(proposal: { $0.uniform() }, logEnvelope: { _ in 1 }, logTarget: { _ in .nan })
    }
    #expect(throws: RandomGenerationError.invalidAttemptLimit) {
        try rng.acceptReject(
            maxAttempts: 0, proposal: { $0.uniform() }, logEnvelope: { _ in 1 }, logTarget: { _ in 0 }
        )
    }
    #expect(throws: RandomGenerationError.attemptLimitExceeded(2)) {
        try rng.acceptReject(
            maxAttempts: 2, proposal: { $0.uniform() }, logEnvelope: { _ in 1 }, logTarget: { _ in -.infinity }
        )
    }
    #expect(throws: SimulationError.invalidProbability) {
        try rng.differenceMixture(weight: 1, proposal: { $0.uniform() }) { _ in 0 }
    }
    #expect(throws: RandomGenerationError.invalidEnvelope) {
        try rng.differenceMixture(weight: 0.5, proposal: { $0.uniform() }) { _ in log(3) }
    }
}

@Test("習題 2.30 的拒絕值可藉同一提議的較緊上界重新利用")
func recycledRejections() throws {
    var rng = SimulationRNG(seed: 230)
    var recovered = 0, sum = 0.0
    for _ in 0..<40_000 {
        let x = rng.uniform()
        if rng.uniform() <= x / 2 { continue }
        if try rng.recycleRejected(logTarget: log(x), oldLogEnvelope: log(2.0), tighterLogEnvelope: 0) {
            sum += x
            recovered += 1
        }
    }
    #expect(abs(Double(recovered) / 40_000 - 0.25) < 0.015)
    #expect(abs(sum / Double(recovered) - 2.0 / 3) < 0.015)
    #expect(throws: RandomGenerationError.invalidEnvelope) {
        try rng.recycleRejected(logTarget: -1, oldLogEnvelope: -1, tighterLogEnvelope: -1)
    }
    #expect(try !rng.recycleRejected(logTarget: -.infinity, oldLogEnvelope: 1, tighterLogEnvelope: 0))
}
