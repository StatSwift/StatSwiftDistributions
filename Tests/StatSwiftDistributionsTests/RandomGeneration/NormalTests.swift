import Foundation
import StatSwiftDistributions
import Testing

@Test("A.3 Box–Muller 產生一對獨立常態，首項與既有標準常態的序列一致")
func boxMullerPair() throws {
    var rng = SimulationRNG(seed: 83), replay = rng
    let pair = rng.boxMullerPair()
    #expect(pair.0 == replay.standardNormal())
    #expect(replay.next() == rng.next())
    var product = 0.0
    checkSample(threshold: 1, probability: 0.8413447460685429, mean: 0, variance: 1) {
        let (x, y) = rng.boxMullerPair()
        product += x * y
        return y
    }
    #expect(abs(product / 20_000) < 0.035)
}

@Test("A.8 極座標法的平方半徑符合自由度 2 的卡方分布，兩項比值為柯西分布")
func polarNormalPair() throws {
    var rng = SimulationRNG(seed: 88)
    try checkSample(threshold: 2, probability: 1 - exp(-1), mean: 2, variance: 4) {
        let (x, y) = try rng.polarNormalPair()
        return x * x + y * y
    }
    try checkSample(threshold: 1, probability: 0.75) { try rng.cauchyByNormalRatio() }
    #expect(throws: RandomGenerationError.invalidAttemptLimit) { try rng.polarNormalPair(maxAttempts: 0) }
}

@Test("A.9 指數拒絕加隨機正負號、柯西提議及均勻和近似的動差")
func exponentialNormalRejection() throws {
    var rng = SimulationRNG(seed: 89)
    try checkSample(threshold: 1, probability: 0.8413447460685429, mean: 0, variance: 1) {
        try rng.normalByExponentialRejection()
    }
    try checkSample(threshold: 1, probability: 0.8413447460685429, mean: 0, variance: 1) {
        try rng.normalByCauchyRejection().value
    }
    try checkSample(threshold: 0, probability: 0.5, mean: 0, variance: 1) {
        try rng.approximateNormalByUniformSum(count: 12)
    }
    #expect(throws: SimulationError.invalidSampleCount) { try rng.approximateNormalByUniformSum(count: 0) }
}

@Test("截短常態涵蓋極端尾端、反射、狹窄區間和一般位置尺度")
func truncatedNormalSampling() throws {
    var rng = SimulationRNG(seed: 90)
    let right = try checkSample(threshold: 18, probability: 0) {
        try rng.truncatedNormal(lower: 18)
    }
    #expect(abs(right.mean - 18.055217794808062) < 0.003)
    let left = try checkSample(threshold: -2, probability: 1) {
        try rng.truncatedNormal(upper: -2)
    }
    #expect(abs(left.mean + 2.373215532822841) < 0.015)
    try checkSample(threshold: 2.05, probability: 0.525597265153268) {
        try rng.truncatedNormal(lower: 2, upper: 2.1)
    }
    try checkSample(threshold: 2, probability: 0.5) {
        try rng.truncatedNormal(mean: 2, standardDeviation: 3, lower: -2, upper: 6)
    }
    #expect(throws: SimulationError.invalidBounds) { try rng.truncatedNormal(lower: 4, upper: 3) }
    #expect(throws: SimulationError.invalidNormalParameters) { try rng.truncatedNormal(standardDeviation: 0) }
}

@Test("A.12 Kinderman 法與常態卡方混合的 t 分布函數一致")
func kindermanStudentT() throws {
    var rng = SimulationRNG(seed: 92)
    for (df, p) in [(1.0, 0.8128329581890013), (1.5, 0.8450026293886002),
                    (5.0, 0.9030481598787634), (100.0, 0.9316174709376556)] {
        try checkSample(threshold: 1.5, probability: p) { try rng.studentTByKinderman(degreesOfFreedom: df) }
        try checkSample(threshold: 1.5, probability: p) { try rng.studentT(degreesOfFreedom: df) }
    }
    #expect(throws: RandomGenerationError.invalidDegreesOfFreedom) {
        try rng.studentTByKinderman(degreesOfFreedom: 0.99)
    }
    #expect(throws: RandomGenerationError.invalidDegreesOfFreedom) { try rng.studentT(degreesOfFreedom: 0) }
}

@Test("常態反函數以較小一側的尾端機率二分，避免右尾機率相消")
func normalByNumericalInversion() throws {
    var rng = SimulationRNG(seed: 86), replay = rng
    for _ in 0..<2_000 {
        let u = replay.uniform()
        let x = try rng.normalByInversion()
        let tail = 0.5 * erfc(abs(x) / sqrt(2.0))
        let expected = min(u, 1 - u)
        #expect(abs(tail - expected) < 2e-14 * expected)
        #expect((x < 0) == (u < 0.5))
    }
    #expect(rng.next() == replay.next())
}

@Test("柯西提議很接近零時下界仍在目標之下")
func cauchySqueezeNearZero() throws {
    var rng = SimulationRNG(seed: 1_876_465_312_805_861_160)
    var plain = rng
    let result = try rng.normalByCauchyRejection()
    let reference = try plain.acceptReject(
        proposal: { try $0.cauchy() },
        logEnvelope: { (x: Double) -> Double in log(2.0) - 0.5 - log1p(x * x) },
        logTarget: { (x: Double) -> Double in -0.5 * x * x }
    )
    #expect(result.attempts > 1 && result.attempts == reference.attempts)
    #expect(result.value == reference.value)
}
