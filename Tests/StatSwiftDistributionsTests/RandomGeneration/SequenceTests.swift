import Foundation
import StatSwiftDistributions
import Testing

@Test("A.18 依 32、32、31 位元的三條遞迴產生可重播的歷史序列")
func historicalKISSSequence() throws {
    var rng = try KISS1993(i: 1, j: 2, k: 3), replay = rng
    let expected: [UInt32] = [
        24_724_551, 3_230_640_684, 3_171_618_309, 2_682_797_726, 3_682_547_683,
        3_890_801_880, 3_724_707_904, 4_120_940_238, 896_902_002, 4_033_189_523
    ]
    #expect((0..<10).map { _ in rng.nextUInt32() } == expected)
    #expect(replay.next() == (UInt64(expected[0]) << 32) | UInt64(expected[1]))
    #expect(replay.uniform() == (Double(expected[2]) + 0.5) / 4_294_967_296)
    #expect(throws: RandomGenerationError.invalidSeed) { try KISS1993(i: 1, j: 0, k: 1) }
    #expect(throws: RandomGenerationError.invalidSeed) { try KISS1993(i: 1, j: 1, k: .max) }
    let observations = (0..<10_000).map { _ in rng.uniform() }
    let diagnostics = try UniformDiagnostics(sample: observations, bins: 10, lag: 5)
    #expect(diagnostics.frequencies.reduce(0, +) == 10_000)
    #expect(diagnostics.starDiscrepancy < 0.025)
    #expect(abs(try #require(diagnostics.lagCorrelation)) < 0.04)
}

@Test("混沌映射不保證獨立，帳篷映射在二進位有限精度會落入零點")
func historicalUniformMaps() throws {
    var x = 1.0 / 128
    for _ in 0..<8 { x = try UniformMap.tent(x) }
    #expect(x == 0)
    #expect(try UniformMap.logistic(0.25) == 0.75)
    #expect(try UniformMap.congruential(0.25, multiplier: 5) == 0.25)
    #expect(abs(try UniformMap.arcsineCDF(0.25) - 1.0 / 3) < 1e-14)
    let midpoints = (0..<100).map { (Double($0) + 0.5) / 100 }
    let diagnostic = try UniformDiagnostics(sample: midpoints, bins: 10)
    #expect(abs(diagnostic.starDiscrepancy - 0.005) < 1e-15)
    #expect(abs(try #require(diagnostic.lagCorrelation) - 1) < 1e-14)
    #expect(diagnostic.frequencies == Array(repeating: 10, count: 10))
    #expect(try UniformDiagnostics(sample: [0, 0, 0]).lagCorrelation == nil)
    #expect(throws: SimulationError.invalidProbability) { try UniformMap.tent(1.01) }
    #expect(throws: SimulationError.invalidProbability) { try UniformDiagnostics(sample: [0, .nan]) }
}
