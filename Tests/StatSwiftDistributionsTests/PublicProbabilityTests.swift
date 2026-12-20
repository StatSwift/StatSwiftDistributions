import Foundation
import StatSwiftDistributions
import Testing

@Test("外部機率分配可建立雙尾與動差結果，拒絕不合法的對數機率及變異數")
func publicTailsAndMoments() throws {
    let u = try ProbabilityTails(logProbability: -1000, upperTail: true)
    #expect(u.logUpper == -1000 && u.lower == 1)
    let v = try DistributionMoments(mean: nil, variance: nil)
    #expect(v.variance == nil && v.mean == nil)
    #expect(throws: ProbabilityError.self) { try ProbabilityTails(logProbability: 0.1) }
    #expect(throws: ProbabilityError.self) { try DistributionMoments(mean: 0, variance: -1) }
}
