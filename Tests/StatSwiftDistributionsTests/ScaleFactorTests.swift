import Foundation
import StatSwiftDistributions
import Testing

@Test("提供和抽樣共用的下三角矩陣以利符號推導")
func choleskyFactor() throws {
    let law = try EllipticalDistribution.normal(mean: [0,0], covariance: [[4,1.2],[1.2,2]])
    let l = law.choleskyFactor
    #expect(l[0].count == 2 && l[1].count == 2)
    #expect(l[0][1] == 0)
    let covariance = zip(l[0],l[1]).map(*).reduce(0,+)
    #expect(abs(covariance - 1.2) < 1e-14)
    #expect(abs(l[1].map { $0 * $0 }.reduce(0,+) - 2) < 1e-14)
}
