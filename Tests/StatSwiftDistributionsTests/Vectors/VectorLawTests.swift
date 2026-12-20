import Foundation
import StatSwiftDistributions
import Testing

@Suite("多元分配共用介面")
struct VectorLawTests {
    @Test("既有分配也能成批抽樣並計算獨立觀測的概似")
    func upstreamCompatibility() throws {
        let n: any VectorLaw = try EllipticalDistribution.normal(mean: [1,2], covariance: [[1,0],[0,1]])
        let d: any VectorLaw = try DirichletDistribution(concentrations: [2,3])
        let m: any IntegerVectorLaw = try MultinomialDistribution(trials: 3, probabilities: [0.2,0.8])
        var rng = SimulationRNG(seed: 12)
        for law in [n,d] {
            let sample = try law.sample(count: 4, using: &rng)
            let total = try sample.map { try law.logDensity(at: $0) }.reduce(0,+)
            let likelihood = try law.logLikelihood(sample)
            #expect(abs(total - likelihood) < 1e-13)
            #expect(throws: ProbabilityError.self) { try law.sample(count: -1, using: &rng) }
        }
        let counts = try m.sample(count: 5, using: &rng)
        let sum = try counts.map { try m.logProbability(of: $0) }.reduce(0,+)
        let likelihood = try m.logLikelihood(counts)
        #expect(abs(sum - likelihood) < 1e-13)
        #expect(throws: ProbabilityError.self) { try m.sample(count: -1, using: &rng) }
    }
}
