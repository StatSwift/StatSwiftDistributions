import Foundation
import StatSwiftDistributions
import Testing

@Suite("逐筆設限與區間機率")
struct CensoringLikelihoodTests {
    @Test("連續資料可混合精確值、左右及區間設限，保留遙遠尾端與近乎全域的機率")
    func continuousObservations() throws {
        let x = ContinuousDistribution.normal()
        let observed: [CensoredObservation<Double>] = [
            .exact(0), .left(through: -1), .right(after: 2), .interval(after: 40, through: 41)
        ]
        let ll = try x.logLikelihood(censored: observed)
        #expect(abs(ll + 6.543144511895968 + 804.6084420137538) < 2e-12)
        #expect(abs(try x.logProbability(after: -10, through: 10) / -1.5239706048321052e-23 - 1) < 1e-12)
        #expect(abs(try x.logProbability(after: 0, through: 0x1p-100) + 70.2336565891992) < 1e-12)
        #expect(try x.probability(after: -Double.infinity, through: .infinity) == 1)
        #expect(try x.logProbability(after: 3, through: 3) == -.infinity)
        #expect(throws: ProbabilityError.self) { try x.probability(after: 1, through: 0) }
        #expect(throws: ProbabilityError.self) { try x.logLikelihood(censored: [.interval(after: 0, through: .nan)]) }
    }

    @Test("整數區間不含下端點，右設限採嚴格上尾")
    func integerObservations() throws {
        let x = CountDistribution.poisson(rate: 1)
        let ll = try x.logLikelihood(censored: [
            .exact(0), .left(through: 0), .right(after: 0), .interval(after: 199, through: 205)
        ])
        #expect(abs(ll + 2 - log1p(-exp(-1.0)) + 864.2269997746446) < 1e-12)
        #expect(try x.logProbability(after: 1, through: 2) == x.logProbability(of: 2))
        #expect(try x.logProbability(after: Int.max, through: Int.max) == -.infinity)
        #expect(try x.probability(after: -4, through: -1) == 0)
        #expect(throws: ProbabilityError.self) { try x.logLikelihood(censored: [.interval(after: 1, through: 0)]) }
    }

    @Test("含原子與設限的分配能分辨上下端點，微小原子不被累積機率相減消去")
    func mixedObservations() throws {
        let d = try CensoredContinuous(ContinuousDistribution.uniform(), lower: 0.2, upper: 0.8)
        #expect(abs(try d.probability(after: 0.2, through: 0.8) - 0.8) < 1e-14)
        #expect(abs(try d.probability(after: -1, through: 0.2) - 0.2) < 1e-14)
        #expect(abs(try d.probability(after: 0.3, through: 0.6) - 0.3) < 1e-14)
        #expect(try d.probability(after: 0.8, through: 1) == 0)
        let mixed = try MixedDistribution(
            components: [.mixed(d), .atom(2), .atom(4)], logWeights: [0, -1_000, 0])
        #expect(abs(try mixed.logProbability(after: 1, through: 2) + 1_000 + log(2.0)) < 1e-12)
        #expect(try mixed.logLikelihood(censored: [.exact(2)]) == mixed.logLikelihood([2]))
        #expect(try mixed.logLikelihood(censored: [.interval(after: 2, through: 3)]) == -.infinity)
    }
}
