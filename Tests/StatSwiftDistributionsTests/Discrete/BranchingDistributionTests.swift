import Foundation
import StatSwiftDistributions
import Testing

@Suite("卜瓦松分枝過程")
struct BranchingDistributionTests {
    typealias B = BranchingDistribution

    @Test("Borel、Borel–Tanner 及一般化卜瓦松與 50 位精度質量逐項求和對照")
    func reference() throws {
        let rows: [DiscreteReference] = [
            .init(B.generalizedPoisson(rate: 2.2, dispersion: 0.35), 4,
                  -2.1467949335974825, -0.3213984447836442, -1.2914725458394336,
                  4, 3.3846153846153846, 8.010923987255349),
            .init(B.borel(rate: 0.65, ancestors: 3), 7,
                  -2.514842758883713, -0.5260919346399571, -0.8938195533954424,
                  9, 8.571428571428571, 45.48104956268222),
            .init(B.borel(rate: 0.3), 3,
                  -2.9024805005437076, -0.04045891921620992, -3.227629415367245,
                  1, 1.4285714285714286, 0.8746355685131195)
        ]
        for row in rows {
            try row.check()
            try checkUpperQuantile(row.law, p: 1e-125)
        }
        let d = B.generalizedPoisson(rate: 2.2, dispersion: 0.35)
        #expect(abs(try d.tails(at: 1200).logUpper + 484.7318618923183) < 5e-12)
        let rare = B.generalizedPoisson(rate: 0.0001, dispersion: 0.998)
        #expect(abs(try rare.tails(at: 128).logUpper + 11.890899233550267) < 5e-12)
    }

    @Test("臨界與近臨界的緩慢衰減尾機率")
    func critical() throws {
        let critical = B.borel(rate: 1)
        #expect(abs(try critical.tails(at: 15).logUpper + 1.5981311043612983) < 2e-12)
        let stats = try critical.moments()
        #expect(stats.mean == nil && stats.variance == nil)
        let n = 1_000_000_000_000
        let asymptotic = sqrt(2 / (.pi * Double(n)))
        #expect(abs(try critical.tails(at: n).upper / asymptotic - 1) < 1e-12)
        let near = B.borel(rate: 0.999999)
        #expect(abs(try near.tails(at: 131_072).logUpper + 6.117997293385342) < 2e-12)
        try checkUpperQuantile(near, p: 1e-6)
        try checkIntegerDraws(critical, count: 8)
    }

    @Test("等價卜瓦松、退化端點與無效輸入")
    func boundary() throws {
        let d = B.generalizedPoisson(rate: 3.5, dispersion: 0)
        let ordinary = CountDistribution.poisson(rate: 3.5)
        for i in -1...50 {
            #expect(abs(try d.cdf(i) - ordinary.cdf(i)) < 1e-15)
        }
        let sure = B.borel(rate: 0, ancestors: 5)
        #expect(try sure.quantile(1) == 5)
        #expect(try sure.probability(of: 5) == 1)
        #expect(try sure.probability(of: .min) == 0)
        #expect(throws: ProbabilityError.self) { try d.quantile(1) }
        #expect(throws: ProbabilityError.self) { try d.tails(at: .max) }
        for invalid: B in [.borel(rate: 1.1), .borel(rate: 0.5, ancestors: 0),
                           .generalizedPoisson(rate: 2, dispersion: -0.1),
                           .generalizedPoisson(rate: .infinity, dispersion: 0.3)] {
            #expect(throws: ProbabilityError.self) { try invalid.cdf(.min) }
        }
    }
}
