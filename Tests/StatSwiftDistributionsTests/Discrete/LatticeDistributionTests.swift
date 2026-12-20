import Foundation
import StatSwiftDistributions
import Testing

@Suite("由相鄰質量比求和的整數分配")
struct LatticeDistributionTests {
    typealias L = LatticeDistribution

    @Test("以 40 位精度分別加總未正規化質量至第 199 項")
    func reference() throws {
        let rows: [DiscreteReference] = try [
            .init(L.conwayMaxwellPoisson(rate: 4.3, dispersion: 1.65), 3,
                  -1.4610737276678694, -0.15093434839190634, -1.9654284541752265, 3,
                  2.207322214115494, 1.4813417653493248),
            .init(L.hyperPoisson(rate: 3.7, shape: 0.55), 3,
                  -1.621068427728091, -0.9175647695049377, -0.5099771662149887, 5,
                  4.146182132634527, 3.715829573455492),
            .init(L.bessel(order: 0.25, scale: 4.8), 3,
                  -1.5535298694681625, -0.09442146955819465, -2.406826086723111, 3,
                  2.0120951886149894, 1.2084491547986638),
            .init(L.discreteNormal(location: -1.4, standardDeviation: 0.82), -1,
                  -0.8394616094730372, -0.1279209109488575, -2.119621814359213, -1,
                  -1.3999914528482529, 0.6724497012496692)
        ]
        for row in rows {
            try row.check()
            try checkUpperQuantile(row.law, p: 1e-115)
            #expect(throws: ProbabilityError.self) { try row.law.quantile(1) }
            #expect(throws: ProbabilityError.self) { try row.law.logProbability(of: .max) }
        }
    }

    @Test("卜瓦松特例、幾何特例、雙眾數及遠端對數質量")
    func specialCases() throws {
        let p = CountDistribution.poisson(rate: 1300)
        for d in try [L.conwayMaxwellPoisson(rate: 1300, dispersion: 1),
                      L.hyperPoisson(rate: 1300, shape: 1)] {
            for k in [0, 517, 1299, 1300, 1801, 2500] {
                let lp = try d.logProbability(of: k), expected = try p.logProbability(of: k)
                #expect(abs(lp - expected) < 3e-11)
                let t = try d.tails(at: k), u = try p.tails(at: k)
                #expect(abs(t.logLower - u.logLower) < 3e-11)
                #expect(abs(t.logUpper - u.logUpper) < 3e-11)
            }
            #expect(abs(try #require(d.moments().variance) - 1300) < 5e-10)
        }
        let geom = try L.conwayMaxwellPoisson(rate: 0.75, dispersion: 0)
        #expect(abs(try geom.tails(at: 1111).logUpper - 1112 * log(0.75)) < 1e-12)
        #expect(try geom.moments().mean == 3)
        let tied = try L.discreteNormal(location: -0.5, standardDeviation: 0.001)
        #expect(try tied.moments().mean == -0.5)
        #expect(try tied.moments().variance == 0.25)
        #expect(try tied.quantile(0.5) == -1)
        #expect(try tied.tails(at: 1).logUpper < -1e6)
        let degenerate = try L.conwayMaxwellPoisson(rate: 0, dispersion: 2)
        #expect(try degenerate.quantile(1) == 0)
        #expect(try degenerate.cdf(0) == 1)
        #expect(try degenerate.probability(of: 1) == 0)
    }

    @Test("拒絕不可正規化的級數或超出可表示範圍的眾數")
    func invalid() {
        #expect(throws: ProbabilityError.self) { try L.conwayMaxwellPoisson(rate: 1, dispersion: 0) }
        #expect(throws: ProbabilityError.self) { try L.conwayMaxwellPoisson(rate: 10, dispersion: 1e-20) }
        #expect(throws: ProbabilityError.self) { try L.discreteNormal(location: .infinity, standardDeviation: 1) }
        #expect(throws: ProbabilityError.self) { try L.hyperPoisson(rate: 2, shape: 0) }
        #expect(throws: ProbabilityError.self) { try L.bessel(order: -1, scale: 1) }
    }
}
