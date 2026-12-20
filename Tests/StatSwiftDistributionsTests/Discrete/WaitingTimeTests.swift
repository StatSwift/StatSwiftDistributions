import Foundation
import StatSwiftDistributions
import Testing

@Suite("首次到達與等候時間")
struct WaitingTimeTests {
    typealias W = WaitingTimeDistribution

    @Test("集滿指定類別數與相異類別數的對偶關係")
    func coupons() throws {
        let d = try W.couponCollector(categories: 5)
        for k in 0...14 {
            let distinct = try DiscreteMassTable.occupiedCategories(categories: 5, draws: k)
            #expect(abs(try d.cdf(k) - distinct.probability(of: 5)) < 2e-14)
        }
        let m = try d.moments()
        #expect(abs(try #require(m.mean) - 137.0 / 12) < 1e-13)
        #expect(abs(try #require(m.variance) - 3625.0 / 144) < 1e-12)
        let partial = try W.couponCollector(categories: 8, target: 3)
        #expect(abs(try partial.probability(of: 3) - (7.0 / 8 * 6 / 8)) < 1e-14)
        #expect(try partial.quantile(0) == 3)
        try checkIntegerDraws(d)
        try checkUpperQuantile(d, p: 1e-175)
        #expect(try d.tails(at: 10_000).logUpper < -2_000)
    }

    @Test("逐一列舉有重疊的伯努利樣式，首次出現才停止")
    func words() throws {
        let patterns = [[true, false, true], [true, true, true], [false, false, true, false]]
        for pattern in patterns {
            let d = try W.pattern(pattern, probability: 0.5)
            var count = [Int](repeating: 0, count: 12)
            for mask in 0..<(1 << 11) {
                let bits = (0..<11).map { mask & (1 << $0) != 0 }
                for k in pattern.count...11 where bits[(k - pattern.count)..<k].elementsEqual(pattern) {
                    count[k] += 1
                    break
                }
            }
            for k in 0...11 { #expect(abs(try d.probability(of: k) - Double(count[k]) / 2048) < 1e-14) }
            try checkIntegerDraws(d)
            try checkUpperQuantile(d)
        }
        let overlap = try W.pattern([true, false, true], probability: 0.5)
        #expect(abs(try #require(overlap.moments().mean) - 10) < 1e-13)
        #expect(abs(try #require(overlap.moments().variance) - 58) < 1e-12)
        let rare = try W.pattern([true, true], probability: 1e-10)
        #expect(abs(try rare.tails(at: 2).logLower - 2 * log(1e-10)) < 1e-13)
        #expect(abs(try #require(rare.moments().mean) / 1e20 - 1.0000000001) < 1e-13)
    }

    @Test("賭徒破產問題與有限狀態吸收時間")
    func absorption() throws {
        let walk = try W.gamblerRuin(initial: 2, goal: 5, winProbability: 0.5)
        #expect(try walk.quantile(0) == 2)
        #expect(abs(try walk.probability(of: 5) - 3.0 / 32) < 1e-14)
        #expect(abs(try #require(walk.moments().mean) - 6) < 1e-14)
        #expect(abs(try #require(walk.moments().variance) - 22) < 1e-13)
        try checkIntegerDraws(walk)
        let phase = try W.phaseType(initial: [1, 0, 0], transitions: [
            [0, 0.5, 0.5, 0], [0, 1.0 / 3, 1.0 / 3, 1.0 / 3], [0, 0, 0.5, 0.5]
        ])
        #expect(abs(try phase.probability(of: 4) - 65.0 / 432) < 1e-14)
        #expect(abs(try #require(phase.moments().mean) - 3.25) < 1e-14)
        #expect(abs(try #require(phase.moments().variance) - 2.4375) < 1e-14)
        try checkUpperQuantile(phase)
        try checkIntegerDraws(phase)
        let acyclic = try W.phaseType(initial: [0.75, 0.25], transitions: [[0, 1, 0], [0, 0, 1]])
        #expect(try acyclic.quantile(0) == 1)
        #expect(try acyclic.quantile(1) == 2)
        #expect(try acyclic.moments().mean == 1.75)
        #expect(try acyclic.moments().variance == 0.1875)
        let sure = try W.gamblerRuin(initial: 2, goal: 7, winProbability: 1)
        #expect(try sure.quantile(0) == 5)
        #expect(try sure.quantile(1) == 5)
        #expect(try sure.probability(of: .max) == 0)
    }

    @Test("拒絕不可能吸收的狀態、空樣式及不合法機率")
    func invalid() throws {
        #expect(throws: ProbabilityError.self) { try W.couponCollector(categories: 2, target: 3) }
        #expect(throws: ProbabilityError.self) { try W.couponCollector(categories: .max) }
        #expect(throws: ProbabilityError.self) { try W.pattern([], probability: 0.5) }
        #expect(throws: ProbabilityError.self) { try W.pattern([true], probability: 0) }
        #expect(throws: ProbabilityError.self) { try W.gamblerRuin(initial: 1, goal: .max, winProbability: 0.5) }
        #expect(throws: ProbabilityError.self) { try W.phaseType(initial: [1], transitions: [[1, 0]]) }
        #expect(throws: ProbabilityError.self) { try W.phaseType(initial: [1], transitions: [[0.4, 0.4]]) }
        #expect(throws: ProbabilityError.self) { try W.phaseType(initial: [1], transitions: [[1]]) }
        let walk = try W.gamblerRuin(initial: 1, goal: 3, winProbability: 0.5)
        #expect(throws: ProbabilityError.self) { try walk.tails(at: .max) }
        #expect(throws: ProbabilityError.self) { try walk.quantile(1) }
        #expect(try walk.probability(of: .min) == 0)
    }
}
