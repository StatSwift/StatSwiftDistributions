import Foundation
import StatSwiftDistributions
import Testing

@Suite("排列與秩統計量")
struct RankTableTests {
    typealias T = DiscreteMassTable

    @Test("R 的 dsignrank、psignrank、dwilcox、pwilcox 及分位數")
    func ranks() throws {
        try DiscreteReference(T.wilcoxonSignedRank(size: 6), 6,
                              -2.7725887222397811, -1.5198257537444129, -0.2468600779315259,
                              13, 10.5, 22.75).check()
        try DiscreteReference(T.mannWhitney(firstCount: 4, secondCount: 5), 7,
                              -2.639057329615258, -1.280933845462064, -0.325422400434628,
                              12, 10, 50.0 / 3).check()
        let d = try T.wilcoxonSignedRank(size: 100)
        #expect(abs(try d.tails(at: 5049).logUpper + 100 * log(2.0)) < 1e-12)
        try checkUpperQuantile(d, p: 1e-20)
    }

    @Test("完整列舉六元素排列的固定點與逆序數")
    func permutations() throws {
        var fixed = [Int](repeating: 0, count: 7), inversions = [Int](repeating: 0, count: 16)
        func visit(_ prefix: [Int], _ rest: [Int], _ k: Int) {
            if rest.isEmpty {
                fixed[prefix.indices.filter { prefix[$0] == $0 }.count] += 1
                inversions[k] += 1
                return
            }
            for v in rest {
                visit(prefix + [v], rest.filter { $0 != v }, k + prefix.filter { $0 > v }.count)
            }
        }
        visit([], Array(0..<6), 0)
        try check(T.fixedPoints(size: 6), counts: fixed)
        try check(T.inversions(size: 6), counts: inversions)
        try check(T.fixedPoints(size: 0), counts: [1])
        try check(T.inversions(size: 1), counts: [1])
        let tail = try T.fixedPoints(size: 200).tails(at: 198)
        #expect(abs(tail.logUpper + 863.2319871924054) < 1e-11)
    }

    @Test("游程與擲骰總和")
    func runsAndDice() throws {
        var runs = [Int](repeating: 0, count: 9)
        for i in 0..<256 where i.nonzeroBitCount == 3 {
            runs[1 + (((i >> 1) ^ i) & 127).nonzeroBitCount] += 1
        }
        try check(T.runs(firstCount: 3, secondCount: 5), counts: runs)
        try check(T.runs(firstCount: 0, secondCount: 5), counts: [0, 1])
        try check(T.diceSum(dice: 2, sides: 6), counts: [0, 0, 1, 2, 3, 4, 5, 6, 5, 4, 3, 2, 1])
        try check(T.diceSum(dice: 0, sides: 6), counts: [1])
        try check(T.diceSum(dice: 3, sides: 1), counts: [0, 0, 0, 1])
    }

    private func check(_ d: T, counts: [Int]) throws {
        let n = Double(counts.reduce(0,+))
        for i in counts.indices { #expect(abs(try d.probability(of: i) - Double(counts[i]) / n) < 5e-14) }
        #expect(abs(try d.cdf(counts.count) - 1) < 1e-15)
        try checkIntegerDraws(d)
    }

    @Test("檢查尺寸、工作量與整數溢位")
    func invalid() {
        #expect(throws: ProbabilityError.self) { try T.wilcoxonSignedRank(size: .max) }
        #expect(throws: ProbabilityError.self) { try T.mannWhitney(firstCount: 1, secondCount: .max) }
        #expect(throws: ProbabilityError.self) { try T.runs(firstCount: .max, secondCount: .min) }
        #expect(throws: ProbabilityError.self) { try T.fixedPoints(size: -1) }
        #expect(throws: ProbabilityError.self) { try T.inversions(size: .max) }
        #expect(throws: ProbabilityError.self) { try T.diceSum(dice: .max, sides: 6) }
    }
}
