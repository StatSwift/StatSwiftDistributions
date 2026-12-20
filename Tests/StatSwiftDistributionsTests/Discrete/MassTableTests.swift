import Foundation
import StatSwiftDistributions
import Testing

@Suite("有限機率質量表")
struct MassTableTests {
    typealias T = DiscreteMassTable

    private func check(_ d: T, counts: [Int], first: Int = 0) throws {
        let z = Double(counts.reduce(0, +))
        var cdf = 0.0, firstMoment = 0.0, secondMoment = 0.0
        for i in counts.indices {
            let x = first + i, p = Double(counts[i]) / z
            firstMoment += Double(x) * p
            secondMoment += Double(x * x) * p
            cdf += p
            #expect(abs(try d.probability(of: x) - p) < 5e-14)
            #expect(abs(try d.cdf(x) - cdf) < 5e-14)
            if p > 0 {
                #expect(try d.quantile(cdf - p / 2) == x)
                #expect(try d.quantile(1 - cdf + p / 2, upperTail: true) == x)
            }
        }
        let moments = try d.moments()
        #expect(abs(try #require(moments.mean) - firstMoment) < 1e-12)
        #expect(abs(try #require(moments.variance) - (secondMoment - firstMoment * firstMoment)) < 1e-12)
        #expect(try d.cdf(Int.min) == 0)
        #expect(try d.cdf(Int.max) == 1)
        #expect(try d.quantile(0) == d.support.first)
        #expect(try d.quantile(0, upperTail: true) == d.support.last)
        try checkIntegerDraws(d)
    }

    @Test("類別值可重複、無序或相隔很遠，容許極端權重")
    func categories() throws {
        let d = try T.categorical(values: [5, 1, 0, 5, 4, -1], weights: [1, 3, 2, 3, 0, 1])
        #expect(d.support == [-1, 0, 1, 5])
        try check(d, counts: [1, 2, 3, 0, 0, 0, 4], first: -1)
        let extremes = try T.categorical(values: [Int.min, Int.max, 7],
                                         weights: [1e308, 1e308, 1e-300])
        #expect(abs(try extremes.logProbability(of: 7) + 608 * log(10.0) + log(2.0)) < 1e-12)
        #expect(try extremes.quantile(0.5) == Int.min)
        let rare = try T.categorical(values: [1, 2], weights: [1e308, 1e-300])
        #expect(abs(try rare.tails(at: 1).logUpper + 608 * log(10.0)) < 1e-12)
        let adjacent = try T.categorical(values: [Int.max - 1, Int.max], weights: [1, 1])
        #expect(try adjacent.moments().variance == 0.25)
        #expect(throws: ProbabilityError.self) { try d.quantile(.nan) }
    }

    @Test("與 SciPy 的卜瓦松二項、非中央超幾何和有限 Zipf 對照")
    func scipy() throws {
        try DiscreteReference(T.poissonBinomial(probabilities: [0.1, 0.3, 0.6, 0.9]), 2,
                              -0.7252572344781789, -0.23876493221716646, -1.5492839896143535,
                              2, 1.9, 0.63).check()
        try DiscreteReference(T.fisherNoncentralHypergeometric(population: 20, marked: 8, draws: 7, odds: 2.5),
                              4, -1.003171700360965, -0.31884502058119885, -1.2982402934706818,
                              4, 3.860227373649524, 1.1384202104634096).check()
        try DiscreteReference(T.walleniusNoncentralHypergeometric(population: 20, marked: 8, draws: 7, odds: 2.5),
                              4, -0.9998571206460178, -0.42644483598914473, -1.0579288297224716,
                              5, 4.074910152141477, 1.1234340135605902).check()
        try DiscreteReference(T.zipf(maximum: 20, exponent: 1.6), 4, -2.9180194830017943,
                              -0.22301700163951566, -1.6099442713419039,
                              3, 3.1862160044497316, 14.065221444599775).check()
        let rare = try T.poissonBinomial(probabilities: [Double](repeating: 1e-20, count: 200))
        #expect(abs(try rare.tails(at: 199).logUpper + 4000 * log(10.0)) < 1e-9)
        try checkUpperQuantile(rare, p: 1e-230)
        let shifted = try T.zipf(maximum: 3, exponent: 1, offset: 1)
        try check(shifted, counts: [6, 4, 3], first: 1)
        let firstDigit = try T.benford(base: 10)
        #expect(abs(try firstDigit.cdf(3) - log10(4.0)) < 1e-15)
        try checkIntegerDraws(firstDigit)
    }

    @Test("非中央超幾何的等權特例、抽光母體及確定試驗")
    func neutral() throws {
        for draws in 0...10 {
            let hyper = CountDistribution.hypergeometric(population: 10, marked: 6, draws: draws)
            let cases = try [T.fisherNoncentralHypergeometric(population: 10, marked: 6, draws: draws, odds: 1),
                             T.walleniusNoncentralHypergeometric(population: 10, marked: 6, draws: draws, odds: 1)]
            for d in cases {
                for k in 0...draws {
                    let delta = try d.probability(of: k) - hyper.probability(of: k)
                    #expect(abs(delta) < 2e-14)
                }
            }
        }
        try check(T.poissonBinomial(probabilities: [1, 0, 1, 0.5]), counts: [0, 0, 1, 1])
        try check(T.poissonBinomial(probabilities: []), counts: [1])
    }

    @Test("完整列舉四類中等機率有放回抽樣四次")
    func enumerateSamples() throws {
        var occupied = [Int](repeating: 0, count: 5), second = occupied
        var repeatTime = [Int](repeating: 0, count: 6)
        for code in 0..<256 {
            let sample = (0..<4).map { 1 + ((code >> (2 * $0)) & 3) }
            occupied[Set(sample).count] += 1
            second[sample.sorted()[1]] += 1
            var seen = Set<Int>(), first = 5
            for (i, value) in sample.enumerated() where !seen.insert(value).inserted {
                first = i + 1
                break
            }
            repeatTime[first] += 1
        }
        try check(T.occupiedCategories(categories: 4, draws: 4), counts: occupied)
        try check(T.uniformOrderStatistic(maximum: 4, draws: 4, rank: 2), counts: second)
        try check(T.firstRepeat(categories: 4), counts: repeatTime)
        try check(T.occupiedCategories(categories: 1, draws: 0), counts: [1])
        try check(T.ewens(sampleSize: 5, concentration: 1), counts: [0, 24, 50, 35, 10, 1])
    }

    @Test("不合法或超出計算上限時擲錯，不配置過大陣列")
    func invalid() {
        let invalid: [() throws -> T] = [
            { try T.categorical(values: [1], weights: []) },
            { try T.categorical(values: [1], weights: [0]) },
            { try T.categorical(values: [1, 2], weights: [1, -.infinity]) },
            { try T.benford(base: 1) }, { try T.zipf(maximum: .max, exponent: 1.1) },
            { try T.zipf(maximum: 8, exponent: 1.1, offset: -1) },
            { try T.poissonBinomial(probabilities: [1.2]) },
            { try T.fisherNoncentralHypergeometric(population: 3, marked: 1, draws: 1, odds: .nan) },
            { try T.walleniusNoncentralHypergeometric(population: 3, marked: 1, draws: 4, odds: 1) },
            { try T.occupiedCategories(categories: 10, draws: .max) },
            { try T.uniformOrderStatistic(maximum: 6, draws: 4, rank: 5) },
            { try T.firstRepeat(categories: .max) }, { try T.ewens(sampleSize: 3, concentration: 0) }
        ]
        for build in invalid { #expect(throws: ProbabilityError.self) { try build() } }
    }
}
