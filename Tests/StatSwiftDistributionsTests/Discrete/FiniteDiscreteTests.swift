import Foundation
import StatSwiftDistributions
import Testing

struct DiscreteReference {
    let law: any IntegerLaw
    let k: Int
    let mass: Double
    let lower: Double
    let upper: Double
    let q70: Int
    let mean: Double
    let variance: Double

    init(_ law: any IntegerLaw, _ k: Int, _ mass: Double, _ lower: Double, _ upper: Double,
         _ q70: Int, _ mean: Double, _ variance: Double) {
        self.law = law
        self.k = k
        self.mass = mass
        self.lower = lower
        self.upper = upper
        self.q70 = q70
        self.mean = mean
        self.variance = variance
    }

    func check(tolerance: Double = 2e-12) throws {
        let p = try law.logProbability(of: k), tails = try law.tails(at: k)
        let moments = try law.moments()
        #expect(abs(p - mass) < tolerance, "\(law)")
        #expect(abs(tails.logLower - lower) < tolerance, "\(law)")
        #expect(abs(tails.logUpper - upper) < tolerance, "\(law)")
        #expect(abs(try #require(moments.mean) - mean) < tolerance * max(1, abs(mean)))
        #expect(abs(try #require(moments.variance) - variance) < tolerance * max(1, variance))
        let lo = try law.quantile(0.7), hi = try law.quantile(0.3, upperTail: true)
        #expect(lo == q70 && hi == q70)
        try checkIntegerDraws(law)
    }
}

func checkIntegerDraws(_ law: any IntegerLaw, count: Int = 24) throws {
    var a = SimulationRNG(seed: 114514), b = a
    let draws = try law.sample(count: count, using: &a)
    let replicas = try law.sample(count: count, using: &b)
    #expect(draws == replicas)
    for x in draws {
        let lp = try law.logProbability(of: x)
        #expect(lp.isFinite && lp <= 0)
    }
}

func checkUpperQuantile(_ law: any IntegerLaw, p: Double = 1e-28) throws {
    let q = try law.quantile(p, upperTail: true)
    let above = try law.tails(at: q), below = try law.tails(at: q - 1)
    #expect(above.logUpper <= log(p) && below.logUpper > log(p))
}

@Suite("有限離散分配")
struct FiniteDiscreteTests {
    typealias F = FiniteDiscreteDistribution

    @Test("點質量、伯努利與完整的整數範圍")
    func elementary() throws {
        for x in [Int.min, -1, 0, Int.max] {
            let point = F.pointMass(value: x)
            #expect(try point.probability(of: x) == 1)
            #expect(try point.quantile(0) == x)
            #expect(try point.quantile(0, upperTail: true) == x)
            #expect(try point.moments().variance == 0)
            try checkIntegerDraws(point)
        }
        for p in [0.0, 1e-200, 0.3, 1.0] {
            let law = F.bernoulli(probability: p)
            #expect(try law.tails(at: 0).logUpper == log(p))
            #expect(try law.quantile(0) == (p == 1 ? 1 : 0))
            #expect(try law.quantile(1) == (p == 0 ? 0 : 1))
            #expect(try law.moments().variance == p * (1 - p))
            try checkIntegerDraws(law)
        }
        let d = F.uniform(lower: .min, upper: .max)
        #expect(try d.quantile(0.5) == -1)
        #expect(try d.quantile(0.5, upperTail: true) == -1)
        #expect(try d.quantile(0x1p-64, upperTail: true) == Int.max - 1)
        #expect(try d.quantile(Double.leastNonzeroMagnitude, upperTail: true) == Int.max)
        #expect(try d.moments().mean == -0.5)
        #expect(try d.tails(at: 0).lower == 0.5)
        #expect(try d.tails(at: Int.max - 1).logUpper == -64 * log(2.0))
        try checkIntegerDraws(d)
        let u = F.uniform(lower: -3, upper: 4)
        #expect(try u.quantile(0.375) == -1)
        #expect(try u.quantile(0.625, upperTail: true) == -1)
        #expect(try u.quantile(0.375.nextUp) == 0)
        #expect(try u.moments().variance == 5.25)
    }

    @Test("與 SciPy 的 nhypergeom、betabinom 對照")
    func urns() throws {
        try DiscreteReference(F.negativeHypergeometric(population: 20, marked: 8, target: 4), 5,
                              -1.919354717150673, -0.6254729521739794, -0.7657357989703514,
                              7, 16.0 / 3, 56.0 / 9).check()
        try DiscreteReference(F.betaBinomial(trials: 22, alpha: 2.3, beta: 4.8), 6,
                              -2.4048059718359402, -0.7258527795188138, -0.6614774485609832,
                              9, 7.126760563380282, 17.309440366770264).check()
        let law = F.betaBinomial(trials: 800, alpha: 1, beta: 1)
        #expect(abs(try law.probability(of: 770) - 1.0 / 801) < 1e-15)
        let skew = F.betaBinomial(trials: 700, alpha: 1.5, beta: 800)
        try checkUpperQuantile(skew, p: 1e-210)
        #expect(try skew.tails(at: 699).logUpper < -900)
    }

    @Test("逐一列舉未放回抽樣，包含不需抽取的情形")
    func enumerateUrns() throws {
        for n in 1...7 {
            for m in 0...n {
                for r in 0...m {
                    let d = F.negativeHypergeometric(population: n, marked: m, target: r)
                    var counts = [Double](repeating: 0, count: n - m + 1)
                    for mask in 0..<(1 << n) where mask.nonzeroBitCount == m {
                        var draws = 0
                        while (mask & ((1 << draws) - 1)).nonzeroBitCount < r { draws += 1 }
                        counts[draws - r] += 1
                    }
                    for k in counts.indices {
                        #expect(abs(try d.probability(of: k) - counts[k] / counts.reduce(0,+)) < 1e-13)
                    }
                }
            }
        }
    }

    @Test("無效的參數、機率和界外觀測值")
    func invalid() throws {
        for d: F in [.uniform(lower: 1, upper: 0), .bernoulli(probability: .nan),
                     .betaBinomial(trials: -1, alpha: 1, beta: 1),
                     .betaBinomial(trials: 1, alpha: 0, beta: 2),
                     .negativeHypergeometric(population: 5, marked: 6, target: 1),
                     .negativeHypergeometric(population: 5, marked: 2, target: 3)] {
            #expect(throws: ProbabilityError.self) { try d.cdf(.min) }
            #expect(throws: ProbabilityError.self) { try d.moments() }
        }
        let d = F.betaBinomial(trials: 0, alpha: 2, beta: 3)
        #expect(try d.probability(of: Int.max) == 0)
        #expect(try d.probability(of: Int.min) == 0)
        #expect(throws: ProbabilityError.self) { try d.quantile(.nan) }
        #expect(throws: ProbabilityError.self) { try d.quantile(-0.1) }
    }
}
