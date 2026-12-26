import Foundation
import StatSwiftDistributions
import Testing

@Suite("大形狀參數時的尾機率與分位數")
struct LargeShapeTests {
    // 以 Validation/large_shape.py 積分 t 密度並反求分位數。
    static let reference: [(Double, Double, Double)] = [
        (30, 0.02967115644802523598596, 2.042272456301238309959),
        (1e6, 0.02499803379263489326658, 1.959966356814107035259),
        (1e9, 0.02499789528686479547133, 1.959963986912325468646),
        (1e12, 0.02499789514835907849787, 1.959963984542426506755),
        (1e15, 0.02499789514822057278095, 1.959963984540056607796),
        (1e18, 0.02499789514822043427523, 1.959963984540054237897),
    ]

    @Test("極大自由度時上下尾、位置尺度與反分位數保留小側的資訊", arguments: reference)
    func student(_ df: Double, _ upper: Double, _ quantile: Double) throws {
        let law = ContinuousDistribution.studentT(degreesOfFreedom: df)
        let t = try law.tails(at: 1.96)
        #expect(abs(t.logUpper - log(upper)) < 2e-13)
        #expect(abs(t.upper - upper) < 5e-15)
        #expect(try law.tails(at: -1.96).logLower == t.logUpper)
        #expect(abs(try law.quantile(0.975) - quantile) < 2e-13)
        #expect(abs(try law.quantile(0.025, upperTail: true) - quantile) < 2e-13)
        #expect(abs(try law.quantile(0.025) + quantile) < 2e-13)
        let shifted = ContinuousDistribution.studentT(degreesOfFreedom: df, location: -5, scale: 2)
        #expect(abs(try shifted.quantile(0.975) - (-5 + 2 * quantile)) < 4e-13)
        if df >= 1e6 { #expect(2 * t.upper < 0.05) }
    }

    @Test("t 的平方和倒數分別對應兩種 F 分配", arguments: reference)
    func fisher(_ df: Double, _ upper: Double, _ quantile: Double) throws {
        let f = ContinuousDistribution.fisherF(numerator: 1, denominator: df)
        let reciprocal = ContinuousDistribution.fisherF(numerator: df, denominator: 1)
        let x = 1.96 * 1.96
        #expect(abs(try f.tails(at: x).upper - 2 * upper) < 1e-14)
        #expect(abs(try reciprocal.tails(at: 1 / x).lower - 2 * upper) < 1e-14)
        #expect(abs(try f.quantile(0.95) - quantile * quantile) < 1e-12)
    }

    @Test("以精確的貝他分配恆等式核對接近端點的兩個方向")
    func betaIdentity() throws {
        for a in [1e6, 1e9, 1e12, 1e15] {
            let x = 1 - 4 / a
            let y = 1 - x
            // I_x(a,2) = x^a [1+a(1−x)]，採傳給套件的實際二進位輸入。
            let exact = a * log1p(-y) + log1p(a * y)
            let left = try ContinuousDistribution.beta(alpha: a, beta: 2).tails(at: x)
            let right = try ContinuousDistribution.beta(alpha: 2, beta: a).tails(at: y)
            #expect(abs(left.logLower - exact) < 3e-13)
            #expect(abs(right.logUpper - exact) < 3e-13)
        }
    }

    @Test("連分數兩側都能保留有限的對數上尾")
    func smallTails() throws {
        let d = ContinuousDistribution.studentT(degreesOfFreedom: 1e18)
        let tails = try d.tails(at: 40)
        #expect(tails.upper == 0)
        #expect(abs(tails.logUpper + 804.6084420137532) < 5e-11)
        let threshold = sqrt(3.0)
        let row = try [threshold - 1e-7, threshold, threshold + 1e-7].map { try d.tails(at: $0).logUpper }
        #expect(row[0] > row[1] && row[1] > row[2])
        for p in [1e-20, 1e-100, 1e-280] {
            let q = try d.quantile(p, upperTail: true)
            #expect(abs(try d.tails(at: q).logUpper - log(p)) < 5e-11)
        }
    }
}
