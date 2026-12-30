import Foundation
import StatSwiftDistributions
import Testing

@Suite("多元常態與多元 t 的矩形機率")
struct RectangleProbabilityTests {
    typealias Law = EllipticalDistribution

    private func autoregressive(_ d: Int, _ r: Double) -> [[Double]] {
        (0..<d).map { i in (0..<d).map { j in pow(r, Double(abs(i - j))) } }
    }

    private func equal(_ d: Int, _ r: Double) -> [[Double]] {
        (0..<d).map { i in (0..<d).map { j in i == j ? 1 : r } }
    }

    private func law(_ matrix: [[Double]], _ df: Double? = nil) throws -> Law {
        let zero = [Double](repeating: 0, count: matrix.count)
        guard let df else { return try .normal(mean: zero, covariance: matrix) }
        return try .studentT(degreesOfFreedom: df, location: zero, scale: matrix)
    }

    @Test("五、十、二十維的估計落在回報誤差內，參考值由 Validation/references/rectangle_probability.py 產生")
    func lattice() throws {
        let rows: [(Int, Double?, Double, Double)] = [
            (5, nil, 0.592551490270156, 1e-5), (5, 7, 0.535109720339640, 5e-5),
            (10, nil, 0.399596547897208, 5e-5), (10, 7, 0.367123899483715, 1e-4),
            (20, nil, 0.178482056706656, 1e-4), (20, 7, 0.201897233972269, 1e-4)
        ]
        for (d, df, expected, tolerance) in rows {
            let upper = (0..<d).map { 1 + 2 * Double($0) / Double(d - 1) }
            let r = try law(autoregressive(d, 0.6), df).rectangleProbability(
                lower: [Double](repeating: -1.5, count: d), upper: upper, absoluteTolerance: tolerance
            )
            #expect(r.converged && r.method == .lattice, "\(d)")
            #expect(r.errorEstimate <= tolerance, "\(d)")
            #expect(abs(r.value - expected) <= r.errorEstimate, "\(d)")
        }
    }

    @Test("二、三維的確定性求積，含 R mvtnorm 文件的三維算例")
    func quadrature() throws {
        let correlation: [[Double]] = [[1, 0.6, 1.0 / 3], [0.6, 1, 11.0 / 15], [1.0 / 3, 11.0 / 15, 1]]
        let open = [Double](repeating: -.infinity, count: 3)
        let normal = try law(correlation).rectangleProbability(lower: open, upper: [1, 4, 2])
        #expect(normal.method == .quadrature && normal.converged)
        #expect(abs(normal.value - 0.827984897456833) < 1e-13)
        let t = try law(correlation, 5).rectangleProbability(lower: open, upper: [1, 4, 2])
        #expect(abs(t.value - 0.791453793811928) <= t.errorEstimate)

        let pair = autoregressive(2, -0.7), two = [Double](repeating: -.infinity, count: 2)
        let p = try law(pair).rectangleProbability(lower: two, upper: [0.5, 1.2])
        #expect(abs(p.value - 0.577918150871023) < 1e-13)
        let q = try law(pair, 3).rectangleProbability(lower: two, upper: [0.5, 1.2])
        #expect(abs(q.value - 0.525637981957784) < 1e-13)
        #expect(q.method == .quadrature)
        // 遠尾仍保有相對精度。
        let tail = try law(pair).rectangleProbability(lower: [4, 5], upper: [6, 9])
        #expect(abs(tail.value / 4.048697369069689e-33 - 1) < 1e-11)
    }

    @Test("相關為 1/2 的象限機率為 1/(k+1)，三維象限符合反正弦公式")
    func orthants() throws {
        for d in [2, 3, 5, 10] {
            for df in [nil, 4.0] as [Double?] {
                let r = try law(equal(d, 0.5), df).rectangleProbability(
                    lower: [Double](repeating: 0, count: d), upper: [Double](repeating: .infinity, count: d)
                )
                #expect(r.converged)
                #expect(abs(r.value - 1 / Double(d + 1)) <= r.errorEstimate + 1e-14, "\(d)")
            }
        }
        let a = 0.3, b = -0.4, c = 0.5
        let r = try law([[1, a, b], [a, 1, c], [b, c, 1]]).rectangleProbability(
            lower: [0, 0, 0], upper: [.infinity, .infinity, .infinity]
        )
        let arcsine = 0.125 + (asin(a) + asin(b) + asin(c)) / (4 * Double.pi)
        #expect(abs(r.value - arcsine) < 1e-13)
    }

    @Test("位置、尺度與座標順序不影響機率，無界座標可以邊際化")
    func transformations() throws {
        let base = try law([[1, 0.5], [0.5, 1]]).rectangleProbability(lower: [-1, -0.5], upper: [0.3, 2])
        let moved = try Law.normal(mean: [10, -3], covariance: [[4, 3], [3, 9]])
            .rectangleProbability(lower: [8, -4.5], upper: [10.6, 3])
        #expect(abs(base.value - moved.value) < 1e-14)
        let swapped = try law([[1, 0.5], [0.5, 1]]).rectangleProbability(lower: [-0.5, -1], upper: [2, 0.3])
        #expect(abs(base.value - swapped.value) < 1e-14)

        let wide = try law([[1, 0.9, 0.5], [0.9, 1, 0.4], [0.5, 0.4, 1]])
            .rectangleProbability(lower: [-1, -.infinity, -0.5], upper: [0.3, .infinity, 2])
        #expect(abs(base.value - wide.value) < 1e-14)
        let single = try law(equal(4, 0.2), 6).rectangleProbability(
            lower: [-.infinity, -.infinity, 1, -.infinity], upper: [.infinity, .infinity, 3, .infinity]
        )
        let t = ContinuousDistribution.studentT(degreesOfFreedom: 6)
        #expect(single.method == .univariate)
        #expect(abs(single.value - (try t.cdf(3) - t.cdf(1))) < 1e-15)
        // 分割矩形後機率可加。
        let left = try law([[1, 0.5], [0.5, 1]]).rectangleProbability(lower: [-1, -0.5], upper: [0, 2])
        let right = try law([[1, 0.5], [0.5, 1]]).rectangleProbability(lower: [0, -0.5], upper: [0.3, 2])
        #expect(abs(left.value + right.value - base.value) < 1e-14)
    }

    @Test("t 的自由度增大時收斂到常態")
    func largeDegrees() throws {
        let lower = [-1.0, -2], upper = [1.5, 0.5], matrix = autoregressive(2, 0.4)
        let normal = try law(matrix).rectangleProbability(lower: lower, upper: upper).value
        // 差距的首項與 1/ν 成正比。
        let first = try law(matrix, 1e4).rectangleProbability(lower: lower, upper: upper).value - normal
        for df in [1e5, 1e7, 1e12] {
            let r = try law(matrix, df).rectangleProbability(lower: lower, upper: upper)
            #expect(abs((r.value - normal) - first * 1e4 / df) < 1e-9)
            #expect(r.converged)
        }
        let many = [Double](repeating: 0, count: 5), top = [Double](repeating: 2, count: 5)
        let a = try law(equal(5, 0.3), 1e8).rectangleProbability(lower: many, upper: top)
        let b = try law(equal(5, 0.3)).rectangleProbability(lower: many, upper: top)
        #expect(abs(a.value - b.value) <= a.errorEstimate + b.errorEstimate)
    }

    @Test("種子固定時可重現，未達容許差時回報狀態")
    func status() throws {
        let d = 6, target = try law(equal(d, 0.3))
        let lower = [Double](repeating: -1, count: d), upper = [Double](repeating: 1, count: d)
        let a = try target.rectangleProbability(lower: lower, upper: upper, absoluteTolerance: 1e-4)
        let repeated = try target.rectangleProbability(lower: lower, upper: upper, absoluteTolerance: 1e-4)
        #expect(a == repeated)
        let other = try target.rectangleProbability(lower: lower, upper: upper, absoluteTolerance: 1e-4, seed: 7)
        #expect(a.value != other.value && abs(a.value - other.value) < 2e-4)
        let short = try target.rectangleProbability(
            lower: lower, upper: upper, absoluteTolerance: 1e-12, maximumEvaluations: 5_000
        )
        #expect(!short.converged && short.evaluations <= 5_000 && short.errorEstimate > 1e-12)
    }

    @Test("退化矩形與無效輸入")
    func boundaries() throws {
        let target = try law(equal(3, 0.2))
        let open = [Double](repeating: Double.infinity, count: 3)
        #expect(try target.rectangleProbability(lower: open.map(-), upper: open).value == 1)
        #expect(try target.rectangleProbability(lower: [0, 1, 0], upper: [1, 1, 1]).value == 0)
        #expect(throws: ProbabilityError.self) { try target.rectangleProbability(lower: [0, 2, 0], upper: [1, 1, 1]) }
        #expect(throws: ProbabilityError.self) { try target.rectangleProbability(lower: [0, 0], upper: [1, 1]) }
        #expect(throws: ProbabilityError.self) { try target.rectangleProbability(lower: [0, .nan, 0], upper: [1, 1, 1]) }
        #expect(throws: ProbabilityError.self) {
            try target.rectangleProbability(lower: [0, 0, 0], upper: [1, 1, 1], absoluteTolerance: 0)
        }
    }
}
