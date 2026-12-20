import Foundation
import StatSwiftDistributions
import Testing

@Suite("球面、球體與正交標架")
struct DirectionalTests {
    private func checkDirection(_ law: any VectorLaw, mean: [Double], covariance: [[Double]]) throws {
        var first = SimulationRNG(seed: 587), second = first
        let sample = try law.sample(count: 3, using: &first)
        let replay = try law.sample(count: 3, using: &second)
        let ll = try law.logLikelihood(sample)
        #expect(sample == replay && ll.isFinite)
        var sums = [Double](repeating: 0, count: mean.count), squares = sums, cross = 0.0
        var lengthError = 0.0
        let n = 12_000
        for _ in 0..<n {
            let draw = try law.sample(using: &first)
            var length = 0.0
            for i in draw.indices {
                let e = draw[i] - mean[i]
                sums[i] += e
                squares[i] += e * e
                length += draw[i] * draw[i]
            }
            cross += (draw[0] - mean[0]) * (draw[1] - mean[1])
            lengthError = max(lengthError,abs(length - 1))
        }
        #expect(lengthError < 1e-12)
        for i in mean.indices {
            #expect(abs(sums[i] / Double(n)) < 6 * sqrt(covariance[i][i] / Double(n)))
            #expect(abs(squares[i] / Double(n) - covariance[i][i]) < 0.11 * covariance[i][i])
        }
        #expect(abs(cross / Double(n) - covariance[0][1]) < 0.1 * sqrt(covariance[0][0] * covariance[1][1]))
    }

    @Test("均勻球面用面積，均勻球體用體積")
    func sphereAndBall() throws {
        let sphere = try UniformSphereDistribution(dimension: 3, radius: 2)
        let ball = try UniformBallDistribution(dimension: 3, radius: 2)
        let f = try sphere.density(at: [0,2,0]), g = try ball.density(at: [0,0,1])
        #expect(abs(f * 16 * Double.pi - 1) < 1e-14)
        #expect(abs(g * 32 * Double.pi / 3 - 1) < 1e-14)
        let inside = try sphere.density(at: [0,0,1]), outside = try ball.density(at: [0,0,3])
        #expect(inside == 0 && outside == 0)
        let unit = try UniformSphereDistribution(dimension: 4)
        try checkDirection(unit, mean: unit.mean, covariance: unit.covariance)
        var a = SimulationRNG(seed: 199), b = a
        let s = try ball.sample(count: 5_000, using: &a), again = try ball.sample(count: 5_000, using: &b)
        let variance = s.map { $0[0] * $0[0] }.reduce(0,+) / 5_000
        #expect(s == again && abs(variance - ball.covariance[0][0]) < 0.055)
        #expect(s.allSatisfy { $0.reduce(0.0) { $0 + $1 * $1 } <= 4 })
        #expect(throws: ProbabilityError.self) { try UniformSphereDistribution(dimension: 0) }
        #expect(throws: ProbabilityError.self) { try UniformBallDistribution(dimension: Int.max) }
        #expect(throws: ProbabilityError.self) { try ball.logDensity(at: [1,2]) }
        #expect(throws: ProbabilityError.self) { try sphere.logDensity(at: [0,.nan,1]) }
    }

    @Test("von Mises–Fisher 對照 SciPy，涵蓋極小與巨大集中度")
    func vonMisesFisher() throws {
        let fixtures: [(Int,Double,Double,Double)] = [
            (2,0.001,-1.8368773164093297,0.0004999999375000102),
            (2,4,-0.26284986192480453,0.8635226110245507),
            (3,7.5,0.17702626003529076,0.866667278471495),
            (5,14.3,1.7172604437507317,0.8653977601337249),
            (10,90,12.066673664912514,0.9509827148866964),
            (4,100_000,14.512576347857248,0.9999850000375005),
            (11,700,23.580312227346894,0.992877580028142),
            (21,800,48.523631151231484,0.987570398071671)
        ]
        for (d,k,f,m) in fixtures {
            var axis = [Double](repeating: 0, count: d)
            axis[0] = 1
            let law = try VonMisesFisherDistribution(meanDirection: axis, concentration: k)
            let actual = try law.logDensity(at: axis)
            #expect(abs(actual - f) < 2e-10 && abs(law.mean[0] - m) < 1e-12)
        }
        let general = try VonMisesFisherDistribution(meanDirection: [-0.6,0.8,0,0], concentration: 6.7)
        let concentrated = try VonMisesFisherDistribution(meanDirection: [1,0], concentration: 1e5)
        let flat = try VonMisesFisherDistribution(meanDirection: [0,1,0], concentration: 0)
        for law in [general,concentrated,flat] {
            try checkDirection(law, mean: law.mean, covariance: law.covariance)
        }
        let wrong = try general.density(at: [1,1,1,1])
        #expect(wrong == 0)
        #expect(throws: ProbabilityError.self) {
            try VonMisesFisherDistribution(meanDirection: [1,1], concentration: 2)
        }
        #expect(throws: ProbabilityError.self) { try general.density(at: []) }
    }

    @Test("球面冪次分配以貝他亂數給定軸向投影")
    func powerSpherical() throws {
        let law = try PowerSphericalDistribution(meanDirection: [0.6,0.8,0,0,0], concentration: 2.3)
        let f = try law.logDensity(at: [0,0,1,0,0]), opposite = try law.density(at: [-0.6,-0.8,0,0,0])
        #expect(abs(f + 3.5299651659688625) < 1e-13 && opposite == 0)
        try checkDirection(law, mean: law.mean, covariance: law.covariance)
        #expect(throws: ProbabilityError.self) {
            try PowerSphericalDistribution(meanDirection: [1,0], concentration: -1)
        }
    }

    @Test("Bingham 正規化與共變異數對照球面雙重積分")
    func bingham() throws {
        let law = try BinghamDistribution(concentrations: [1.25,-3,0.5])
        let f = try law.logDensity(at: [1,0,0]), g = try law.logDensity(at: [-1,0,0])
        #expect(abs(f + 1.380375199117771) < 1e-13 && f == g)
        let integrals = [7.116629503701364,1.6899631394021313,5.072383661911656]
        for i in 0..<3 { #expect(abs(law.covariance[i][i] - integrals[i] / 13.87897630501515) < 1e-13) }
        let rotated = try BinghamDistribution(concentrations: [21.25,17,20.5],
                                              axes: [[0.6,0.8,0],[-0.8,0.6,0],[0,0,1]])
        let rotatedLog = try rotated.logDensity(at: [0.6,0.8,0])
        #expect(abs(rotatedLog - f) < 1e-13)
        try checkDirection(rotated, mean: rotated.mean, covariance: rotated.covariance)
        let extreme = try BinghamDistribution(concentrations: [0,-500,-500])
        let peak = try extreme.logDensity(at: [1,0,0])
        #expect(peak.isFinite && extreme.covariance[0][0] > 0.99)
        let outside = try law.logDensity(at: [0,0,0])
        #expect(outside == -.infinity)
        #expect(throws: ProbabilityError.self) { try BinghamDistribution(concentrations: [0,501]) }
        #expect(throws: ProbabilityError.self) {
            try BinghamDistribution(concentrations: [1,2], axes: [[1,0],[1,0]])
        }
    }

    @Test("角中央高斯的尺度不變性與平面二階動差")
    func angularGaussian() throws {
        let law = try AngularCentralGaussianDistribution(scale: [[4,0],[0,1]])
        let other = try AngularCentralGaussianDistribution(scale: [[16,0],[0,4]])
        let f = try law.density(at: [1,0]), g = try other.density(at: [1,0])
        #expect(abs(f - 1 / Double.pi) < 1e-14 && abs(f - g) < 1e-14)
        let planar = try law.covariance(tolerance: 1e-10)
        #expect(abs(planar[0][0] - 2.0/3) < 1e-10 && abs(planar[1][1] - 1.0/3) < 1e-10)
        try checkDirection(law, mean: law.mean, covariance: planar)
        let s = [[2,0.3,-0.7],[0.3,1.4,0.2],[-0.7,0.2,3]]
        let general = try AngularCentralGaussianDistribution(scale: s)
        let cov = try general.covariance(tolerance: 1e-10)
        #expect(abs(cov[0][0] - 0.3236263413825238) < 1e-10)
        #expect(abs(cov[0][2] + 0.0630165662730467) < 1e-10)
        #expect(abs(cov[1][2] - 0.0223647894031232) < 1e-10)
        #expect(abs(cov[0][0] + cov[1][1] + cov[2][2] - 1) < 1e-10)
        try checkDirection(general, mean: general.mean, covariance: cov)
        #expect(throws: ProbabilityError.self) { try general.covariance(tolerance: -1) }
        #expect(throws: ProbabilityError.self) { try AngularCentralGaussianDistribution(scale: [[1,1],[1,1]]) }
    }

    @Test("Stiefel 流形的欄向量依序在正交補空間均勻抽樣")
    func stiefel() throws {
        let law = try UniformStiefelDistribution(rows: 3, columns: 2)
        let eye = [[1.0,0],[0,1],[0,0]]
        let f = try law.density(at: eye)
        #expect(abs(f * 8 * Double.pi * Double.pi - 1) < 1e-14)
        let outside = try law.density(at: [[1,0],[1,0],[0,0]])
        #expect(outside == 0)
        var first = SimulationRNG(seed: 723), second = first
        for dist in [law,try UniformStiefelDistribution(rows: 4, columns: 4)] {
            let a = try dist.sample(count: 1_500, using: &first), b = try dist.sample(count: 1_500, using: &second)
            let ll = try dist.logLikelihood(a)
            let variance = try #require(try dist.covariance(between: (0,1), and: (0,1)))
            let empirical = a.map { $0[0][1] * $0[0][1] }.reduce(0,+) / 1_500
            #expect(a == b && ll.isFinite && abs(empirical - variance) < 0.03)
        }
        #expect(throws: ProbabilityError.self) { try UniformStiefelDistribution(rows: 2, columns: 3) }
        #expect(throws: ProbabilityError.self) { try law.density(at: [[1]]) }
    }
}
