import Foundation

enum IrwinHallLaw {
    /// 令 Hₘ 是 m 項和的密度或 CDF。用非負組合遞迴，避開交錯二項和的相消。
    /// Hₘ(x) = [x Hₘ₋₁(x) + (m−x) Hₘ₋₁(x−1)] / d，密度 d=m−1，CDF d=m。
    static func logValue(_ n: Int, _ x: Double, cdf: Bool) -> Double {
        if n == 1 { return cdf ? log(x) : 0 }
        if x <= 1 {
            let power = Double(cdf ? n : n - 1)
            return power * log(x) - DistributionFunctions.logGammaPositive(power + 1)
        }
        if cdf && x == Double(n) / 2 { return -RealLawMath.logTwo }
        let j = Int(x)
        var row = Array(repeating: cdf ? 0.0 : -Double.infinity,count: j + 2)
        row[j + 1] = -.infinity
        row[j] = cdf ? log(x - Double(j)) : 0
        for m in 2...n {
            let logDenominator = log(Double(cdf ? m : m - 1))
            for k in max(0,j - m + 1)...j {
                let y = x - Double(k)
                row[k] = ProbabilityMath.logAdd(log(y) + row[k],log(Double(m) - y) + row[k + 1]) - logDenominator
            }
        }
        return row[0]
    }
}

struct ArgusLaw {
    private let root: Double
    private let logZ: Double

    init(_ shape: Double) {
        root = shape / sqrt(2)
        logZ = 2 * log(shape) - RealLawMath.logTwo
    }

    /// A(z) = ∫₀¹ √t exp(−zt) dt。極小的 z 改用指數級數。
    private func logArea(_ lz: Double) throws -> Double {
        let z = exp(lz)
        if z < 0.1 {
            var sum = CompensatedSum(2.0 / 3), term = 1.0
            for j in 1...12 {
                term *= -z / Double(j)
                sum.add(term / (Double(j) + 1.5))
            }
            return log(sum.value)
        }
        let tail = try ProbabilityMath.gammaTails(1.5,z: z,logZ: lz)
        return tail.logLower + DistributionFunctions.logGammaPositive(1.5) - 1.5 * lz
    }

    private func logDeficit(_ a: Double, _ b: Double) -> Double {
        a < -RealLawMath.logTwo ? log1p(-exp(2 * a)) : b + log1p(exp(a))
    }

    func logDensity(_ a: Double, _ b: Double) throws -> Double {
        let d = logDeficit(a,b)
        return try RealLawMath.logTwo + a + 0.5 * d - exp(logZ + d) - logArea(logZ)
    }

    func tails(_ a: Double, _ b: Double) throws -> ProbabilityTails {
        let d = logDeficit(a,b), lz = logZ + d
        let norm = try logArea(logZ)
        let logUpper = try 1.5 * d + logArea(lz) - norm
        if logUpper < -RealLawMath.logTwo { return try .fromLog(logUpper,upper: true) }
        if logZ + 2 * a > log(0.25) {
            // P(X ≤ x) 是 Gamma(3/2) 在 z(1−x²) 至 z 之間的條件機率。
            let start = try ProbabilityMath.gammaTails(1.5,z: exp(lz),logZ: lz)
            let end = try ProbabilityMath.gammaTails(1.5,z: exp(logZ),logZ: logZ)
            return try .fromLog(RealLawMath.logDifference(start.logUpper,end.logUpper) - end.logLower)
        }
        // 接近左端點時直接積分窄區間，避免兩個上尾的微小差值消失。
        let length = exp(2 * a), rate = exp(logZ + 2 * a), offset = exp(d)
        let area = try RealQuadrature.integrate([0,1]) { u in
            sqrt(offset + u * length) * exp(-rate * u)
        }
        return try .fromLog(2 * a - exp(lz) + log(area) - norm)
    }

    func moments() throws -> (Double,Double) {
        // 對 1−X 積分。大形狀改用 y = √[z(1−X²)]，保留端點旁的變異。
        let concentrated = root > 8
        let cuts = concentrated ? [0.0,1,2,4,8] : [0.0,0.25,0.5,1,Double.pi/2]
        func moment(_ f: (Double) -> Double) throws -> Double {
            try RealQuadrature.integrate(cuts) { t in
                if concentrated {
                    let d = (t / root) * (t / root)
                    return t * t * exp(-t * t) * f(d / (1 + sqrt(1 - d)))
                }
                let y = sin(t), c = cos(t), v = root * y
                return y * y * c * exp(-v * v) * f(y * y / (1 + c))
            }
        }
        let area = try moment { _ in 1 }
        let mean = try moment { $0 } / area
        let variance = try moment { ($0 - mean) * ($0 - mean) } / area
        return (1 - mean,variance)
    }

    func sample(_ rng: inout SimulationRNG) throws -> Double {
        for _ in 0..<10_000 {
            let d: Double
            if root > 1 {
                d = try rng.gamma(shape: 1.5) / root / root
                if d > 1 { continue }
            } else {
                d = pow(rng.uniform(),2.0 / 3)
                if log(rng.uniform()) > -root * root * d { continue }
            }
            return sqrt(1 - d)
        }
        throw ProbabilityError.didNotConverge("ARGUS 拒絕抽樣")
    }
}
