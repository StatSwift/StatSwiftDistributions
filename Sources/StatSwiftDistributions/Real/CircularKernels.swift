import Foundation

/// 指數先減去峰值 κ。積分變數乘上 max(1,√κ) 保留高濃度時的窄峰。
struct VonMisesLaw {
    let root: Double
    let logNorm: Double

    init(_ k: Double) throws {
        root = sqrt(k)
        let area = try Self.integral(root) { _ in 1 }
        logNorm = log(2 * area) - log(max(1,root))
    }

    func loss(_ t: Double) -> Double {
        let y = root * sin(t / 2)
        return 2 * y * y
    }

    private static func integral(_ root: Double, _ f: (Double) -> Double) throws -> Double {
        let scale = max(1,root), end = min(20,.pi * scale)
        let cuts = [0.0,1,2,4,8,12,16].filter { $0 < end } + [end]
        return try RealQuadrature.integrate(cuts) { y in
            let t = y / scale, v = root * sin(t / 2)
            return exp(-2 * v * v) * f(t)
        }
    }

    func average(_ f: (Double) -> Double) throws -> Double {
        let area = exp(logNorm + log(max(1,root)) - RealLawMath.logTwo)
        return try Self.integral(root,f) / area
    }

    func logTail(_ t: Double, _ d: Double) throws -> Double {
        if root == 0 { return log(d) - log(2 * Double.pi) }
        let start = loss(t)
        if !start.isFinite { return -.infinity }
        let step = 1 / (1 + root + root * (root * sin(min(t,d))))
        if step == 0 { return -.infinity }
        let end = min(160,d / step)
        let cuts = [0.0,1,2,4,8,16,32,64,128].filter { $0 < end } + [end]
        // cos t − cos(t+v) 用乘積計算，避免相消。
        let area = try RealQuadrature.integrate(cuts) { y in
            let half = step * y / 2
            let sine = t < .pi / 2 ? sin(t + half) : sin(d - half)
            return exp(-2 * (root * sine) * (root * sin(half)))
        }
        return log(step) + log(area) - start - logNorm
    }
}

struct WrappedNormalLaw {
    let sd: Double

    func logDensity(_ t: Double) -> Double {
        if sd >= 2 {
            var sum = CompensatedSum(1)
            for k in 1...6 {
                let v = Double(k) * sd
                sum.add(2 * exp(-0.5 * v * v) * cos(Double(k) * t))
            }
            return log(sum.value) - log(2 * Double.pi)
        }
        var sum = -Double.infinity
        for k in -5...5 {
            let z = (t + Double(k) * 2 * .pi) / sd
            sum = ProbabilityMath.logAdd(sum,RealLawMath.logNormal(z))
        }
        return sum - log(sd)
    }

    func logTail(_ t: Double, _ d: Double) throws -> Double {
        if sd >= 2 {
            var sum = CompensatedSum(0.5 * d)
            for j in 1...6 {
                let k = Double(j), v = k * sd, sign = j.isMultiple(of: 2) ? 1.0 : -1.0
                sum.add(sign * exp(-0.5 * v * v) * sin(k * d) / k)
            }
            return log(sum.value) - RealLawMath.logPi
        }
        // 相鄰圈的正、負尾合為 [2kπ+t, 2(k+1)π−t]。
        var sum = -Double.infinity
        let width = 2 * d / sd
        for k in 0...5 {
            let a = (2 * Double(k) * .pi + t) / sd
            let mass: Double
            if width < 0.5 && a * width < 0.5 {
                let area = try RealQuadrature.integrate([0,1]) { x in
                    let y = width * x
                    return exp(-y * (a + 0.5 * y))
                }
                mass = RealLawMath.logNormal(a) + log(width) + log(area)
            } else {
                let start = try ProbabilityMath.normalTails(a).logUpper
                let end = try ProbabilityMath.normalTails(a + width).logUpper
                mass = RealLawMath.logDifference(start,end)
            }
            sum = ProbabilityMath.logAdd(sum,mass)
        }
        return sum
    }

    func variance() -> Double {
        if sd < 0.35 { return sd * sd }
        var result = CompensatedSum(.pi * .pi / 3)
        for j in 1...40 {
            let k = Double(j), v = k * sd, sign = j.isMultiple(of: 2) ? 1.0 : -1.0
            result.add(4 * sign * exp(-0.5 * v * v) / k / k)
        }
        return result.value
    }
}
