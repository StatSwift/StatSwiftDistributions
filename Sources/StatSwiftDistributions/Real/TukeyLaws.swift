import Foundation

struct TukeyLambdaLaw {
    let shape: Double

    /// 以負對數尾機率 t 代替 p，反解時不受最小正浮點數所限。
    func magnitude(_ t: Double) -> Double {
        let other = RandomMath.logComplement(-t)
        let d = t + other
        if shape == 0 || abs(shape) * t < 1e-16 { return d }
        if shape > 0 { return exp(shape * other) * (-expm1(-shape * d)) / shape }
        return exp(shape * other) * expm1(-shape * d) / (-shape)
    }

    func tails(_ x: Double) throws -> ProbabilityTails {
        if shape == 0 { return try .fromLog(-ProbabilityMath.softplus(abs(x)), upper: x >= 0) }
        if x == 0 { return try .fromLog(-RealLawMath.logTwo) }
        let z = abs(x)
        let result: Double
        if shape > 0 && shape * z > 0.5 {
            // 靠近有限端點時，改解距離端點的差，保留兩項的有效位數。
            let gap = 1.0.addingProduct(-shape,z)
            if gap <= 0 { return x > 0 ? .above : .below }
            result = try RealLawMath.bisect(RealLawMath.logTwo,.infinity) { t in
                let other = RandomMath.logComplement(-t)
                return exp(-shape * t) - expm1(shape * other) > gap
            }
        } else {
            result = try RealLawMath.bisect(RealLawMath.logTwo,.infinity) { magnitude($0) < z }
        }
        return try .fromLog(-result,upper: x >= 0)
    }

    func logDensity(_ x: Double) throws -> Double {
        let t = try tails(x)
        if shape == 1 { return -RealLawMath.logTwo }
        return -ProbabilityMath.logAdd((shape - 1) * t.logLower,(shape - 1) * t.logUpper)
    }

    func moments(_ m: Double, _ s: Double) throws -> DistributionMoments {
        guard shape > -1 else { return try .init(nil,nil) }
        guard shape > -0.5 else { return try .init(m,nil) }
        let variance: Double
        if abs(shape) < 1e-9 { variance = 2 * RealLawMath.gammaExpansion(shape).1 / (1 + 2 * shape) }
        else if shape >= 32 { variance = 2 / shape / shape / (1 + 2 * shape) }
        else {
            let delta = RealLawMath.gammaExpansion(shape).1 * shape * shape
            variance = -2 * expm1(-delta) / shape / shape / (1 + 2 * shape)
        }
        return try .init(m,variance * s * s)
    }
}

struct TukeyGHLaw {
    let g: Double
    let h: Double

    func transform(_ z: Double) -> Double {
        let base = g == 0 || g * z == 0 ? z : expm1(g * z) / g
        return base * exp(0.5 * h * z * z)
    }

    func inverse(_ x: Double) throws -> Double {
        if x == 0 { return 0 }
        if h == 0 { return g == 0 ? x : log1p(g * x) / g }
        let z = try RealLawMath.bisect(0,.infinity) { t in
            abs(transform(x < 0 ? -t : t)) < abs(x)
        }
        return x < 0 ? -z : z
    }

    func logDensity(_ x: Double) throws -> Double {
        let z = try inverse(x)
        let logSlope = ProbabilityMath.logAdd(g * z + 0.5 * h * z * z,log(h) + log(abs(z)) + log(abs(x)))
        return RealLawMath.logNormal(z) - logSlope
    }

    func moments(_ m: Double, _ s: Double) throws -> DistributionMoments {
        if h >= 1 { return try .init(nil,nil) }
        let a = 1 - h, b = 1 - 2 * h
        let shift = g * g == 0 ? 0 : expm1(0.5 * g * g / a) / g / sqrt(a)
        let mean = m.addingProduct(s,shift)
        if h >= 0.5 { return try .init(mean,nil) }
        let second: Double
        if g * g < 1e-18 * b { second = 1 / b / sqrt(b) }
        else {
            let t = 0.5 * g * g / b
            second = (expm1(4 * t) - 2 * expm1(t)) / g / g / sqrt(b)
        }
        return try .init(mean,(second - shift * shift) * s * s)
    }
}
