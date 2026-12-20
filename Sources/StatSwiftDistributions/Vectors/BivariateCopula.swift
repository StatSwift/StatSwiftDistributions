import Foundation

/// 具有解析聯合分配函數及條件分配函數的二維連接函數。
public struct BivariateCopula: CopulaLaw {
    public let dimension = 2
    public let parameter: Double
    private enum Family: Sendable { case fgm, amh, plackett, joe, galambos, huslerReiss }
    private let family: Family

    private init(_ family: Family, _ parameter: Double) {
        self.family = family
        self.parameter = parameter
    }

    public static func farlieGumbelMorgenstern(theta: Double) throws -> Self {
        guard (-1...1).contains(theta) else { throw ProbabilityError.invalidParameter("FGM 參數") }
        return Self(.fgm,theta)
    }

    public static func aliMikhailHaq(theta: Double) throws -> Self {
        guard (-1...1).contains(theta) else { throw ProbabilityError.invalidParameter("AMH 參數") }
        return Self(.amh,theta)
    }

    public static func plackett(oddsRatio: Double) throws -> Self {
        guard (1e-10...1e10).contains(oddsRatio) else { throw ProbabilityError.invalidParameter("Plackett 勝算比") }
        return Self(.plackett,oddsRatio)
    }

    public static func joe(theta: Double) throws -> Self {
        guard (1...1e4).contains(theta) else { throw ProbabilityError.invalidParameter("Joe 參數") }
        return Self(.joe,theta)
    }

    public static func galambos(theta: Double) throws -> Self {
        guard (0...1e4).contains(theta) else { throw ProbabilityError.invalidParameter("Galambos 參數") }
        return Self(.galambos,theta)
    }

    public static func huslerReiss(lambda: Double) throws -> Self {
        guard (1e-6...1e4).contains(lambda) else { throw ProbabilityError.invalidParameter("Hüsler–Reiss 參數") }
        return Self(.huslerReiss,lambda)
    }

    /// 在開單位正方形內同時計算 C、∂C/∂u 與 log(∂²C/∂u∂v)。
    private func evaluate(_ u: Double, _ v: Double) throws -> (joint: Double, conditional: Double, logPDF: Double) {
        let t = parameter
        switch family {
        case .fgm:
            let c = u * v * (1 + t * (1-u) * (1-v))
            let p = v * (1 + t * (1-2*u) * (1-v))
            return (c,p,log1p(t * (1-2*u) * (1-2*v)))
        case .amh:
            let a = 1 - t
            let d = t > 0 ? a + t * (u + v - u*v) : 1 - t * (1-u) * (1-v)
            let p = v * (a + t*v) / d / d
            let numerator = t >= 0
                ? a*a + t*a*(u+v) + t*(1+t)*u*v
                : (1+t) * (1+t*(1-u)*(1-v)) - 2*t*((1-u)+(1-v))
            return (u * v / d,p,log(numerator) - 3 * log(d))
        case .plackett:
            if t == 1 { return (u*v,v,0) }
            let a = 1 + (t-1) * (u+v)
            let y = t * (u-v) + (1-u-v)
            let root = hypot(y,2 * sqrt(t * v * (1-v)))
            let c = a >= 0 ? 2*t*u*v / (a+root) : (a-root) / (2*(t-1))
            let p = y >= 0 ? 2*t*v*(1-v) / root / (root+y) : 0.5 * (1-y/root)
            let numerator = (1-u)*(1-v) + u*v + t*(u*(1-v) + v*(1-u))
            return (c,p,log(t) + log(numerator) - 3 * log(root))
        case .joe:
            if t == 1 { return (u*v,v,0) }
            let x = log1p(-u), y = log1p(-v), a = t*x, b = t*y
            let la = RandomMath.logComplement(a), lb = RandomMath.logComplement(b)
            // T = (1−u)ᵗ + (1−v)ᵗ − (1−u)ᵗ(1−v)ᵗ。
            let logT = la + lb < -0.5 ? RandomMath.logComplement(la + lb) : ProbabilityMath.logAdd(a,la+b)
            let logP = (t-1) * x + lb + (1/t-1) * logT
            let lp = (t-1) * (x+y) + (1/t-2) * logT + ProbabilityMath.logAdd(log(t-1),logT)
            return (-expm1(logT / t),exp(logP),lp)
        case .galambos:
            if t < 1e-6 { return (u*v,v,0) }
            let x = -log(u), y = -log(v), z = t * ProbabilityMath.logRatio(x,y)
            let a = ProbabilityMath.softplus(z), b = ProbabilityMath.softplus(-z)
            let logA = log(x) - a/t, exponent = exp(logA)
            let dx = -(1+1/t) * a, dy = -(1+1/t) * b
            let first = RandomMath.logComplement(dx) + RandomMath.logComplement(dy)
            let second = log1p(t) + dx + dy - logA
            return (exp(exponent-x-y),exp(exponent-y) * (-expm1(dx)),
                    exponent + ProbabilityMath.logAdd(first,second))
        case .huslerReiss:
            let x = -log(u), y = -log(v), z = ProbabilityMath.logRatio(x,y) / (2*t)
            let a = try ProbabilityMath.normalTails(t+z), b = try ProbabilityMath.normalTails(t-z)
            let logC = -x * a.lower - y * b.lower
            let cross = -0.5 * (t+z) * (t+z) - ProbabilityMath.halfLogTwoPi - log(2*t) - log(y)
            let lp = logC + x + y + ProbabilityMath.logAdd(a.logLower + b.logLower,cross)
            return (exp(logC),exp(logC + x + a.logLower),lp)
        }
    }

    public func cdf(_ x: [Double]) throws -> Double {
        try VectorMath.check(x, count: 2)
        let u = x[0], v = x[1]
        if u <= 0 || v <= 0 { return 0 }
        if u >= 1 || v >= 1 { return min(1,u,v) }
        return min(u,v,max(0,try VectorMath.finite(evaluate(u,v).joint)))
    }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x, count: 2)
        guard x.allSatisfy({ $0 > 0 && $0 < 1 }) else { return -.infinity }
        return try VectorMath.logValue(evaluate(x[0],x[1]).logPDF)
    }

    /// 給定第一個座標 u，回傳第二個座標不超過 v 的機率。
    public func conditionalCDF(_ v: Double, givenFirst u: Double) throws -> Double {
        guard u > 0, u < 1, v.isFinite else { throw ProbabilityError.invalidObservation("條件機率座標") }
        if v <= 0 { return 0 }
        if v >= 1 { return 1 }
        return min(1,max(0,try VectorMath.finite(evaluate(u,v).conditional)))
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let u = rng.uniform(), p = rng.uniform()
        var left = 0.0, right = 1.0
        for _ in 0..<1076 {
            let middle = left + (right - left) / 2
            if middle == left || middle == right { return [u,try CopulaMath.interior(right)] }
            if try conditionalCDF(middle,givenFirst: u) < p { left = middle }
            else { right = middle }
        }
        throw ProbabilityError.didNotConverge("二維連接函數條件抽樣")
    }
}
