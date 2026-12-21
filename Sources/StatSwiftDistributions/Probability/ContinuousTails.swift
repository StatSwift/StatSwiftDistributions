import Foundation

extension ContinuousDistribution {
    public func cdf(_ x: Double) throws -> Double {
        try tails(at: x).lower
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        try validate()
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= support.0 { return .below }
        if x >= support.1 { return .above }
        typealias M = ProbabilityMath
        switch self {
        case .normal(let m,let s): return try M.normalTails(standardized(x,m,s))
        case .logNormal(let m,let s): return try M.normalTails(standardized(log(x),m,s))
        case .gamma(let a,let b): return try M.gammaTails(a, z: b * x, logZ: log(x) + log(b))
        case .inverseGamma(let a,let b): return try M.gammaTails(a, z: b / x, logZ: M.logRatio(b,x)).reversed
        case .beta(let a,let b): return try M.betaTails(a,b,logX: log(x),logY: log1p(-x))
        case .chiSquare(let n,let nc): return try M.chiSquare(x,n,nc,density: false).1
        case .studentT(let n,let m,let s):
            let z = standardized(x,m,s)
            let logR = 2 * log(abs(z)) - log(n)
            let t = try M.betaTails(n/2,0.5,logX: -M.softplus(logR),logY: -M.softplus(-logR))
            return try .fromLog(t.logLower - log(2.0), upper: z >= 0)
        case .fisherF(let n,let d):
            let logOdds = M.logRatio(n,d) + log(x)
            return try M.betaTails(n/2,d/2,logX: -M.softplus(-logOdds),logY: -M.softplus(logOdds))
        case .pareto(let m,let a):
            return try .fromLog(-a * M.logRatio(x,m), upper: true)
        case .uniform(let l,let r):
            let a = x - l, b = r - x
            // 先除再取對數，在區間中點保留 1/2。極小尾端才用對數差避開下溢。
            let distance = min(a,b), width = r-l
            let ratio = distance/width
            let tail = ratio >= Double.leastNormalMagnitude ? log(ratio) : log(distance)-log(width)
            return try .fromLog(tail, upper: a > b)
        case .exponential(let r):
            return r * x == 0 ? try .fromLog(log(r) + log(x)) : try .fromLog(-r * x, upper: true)
        case .weibull(let a,let s):
            let y = a * M.logRatio(x,s)
            return y < -36 ? try .fromLog(y) : try .fromLog(-exp(y), upper: true)
        case .logistic(let m,let s):
            let z = standardized(x,m,s)
            return try .fromLog(-M.softplus(abs(z)), upper: z >= 0)
        case .laplace(let m,let s):
            let z = standardized(x,m,s)
            return try .fromLog(-log(2.0) - abs(z), upper: z >= 0)
        case .cauchy(let m,let s):
            let z = abs(x - m)
            let angle = atan2(s,z)
            let logAngle: Double
            if angle > 0 { logAngle = log(angle) }
            else {
                let logZ = z.isFinite ? log(z) : M.logAdd(log(abs(x)), log(abs(m)))
                logAngle = log(s) - logZ
            }
            return try .fromLog(logAngle - log(Double.pi), upper: x >= m)
        }
    }

    /// p 為尾機率。upperTail 為真時直接求 P(X > q) = p，不用先算 1 − p。
    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        try validate()
        guard p >= 0, p <= 1 else { throw ProbabilityError.invalidParameter("分位機率") }
        if p == 0 { return upperTail ? support.1 : support.0 }
        if p == 1 { return upperTail ? support.0 : support.1 }
        let upper = p <= 0.5 ? upperTail : !upperTail
        let u = min(p, 1 - p), lp = log(u), lq = log1p(-u)
        let right = upper ? lp : lq
        let sign = upper ? 1.0 : -1.0
        func finite(_ v: Double) throws -> Double {
            guard v.isFinite else { throw ProbabilityError.numerical("分位數") }
            return v
        }
        switch self {
        case .uniform(let a,let b): return upper ? b - u * (b - a) : a + u * (b - a)
        case .exponential(let r): return try finite(-right / r)
        case .weibull(let a,let s): return try finite(exp(log(s) + log(-right) / a))
        case .logistic(let m,let s): return try finite(m + sign * s * (lq - lp))
        case .laplace(let m,let s): return try finite(m - sign * s * (log(2.0) + lp))
        case .cauchy(let m,let s):
            if u == 0.5 { return m }
            let z = u <= 0.25 ? 1 / tan(.pi * u) : tan(.pi * (0.5 - u))
            return try finite(m + sign * s * z)
        case .pareto(let m,let a): return try finite(exp(log(m) - right / a))
        case .beta(let a,let b) where a == 1: return -expm1(right / b)
        case .beta(let a,let b) where b == 1: return exp((upper ? lq : lp) / a)
        case .normal(let m, _), .studentT(_,let m,_):
            if u == 0.5 { return m }
        case .logNormal(let m, _) where u == 0.5: return try finite(exp(m))
        default: break
        }
        func below(_ x: Double) throws -> Bool {
            let t = try tails(at: x)
            return upper ? t.logUpper > lp : t.logLower < lp
        }
        var l = support.0.isFinite ? support.0 : -1.0
        var r = support.1.isFinite ? support.1 : 1.0
        // 支撐集無界時先用二倍步幅尋找括住解的有限區間。
        if !support.0.isFinite {
            while try !below(l) {
                if l == -Double.greatestFiniteMagnitude { throw ProbabilityError.numerical("分位數下界") }
                l = max(-Double.greatestFiniteMagnitude, 2 * l)
            }
        }
        if !support.1.isFinite {
            while try below(r) {
                if r == Double.greatestFiniteMagnitude { throw ProbabilityError.numerical("分位數上界") }
                r = min(Double.greatestFiniteMagnitude, 2 * r)
            }
        }
        for _ in 0..<2_200 {
            let m = 0.5 * l + 0.5 * r
            if m <= l || m >= r { return r }
            if try below(m) { l = m } else { r = m }
        }
        throw ProbabilityError.didNotConverge("分位數")
    }
}
