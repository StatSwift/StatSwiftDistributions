import Foundation

extension BoundedDistribution {
    func logPDF(_ x: Double, _ i: LawInterval) throws -> Double {
        let (a,b) = i.logs(x), width = i.width, lw = log(i.width)
        let d = min(x - i.l,i.r - x) / width
        func power(_ n: Double, _ t: Double) -> Double { n == 1 ? 0 : (n - 1) * t }
        func piece(_ m: Double, _ n: Double) -> Double {
            let ratio: Double
            if x == m { ratio = 0 }
            else if x < m { ratio = LawInterval(l: i.l,r: m).logs(x).0 }
            else { ratio = LawInterval(l: m,r: i.r).logs(x).1 }
            return log(n) + power(n,ratio) - lw
        }
        switch self {
        case .arcsine: return -RealLawMath.logPi - 0.5 * (a + b) - lw
        case .kumaraswamy(let u,let v,_,_):
            let term = x == i.r ? -Double.infinity : RandomMath.logComplement(u * a)
            return log(u) + log(v) + power(u,a) + power(v,term) - lw
        case .triangular(_,let m,_): return piece(m,2)
        case .twoSidedPower(_,let m,_,let n): return piece(m,n)
        case .trapezoidal(_,let c,let e,_):
            let peak = RealLawMath.logTwo - lw - log1p((e - c) / width)
            if x < c { return peak + ProbabilityMath.logRatio(x - i.l,c - i.l) }
            if x > e { return peak + ProbabilityMath.logRatio(i.r - x,i.r - e) }
            return peak
        case .pert(_,let m,_,let weight):
            let (u,v) = i.pert(m,weight)
            if x == i.l { return u == 1 ? log(v) - lw : -.infinity }
            if x == i.r { return v == 1 ? log(u) - lw : -.infinity }
            return ProbabilityMath.betaFront(u,v,logX: a,logY: b) - a - b - lw
        case .wignerSemicircle: return log(8 / Double.pi) + 0.5 * (a + b) - lw
        case .powerFunction(let n,_,_): return log(n) + power(n,a) - lw
        case .logitNormal(let m,let s,_,_):
            if x == i.l || x == i.r { return -.infinity }
            return RealLawMath.logNormal((a - b - m) / s) - log(s) - a - b - lw
        case .raisedCosine:
            let sine = d < 1e-9 ? min(a,b) + RealLawMath.logPi : log(sin(.pi * d))
            return RealLawMath.logTwo + 2 * sine - lw
        case .sine:
            let sine = d < 1e-9 ? min(a,b) + RealLawMath.logPi : log(sin(.pi * d))
            return RealLawMath.logPi - RealLawMath.logTwo + sine - lw
        case .uQuadratic: return log(12.0) + 2 * log(abs(d - 0.5)) - lw
        case .logUniform: return -log(x) - log(ProbabilityMath.logRatio(i.r,i.l))
        case .irwinHall(let n): return IrwinHallLaw.logValue(n,min(x,i.r - x),cdf: false)
        case .argus(let k,_,_): return try ArgusLaw(k).logDensity(a,b) - lw
        }
    }

    func probabilities(_ x: Double, _ i: LawInterval) throws -> ProbabilityTails {
        let width = i.width, (a,b) = i.logs(x)
        let left = x - i.l, right = i.r - x, upper = left > right
        let d = min(left,right) / width, ld = min(a,b)
        func piece(_ m: Double, _ n: Double) throws -> ProbabilityTails {
            let (l,r) = i.logs(m)
            if x <= m {
                let z = LawInterval(l: i.l,r: m).logs(x).0
                return try .fromLog(l + n * z)
            }
            let z = LawInterval(l: m,r: i.r).logs(x).1
            return try .fromLog(r + n * z,upper: true)
        }
        switch self {
        case .arcsine:
            let angle = d < 1e-16 ? 0.5 * ld : log(asin(sqrt(d)))
            return try .fromLog(RealLawMath.logTwo - RealLawMath.logPi + angle,upper: upper)
        case .kumaraswamy(let u,let v,_,_):
            let y = u * a
            if y < -36 { return try RealLawMath.exponentialTails(log(v) + y) }
            let logTerm = y == 0 ? log(u) + b : RandomMath.logComplement(y)
            return try .fromLog(v * logTerm,upper: true)
        case .triangular(_,let m,_): return try piece(m,2)
        case .twoSidedPower(_,let m,_,let n): return try piece(m,n)
        case .trapezoidal(_,let c,let e,_):
            let norm = log1p((e - c) / width)
            if x < c { return try .fromLog(a + LawInterval(l: i.l,r: c).logs(x).0 - norm) }
            if x > e { return try .fromLog(b + LawInterval(l: e,r: i.r).logs(x).1 - norm,upper: true) }
            let l = left / width + (x - c) / width, r = right / width + (e - x) / width
            return try .fromLog(log(min(l,r)) - norm,upper: l > r)
        case .pert(_,let m,_,let weight):
            let (u,v) = i.pert(m,weight)
            return try ProbabilityMath.betaTails(u,v,logX: a,logY: b)
        case .wignerSemicircle: return try ProbabilityMath.betaTails(1.5,1.5,logX: a,logY: b)
        case .powerFunction(let n,_,_): return try ProbabilityMath.betaTails(n,1,logX: a,logY: b)
        case .logitNormal(let m,let s,_,_): return try ProbabilityMath.normalTails((a - b - m) / s)
        case .raisedCosine:
            let lp = d < 1e-9 ? 3 * ld + log(2 * .pi * .pi / 3)
                : RealLawMath.logAngleDifference(2 * .pi * d) - log(2 * Double.pi)
            return try .fromLog(lp,upper: upper)
        case .sine:
            let angle = d < 1e-9 ? ld + log(.pi / 2) : log(sin(.pi / 2 * d))
            return try .fromLog(2 * angle,upper: upper)
        case .uQuadratic: return try .fromLog(ld + log(3 - d * (6 - 4 * d)),upper: upper)
        case .logUniform:
            let l = ProbabilityMath.logRatio(x,i.l), r = ProbabilityMath.logRatio(i.r,x)
            return try .fromLog(log(min(l,r)) - log(ProbabilityMath.logRatio(i.r,i.l)),upper: l > r)
        case .irwinHall(let n): return try .fromLog(IrwinHallLaw.logValue(n,min(left,right),cdf: true),upper: upper)
        case .argus(let k,_,_): return try ArgusLaw(k).tails(a,b)
        }
    }

    func inverse(_ q: RealQuantile, _ i: LawInterval) throws -> Double {
        func powered(_ logX: Double) -> Double {
            logX < -RealLawMath.logTwo ? i.shift(exp(logX)) : i.shift(-expm1(logX),upper: true)
        }
        func piece(_ m: Double, _ n: Double) -> Double {
            let (a,b) = i.logs(m)
            let left = q.logLower <= a
            let origin = left ? i.l : i.r
            let t = left ? (q.logLower - a) / n : (q.logUpper - b) / n
            if t > -RealLawMath.logTwo { return m.addingProduct(m - origin,expm1(t)) }
            return origin.addingProduct(m - origin,exp(t))
        }
        switch self {
        case .arcsine:
            let s = sin(.pi / 2 * q.u)
            return i.shift(s * s,upper: q.upper)
        case .kumaraswamy(let u,let v,_,_):
            let tail = try RealLawMath.exponentialTails(log(-q.logUpper) - log(v))
            return powered(tail.logLower / u)
        case .triangular(_,let m,_): return piece(m,2)
        case .twoSidedPower(_,let m,_,let n): return piece(m,n)
        case .trapezoidal(_,let c,let e,_):
            let a = (c - i.l) / i.width, b = (i.r - e) / i.width, d = 1 + (e - c) / i.width
            if q.logLower < log(a / d) { return powered(0.5 * (q.logLower + log(a * d))) }
            if q.logUpper < log(b / d) {
                let t = 0.5 * (q.logUpper + log(b * d))
                return t > -RealLawMath.logTwo ? i.shift(-expm1(t)) : i.shift(exp(t),upper: true)
            }
            return i.shift((q.u * d + (q.upper ? b : a)) / 2,upper: q.upper)
        case .powerFunction(let n,_,_): return powered(q.logLower / n)
        case .logitNormal(let m,let s,_,_):
            let z = try ContinuousDistribution.normal().quantile(q.u,upperTail: q.upper)
            return i.logistic(m.addingProduct(s,z))
        case .sine: return i.shift(2 / .pi * asin(sqrt(q.u)),upper: q.upper)
        case .uQuadratic: return i.shift(-0.5 * expm1(log1p(-2 * q.u) / 3),upper: q.upper)
        case .logUniform:
            let t = q.u * ProbabilityMath.logRatio(i.r,i.l)
            if q.upper { return i.r * exp(-t) }
            return t < 700 ? i.l * exp(t) : exp(log(i.l) + t)
        case .irwinHall(let n):
            if q.u == 0.5 { return Double(n) / 2 }
            let logFirst = -DistributionFunctions.logGammaPositive(Double(n) + 1)
            if q.logU <= logFirst {
                let x = exp((q.logU - logFirst) / Double(n))
                return q.upper ? i.r - x : x
            }
        case .wignerSemicircle, .raisedCosine:
            if q.u == 0.5 { return i.shift(0.5) }
        default: break
        }
        return try q.solve(i.l,i.r) { try probabilities($0,i) }
    }
}
