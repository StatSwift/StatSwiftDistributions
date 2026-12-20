import Foundation

extension BoundedDistribution {
    public func moments() throws -> DistributionMoments {
        let i = try interval(), w = i.width
        func scaled(_ mean: Double, _ variance: Double) throws -> DistributionMoments {
            try .init(i.l.addingProduct(w,mean),variance * w * w)
        }
        func piece(_ m: Double, _ n: Double) throws -> DistributionMoments {
            let p = (m - i.l) / w, q = (i.r - m) / w
            let mean = (q + p * n) / (1 + n)
            let v = ((p * p * p + q * q * q) * (n / (n + 2)) + p * q) / (1 + n) / (1 + n)
            return try scaled(mean,v)
        }
        switch self {
        case .arcsine: return try scaled(0.5,0.125)
        case .kumaraswamy(let a,let b,_,_):
            let t = 1 / a
            let first = log(b) - DistributionFunctions.logBetaNormalizer(1 + t,b)
            let second = log(b) - DistributionFunctions.logBetaNormalizer(1 + 2 * t,b)
            var delta = second - 2 * first
            if delta < 0.02 {
                // log E(X²) − 2 log E(X) 是 log B 的二階差分。
                // 將 log Γ 的積分式相減，再令 x = exp(y)，得到全為非負項的積分。
                let lt = log(t), lb = log(b)
                let start = -max(0,lt,lb) - 40
                var cuts = [start,-30.0,-15,-6,-2,0,1,2,3,4]
                for point in [-lt,-lb] where point < 4 {
                    cuts.append(contentsOf: [point - 8,point,point + 3].filter { $0 < 4 })
                }
                delta = try RealQuadrature.integrate(cuts.sorted()) { y in
                    let ta = try RealLawMath.exponentialTails(lt + y).logLower
                    let tb = try RealLawMath.exponentialTails(lb + y).logLower
                    let denominator = y < -36 ? y : log(expm1(exp(y)))
                    return exp(2 * ta + tb - denominator)
                }
            }
            return try scaled(exp(first),-expm1(-delta) * exp(second))
        case .triangular(_,let m,_): return try piece(m,2)
        case .twoSidedPower(_,let m,_,let n): return try piece(m,n)
        case .trapezoidal(_,let c,let e,_):
            let a = (c - i.l) / w, b = (e - c) / w, d = (i.r - e) / w
            let u = 2 * a / 3, v = a + b / 2, z = 1 - 2 * d / 3
            let mean = (a * u + 2 * b * v + d * z) / (1 + b)
            func part(_ mass: Double, _ center: Double, _ variance: Double) -> Double {
                mass * (variance + (center - mean) * (center - mean))
            }
            let total = part(a,u,a*a/18) + part(2*b,v,b*b/12) + part(d,z,d*d/18)
            return try scaled(mean,total / (1 + b))
        case .pert(_,let m,_,let weight):
            let (a,b) = i.pert(m,weight)
            return try scaled(a / (a + b),(a / (a + b)) * (b / (a + b)) / (a + b + 1))
        case .wignerSemicircle(let m,let s): return try .init(m,0.25 * s * s)
        case .powerFunction(let n,_,_): return try scaled(n / (n + 1),n / (n + 1) / (n + 1) / (n + 2))
        case .logitNormal(let m,let s,_,_):
            let (mean,variance) = try logitNormalMoments(-abs(m),s)
            return try .init(i.shift(mean,upper: m > 0),variance * w * w)
        case .raisedCosine(let m,let h): return try .init(m,(1.0 / 3 - 2 / (.pi * .pi)) * h * h)
        case .sine: return try scaled(0.5,0.25 - 2 / (.pi * .pi))
        case .uQuadratic: return try scaled(0.5,0.15)
        case .logUniform:
            let t = ProbabilityMath.logRatio(i.r,i.l), v: Double
            if t < 0.1 {
                let d = t * t
                v = 1.0 / 12 - d * (1.0 / 720 - d * (1.0 / 30240 - d / 1209600))
            } else { v = (0.5 / tanh(0.5 * t) - 1 / t) / t }
            return try .init(w / t,v * w * w)
        case .irwinHall(let n): return try .init(Double(n) / 2,Double(n) / 12)
        case .argus(let k,_,_):
            let (mean,variance) = try ArgusLaw(k).moments()
            return try scaled(mean,variance)
        }
    }

    private func logitNormalMoments(_ m: Double, _ s: Double) throws -> (Double,Double) {
        var cuts = [-40.0,-30,-20,-12,-8,-4,-2,-1,0,1,2,4,8,12,20,30,40]
        // 標準差大時，在邏輯斯曲線急遽變化的區間額外分段。
        for t in [-40.0,-10,-2,0,2,10,40] {
            let x = (t - m) / s
            if abs(x) < 40 { cuts.append(x) }
        }
        cuts.sort()
        let base = RandomMath.logistic(m)
        func offset(_ z: Double) -> Double {
            let d = s * z
            let y = m.addingProduct(s,z)
            if d > 0 { return RandomMath.logistic(y) * (1 - base) * (-expm1(-d)) }
            return base * RandomMath.logistic(-y) * expm1(d)
        }
        let shift = try RealQuadrature.integrate(cuts) { z in
            exp(RealLawMath.logNormal(z)) * offset(z)
        }
        let variance = try RealQuadrature.integrate(cuts) { z in
            let d = offset(z) - shift
            return exp(RealLawMath.logNormal(z)) * d * d
        }
        return (base + shift,variance)
    }
}
