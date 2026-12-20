import Foundation

extension RealDistribution {
    public func moments() throws -> DistributionMoments {
        typealias M = RealLawMath
        let (m,s) = try parameters()
        func scaled(_ mean: Double, _ variance: Double) throws -> DistributionMoments {
            try .init(m.addingProduct(s,mean),variance * s * s)
        }
        switch self {
        case .gumbelMax: return try scaled(M.euler,.pi * .pi / 6)
        case .gumbelMin: return try scaled(-M.euler,.pi * .pi / 6)
        case .generalizedExtremeValue(let a,_,_):
            if a >= 1 { return try .init(nil,nil) }
            if a == 0 { return try scaled(M.euler,.pi * .pi / 6) }
            let (first,delta) = M.gammaExpansion(-a)
            let mean = abs(a) < 1e-16 ? M.euler : expm1(first) / a
            if a >= 0.5 { return try .init(m.addingProduct(s,mean),nil) }
            let ratio = abs(a) < 1e-9 ? delta : expm1(delta * a * a) / a / a
            return try scaled(mean,exp(2 * first) * ratio)
        case .generalizedNormal(let a,_,_):
            let gamma = DistributionFunctions.logGammaPositive
            return try scaled(0,exp(gamma(3/a) - gamma(1/a)))
        case .hyperbolicSecant: return try scaled(0,.pi * .pi / 4)
        case .moyal: return try scaled(M.euler + M.logTwo,.pi * .pi / 2)
        case .logGamma(let a,_,_):
            let (mean,variance) = M.logGammaMoments(a)
            return try scaled(mean,variance)
        case .logitBeta(let a,let b,_,_):
            let (ma,va) = M.logGammaMoments(a), (mb,vb) = M.logGammaMoments(b)
            return try scaled(ma - mb,va + vb)
        case .doubleGamma(let a,_,_): return try scaled(0,a * (a + 1))
        case .doubleWeibull(let a,_,_): return try scaled(0,exp(ProbabilityMath.logGammaOnePlus(2/a)))
        case .slash(let n,_,_): return try .init(n > 1 ? m : nil,n > 2 ? n / (n - 2) * s * s : nil)
        case .jonesFaddyT(let a,let b,_,_):
            if min(a,b) <= 0.5 { return try .init(nil,nil) }
            let norm = DistributionFunctions.logBetaNormalizer
            let ratio = -norm(a - 0.5,0.5) - norm(b - 0.5,0.5) - M.logPi
            let shift = 0.5 * sqrt(a + b) * (a - b) * exp(ratio)
            if min(a,b) <= 1 { return try .init(m.addingProduct(s,shift),nil) }
            let gap = -expm1(log(a - 1) + log(b - 1) + 2 * ratio)
            let cross = ((a - b) / (a - 1)) * ((a - b) / (b - 1)) * gap
            return try scaled(shift,0.25 * (a + b) * (1 / (a - 1) + 1 / (b - 1) + cross))
        case .generalizedT(let p,let q,_,_):
            if q <= 2 / p { return try .init(q > 1 / p ? m : nil,nil) }
            let norm = DistributionFunctions.logBetaNormalizer
            return try scaled(0,exp(2 * log(q) / p + norm(1/p,q) - norm(3/p,q - 2/p)))
        case .normalLaplace(_,_,let l,let r):
            return try .init(m + (1/r - 1/l),s * s + 1/l/l + 1/r/r)
        case .skewNormal(let a,_,_): return try SkewLaw(shape: a,df: nil).moments(m,s)
        case .skewT(let n,let a,_,_): return try SkewLaw(shape: a,df: n).moments(m,s)
        case .exGaussian(_,_,let rate): return try .init(m + 1 / rate,s * s + 1 / rate / rate)
        case .johnsonSU(let a,let b,_,_):
            let w = 1 / b / b, t = -a / b
            return try scaled(exp(0.5 * w) * sinh(t),0.5 * expm1(w) * (exp(w) * cosh(2 * t) + 1))
        case .sinhArcsinh(let a,let b,_,_):
            // 以 Z 的對稱性分解 sinh(v + ε/δ)，只積分 cosh(v) − 1 與 sinh²(v)。
            let cuts = [0.0,1,2,4,8,12,20,30,40], shift = sinh(a/b)
            let even = try RealQuadrature.integrate(cuts) { z in
                let y = exp(-0.25 * z * z) * sinh(0.5 * asinh(z) / b)
                return 2 * y * y
            } * sqrt(2 / .pi)
            let odd = try RealQuadrature.integrate(cuts) { z in
                let y = exp(-0.25 * z * z) * sinh(asinh(z) / b)
                return y * y
            } * sqrt(2 / .pi)
            let variance = odd + shift * shift * (2 * odd - even * (2 + even))
            return try scaled(shift * (1 + even),variance)
        case .tukeyLambda(let a,_,_): return try TukeyLambdaLaw(shape: a).moments(m,s)
        case .tukeyGH(let g,let h,_,_): return try TukeyGHLaw(g: g,h: h).moments(m,s)
        default:
            guard let twoPiece else { throw ProbabilityError.numerical("兩側分配") }
            return try twoPiece.moments(m)
        }
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        let (m,s) = try parameters()
        let z: Double
        switch self {
        case .gumbelMax, .gumbelMin, .generalizedExtremeValue, .hyperbolicSecant, .tukeyLambda, .doubleWeibull:
            return try quantile(rng.uniform())
        case .generalizedNormal(let a,_,_):
            let sign = rng.uniform() < 0.5 ? -1.0 : 1.0
            z = try sign * exp(rng.logUnitGamma(1/a) / a)
        case .moyal: z = try -RealLawMath.logTwo - rng.logUnitGamma(0.5)
        case .logGamma(let a,_,_): z = try rng.logUnitGamma(a)
        case .logitBeta(let a,let b,_,_): z = try rng.logUnitGamma(a) - rng.logUnitGamma(b)
        case .doubleGamma(let a,_,_):
            let sign = rng.uniform() < 0.5 ? -1.0 : 1.0
            z = try sign * exp(rng.logUnitGamma(a))
        case .slash(let n,_,_): z = rng.standardNormal() / pow(rng.uniform(),1/n)
        case .jonesFaddyT(let a,let b,_,_):
            let odds = try rng.logUnitGamma(a) - rng.logUnitGamma(b)
            z = sqrt(a + b) * sinh(0.5 * odds)
        case .generalizedT(let p,let q,_,_):
            let odds = try rng.logUnitGamma(1/p) - rng.logUnitGamma(q)
            z = (rng.uniform() < 0.5 ? -1.0 : 1.0) * exp((log(q) + odds) / p)
        case .normalLaplace(_,_,let l,let r):
            let normal = try rng.normal(mean: m,standardDeviation: s)
            let delta = try rng.exponential(rate: r) - rng.exponential(rate: l)
            return try RandomMath.finite(normal + delta)
        case .skewNormal(let a,_,_): z = try SkewLaw(shape: a,df: nil).sample(&rng)
        case .skewT(let n,let a,_,_): z = try SkewLaw(shape: a,df: n).sample(&rng)
        case .exGaussian(_,_,let rate):
            let normal = try rng.normal(mean: m,standardDeviation: s)
            return try RandomMath.finite(normal + rng.exponential(rate: rate))
        case .johnsonSU(let a,let b,_,_): z = sinh((rng.standardNormal() - a) / b)
        case .sinhArcsinh(let a,let b,_,_): z = sinh((asinh(rng.standardNormal()) + a) / b)
        case .tukeyGH(let g,let h,_,_): z = TukeyGHLaw(g: g,h: h).transform(rng.standardNormal())
        default:
            guard let twoPiece else { throw ProbabilityError.numerical("兩側分配") }
            z = try twoPiece.sample(&rng)
        }
        return try RandomMath.finite(m.addingProduct(s,z))
    }
}
