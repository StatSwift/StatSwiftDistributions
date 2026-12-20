import Foundation

extension RealDistribution {
    private func extremeLogT(_ z: Double, _ a: Double) -> Double {
        let t = a * z
        if t == 0 { return -z }
        if t == .infinity { return -(log(abs(a)) + log(abs(z))) / a }
        return -log1p(t) / a
    }

    func standardLogDensity(_ z: Double) throws -> Double {
        typealias M = RealLawMath
        switch self {
        case .gumbelMax: return -z - exp(-z)
        case .gumbelMin: return z - exp(z)
        case .generalizedExtremeValue(let a,_,_):
            let y = extremeLogT(z,a)
            if y > 710 { return -.infinity }
            return (1 + a) * y - exp(y)
        case .generalizedNormal(let a,_,_):
            return -M.logTwo - ProbabilityMath.logGammaOnePlus(1/a) - pow(abs(z),a)
        case .hyperbolicSecant: return -M.logPi - M.logCosh(z)
        case .moyal: return -ProbabilityMath.halfLogTwoPi - 0.5 * (z + exp(-z))
        case .logGamma(let a,_,_): return ProbabilityMath.gammaFront(a,z: exp(z),logZ: z)
        case .logitBeta(let a,let b,_,_):
            return ProbabilityMath.betaFront(a,b,logX: -ProbabilityMath.softplus(-z),logY: -ProbabilityMath.softplus(z))
        case .doubleGamma(let a,_,_):
            return try ContinuousDistribution.gamma(shape: a,rate: 1).logDensity(at: abs(z)) - M.logTwo
        case .doubleWeibull(let a,_,_):
            return try ContinuousDistribution.weibull(shape: a,scale: 1).logDensity(at: abs(z)) - M.logTwo
        case .slash(let a,_,_): return try M.slashDensity(z,a)
        case .jonesFaddyT(let a,let b,_,_):
            let odds = 2 * asinh(z / sqrt(a + b))
            let logBeta = ProbabilityMath.betaFront(a,b,logX: -ProbabilityMath.softplus(-odds),logY: -ProbabilityMath.softplus(odds))
            return logBeta + M.logTwo - log(hypot(z,sqrt(a + b)))
        case .generalizedT(let p,let q,_,_):
            let odds = p * log(abs(z)) - log(q)
            return log(p) - M.logTwo + DistributionFunctions.logBetaNormalizer(1/p,q)
                - log(q) / p - (q + 1/p) * ProbabilityMath.softplus(odds)
        case .normalLaplace(_,let s,let l,let r): return try NormalLaplaceLaw(s,l,r).logDensity(z)
        case .skewNormal(let a,_,_): return try SkewLaw(shape: a,df: nil).logDensity(z)
        case .skewT(let n,let a,_,_): return try SkewLaw(shape: a,df: n).logDensity(z)
        case .exGaussian(_,let s,let rate): return try ExGaussianLaw(rate,s).logDensity(z)
        case .johnsonSU(let a,let b,_,_):
            return M.logNormal(a + b * asinh(z)) + log(b) - log(hypot(1,z))
        case .sinhArcsinh(let a,let b,_,_):
            let t = b * asinh(z) - a
            if abs(t) > 360 { return -.infinity }
            return M.logNormal(sinh(t)) + M.logCosh(t) + log(b) - log(hypot(1,z))
        case .tukeyLambda(let a,_,_): return try TukeyLambdaLaw(shape: a).logDensity(z)
        case .tukeyGH(let g,let h,_,_): return try TukeyGHLaw(g: g,h: h).logDensity(z)
        default:
            guard let twoPiece else { throw ProbabilityError.numerical("兩側分配") }
            return try twoPiece.logDensity(z)
        }
    }

    func standardTails(_ z: Double) throws -> ProbabilityTails {
        typealias M = RealLawMath
        if z == -.infinity { return .below }
        if z == .infinity { return .above }
        switch self {
        case .gumbelMax: return try M.exponentialTails(-z).reversed
        case .gumbelMin: return try M.exponentialTails(z)
        case .generalizedExtremeValue(let a,_,_):
            return try M.exponentialTails(extremeLogT(z,a)).reversed
        case .generalizedNormal(let a,_,_):
            let half = try TwoPieceLaw.Half.power(a).tails(abs(z))
            return try .fromLog(half.logUpper - M.logTwo, upper: z >= 0)
        case .hyperbolicSecant:
            let t = abs(z)
            let angle = t > 20 ? -t : log(atan(exp(-t)))
            return try .fromLog(M.logTwo - M.logPi + angle,upper: z >= 0)
        case .moyal:
            let lt = -z - M.logTwo
            return try ProbabilityMath.gammaTails(0.5,z: exp(lt),logZ: lt).reversed
        case .logGamma(let a,_,_): return try ProbabilityMath.gammaTails(a,z: exp(z),logZ: z)
        case .logitBeta(let a,let b,_,_):
            return try ProbabilityMath.betaTails(a,b,logX: -ProbabilityMath.softplus(-z),logY: -ProbabilityMath.softplus(z))
        case .doubleGamma(let a,_,_):
            let half = try ProbabilityMath.gammaTails(a,z: abs(z),logZ: log(abs(z)))
            return try .fromLog(half.logUpper - M.logTwo,upper: z >= 0)
        case .doubleWeibull(let a,_,_):
            return try .fromLog(-M.logTwo - pow(abs(z),a),upper: z >= 0)
        case .slash(let a,_,_):
            let term = try M.slashDensity(z,a) + log(abs(z)) - log(a)
            let normal = try ProbabilityMath.normalTails(abs(z))
            return try .fromLog(ProbabilityMath.logAdd(normal.logUpper,term),upper: z >= 0)
        case .jonesFaddyT(let a,let b,_,_):
            let odds = 2 * asinh(z / sqrt(a + b))
            return try ProbabilityMath.betaTails(a,b,logX: -ProbabilityMath.softplus(-odds),logY: -ProbabilityMath.softplus(odds))
        case .generalizedT(let p,let q,_,_):
            let odds = p * log(abs(z)) - log(q)
            let t = try ProbabilityMath.betaTails(q,1/p,logX: -ProbabilityMath.softplus(odds),logY: -ProbabilityMath.softplus(-odds))
            return try .fromLog(t.logLower - M.logTwo,upper: z >= 0)
        case .normalLaplace(_,let s,let l,let r): return try NormalLaplaceLaw(s,l,r).tails(z)
        case .skewNormal(let a,_,_): return try SkewLaw(shape: a,df: nil).tails(z)
        case .skewT(let n,let a,_,_): return try SkewLaw(shape: a,df: n).tails(z)
        case .exGaussian(_,let s,let rate): return try ExGaussianLaw(rate,s).tails(z)
        case .johnsonSU(let a,let b,_,_): return try ProbabilityMath.normalTails(a + b * asinh(z))
        case .sinhArcsinh(let a,let b,_,_): return try ProbabilityMath.normalTails(sinh(b * asinh(z) - a))
        case .tukeyLambda(let a,_,_): return try TukeyLambdaLaw(shape: a).tails(z)
        case .tukeyGH(let g,let h,_,_): return try ProbabilityMath.normalTails(TukeyGHLaw(g: g,h: h).inverse(z))
        default:
            guard let twoPiece else { throw ProbabilityError.numerical("兩側分配") }
            return try twoPiece.tails(z)
        }
    }

    func standardQuantile(_ q: RealQuantile) throws -> Double {
        func normal() throws -> Double {
            try ContinuousDistribution.normal().quantile(q.u,upperTail: q.upper)
        }
        switch self {
        case .gumbelMax: return -log(-q.logLower)
        case .gumbelMin: return log(-q.logUpper)
        case .generalizedExtremeValue(let a,_,_):
            let y = -log(-q.logLower)
            return a * y == 0 ? y : expm1(a * y) / a
        case .hyperbolicSecant:
            if q.u == 0.5 { return 0 }
            let t = q.u < 1e-10 ? q.logU + RealLawMath.logPi - RealLawMath.logTwo : log(tan(.pi / 2 * q.u))
            return -q.sign * t
        case .johnsonSU(let a,let b,_,_): return try sinh((normal() - a) / b)
        case .sinhArcsinh(let a,let b,_,_): return try sinh((asinh(normal()) + a) / b)
        case .tukeyLambda(let a,_,_): return q.sign * TukeyLambdaLaw(shape: a).magnitude(-q.logU)
        case .tukeyGH(let g,let h,_,_): return try TukeyGHLaw(g: g,h: h).transform(normal())
        case .doubleWeibull(let a,_,_): return q.sign * pow(-(q.logU + RealLawMath.logTwo),1/a)
        case .generalizedNormal, .generalizedT, .slash, .doubleGamma:
            if q.u == 0.5 { return 0 }
            return try q.sign * RealLawMath.bisect(0,.infinity) { try standardTails($0).logUpper > q.logU }
        default:
            if q.u == 0.5 {
                let center = try standardTails(0)
                if center.logLower == center.logUpper { return 0 }
            }
            return try q.solve(-.infinity,.infinity,tails: standardTails)
        }
    }
}
