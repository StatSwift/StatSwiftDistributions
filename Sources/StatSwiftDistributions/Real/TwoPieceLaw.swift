import Foundation

/// 兩側共用接合點，左右機率與每側未正規化曲線下的面積成正比。
struct TwoPieceLaw {
    enum Half {
        case normal, studentT(Double), logistic, laplace, power(Double)

        var logArea: Double {
            if case .power(let a) = self { return ProbabilityMath.logGammaOnePlus(1 / a) }
            return 0
        }

        func logDensity(_ z: Double) throws -> Double {
            switch self {
            case .normal: return RealLawMath.logTwo + RealLawMath.logNormal(z)
            case .studentT(let n):
                return try RealLawMath.logTwo + ContinuousDistribution.studentT(degreesOfFreedom: n).logDensity(at: z)
            case .logistic: return RealLawMath.logTwo - z - 2 * log1p(exp(-z))
            case .laplace: return -z
            case .power(let a): return -pow(z,a) - logArea
            }
        }

        func tails(_ z: Double) throws -> ProbabilityTails {
            if z == 0 { return .below }
            switch self {
            case .normal:
                return try ProbabilityMath.gammaTails(0.5, z: 0.5 * z * z, logZ: 2 * log(z) - RealLawMath.logTwo)
            case .studentT(let n):
                let t = 2 * log(z) - log(n)
                return try ProbabilityMath.betaTails(0.5,n/2,logX: -ProbabilityMath.softplus(-t),logY: -ProbabilityMath.softplus(t))
            case .logistic:
                if z < 1 { return try .fromLog(log(-expm1(-z)) - log1p(exp(-z))) }
                return try .fromLog(RealLawMath.logTwo - ProbabilityMath.softplus(z), upper: true)
            case .laplace: return try .fromLog(-z, upper: true)
            case .power(let a):
                return try ProbabilityMath.gammaTails(1/a,z: pow(z,a),logZ: a * log(z))
            }
        }

        /// E|Y|、E(Y²)。在乘上兩側尺度之前計算。
        func rawMoments() -> (Double?,Double?) {
            switch self {
            case .normal: return (sqrt(2 / .pi),1)
            case .studentT(let n):
                let m = exp(0.5 * log(n) + DistributionFunctions.logBetaNormalizer((n - 1)/2,0.5) * -1 - RealLawMath.logPi)
                return (n > 1 ? m : nil,n > 2 ? n / (n - 2) : nil)
            case .logistic: return (2 * RealLawMath.logTwo, .pi * .pi / 3)
            case .laplace: return (1,2)
            case .power(let a):
                let gamma = DistributionFunctions.logGammaPositive
                return (exp(gamma(2/a) - gamma(1/a)), exp(gamma(3/a) - gamma(1/a)))
            }
        }

        func sample(_ rng: inout SimulationRNG) throws -> Double {
            switch self {
            case .normal: return abs(rng.standardNormal())
            case .studentT(let n): return try abs(rng.studentT(degreesOfFreedom: n))
            case .logistic: return try abs(rng.logistic())
            case .laplace: return -log(rng.uniform())
            case .power(let a): return try exp(rng.logUnitGamma(1/a) / a)
            }
        }
    }

    let left: Half
    let right: Half
    let l: Double
    let r: Double

    init(_ left: Half, _ right: Half, _ l: Double, _ r: Double) {
        self.left = left
        self.right = right
        self.l = l
        self.r = r
    }

    private var weights: (Double,Double) {
        let logOdds = ProbabilityMath.logRatio(l,r) + (left.logArea - right.logArea)
        return (-ProbabilityMath.softplus(-logOdds),-ProbabilityMath.softplus(logOdds))
    }

    func logDensity(_ x: Double) throws -> Double {
        let (a,b) = weights
        return try x < 0 ? a + left.logDensity(-x/l) - log(l) : b + right.logDensity(x/r) - log(r)
    }

    func tails(_ x: Double) throws -> ProbabilityTails {
        let (a,b) = weights
        let (side,other) = x < 0 ? (a,b) : (b,a)
        let t = try x < 0 ? left.tails(-x/l) : right.tails(x/r)
        let outside = side + t.logUpper
        if outside < -RealLawMath.logTwo { return try .fromLog(outside, upper: x >= 0) }
        return try .fromLog(ProbabilityMath.logAdd(other,side + t.logLower), upper: x < 0)
    }

    func moments(_ location: Double) throws -> DistributionMoments {
        let (a,b) = weights
        let (ml,sl) = left.rawMoments(), (mr,sr) = right.rawMoments()
        guard let ml,let mr else { return try .init(nil,nil) }
        let u = ml * l, v = mr * r, p = exp(a), q = exp(b)
        let mean = location + (q * v - p * u)
        guard let sl,let sr else { return try .init(mean,nil) }
        let within = (p * (sl - ml * ml) * l) * l + (q * (sr - mr * mr) * r) * r
        let between = (p * q * (u + v)) * (u + v)
        return try .init(mean,within + between)
    }

    func sample(_ rng: inout SimulationRNG) throws -> Double {
        let (a,_) = weights
        guard !a.isNaN else { throw ProbabilityError.numerical("兩側權重") }
        if log(rng.uniform()) < a { return try -l * left.sample(&rng) }
        return try r * right.sample(&rng)
    }
}

extension RealDistribution {
    var twoPiece: TwoPieceLaw? {
        switch self {
        case .splitNormal(_,let l,let r): return TwoPieceLaw(.normal,.normal,l,r)
        case .splitStudentT(let n,_,let l,let r): return TwoPieceLaw(.studentT(n),.studentT(n),l,r)
        case .splitLogistic(_,let l,let r): return TwoPieceLaw(.logistic,.logistic,l,r)
        case .asymmetricLaplace(_,let l,let r): return TwoPieceLaw(.laplace,.laplace,l,r)
        case .twoPiecePower(let a,let b,_,let l,let r): return TwoPieceLaw(.power(a),.power(b),l,r)
        default: return nil
        }
    }
}
