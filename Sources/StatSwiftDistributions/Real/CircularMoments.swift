import Foundation

extension CircularDistribution {
    /// 在選定的整圈區間上依一般實數計算平均數與變異數。
    public func moments() throws -> DistributionMoments {
        let (m,_,_) = try parameters()
        let variance: Double
        switch self {
        case .vonMises(_,let k):
            variance = try VonMisesLaw(k).average { $0 * $0 }
        case .wrappedCauchy(_,let p):
            // π²/3 + 4 Li₂(−ρ) = 4 ∫[ρ,1] log(1+t)/t dt，靠近 1 時不相消。
            variance = try 4 * RealQuadrature.integrate([p,1]) { log1p($0) / $0 }
        case .cardioid(_,let p): variance = .pi * .pi / 3 - 4 * p
        case .wrappedNormal(_,let s): variance = WrappedNormalLaw(sd: s).variance()
        case .wrappedLaplace(_,let s):
            let y = .pi / s
            if y < 0.05 {
                let t = y * y
                variance = .pi * .pi * (1.0 / 3 - t * (7.0 / 180 - t * (31.0 / 7560 - t * 127 / 302400)))
            } else { variance = 2 * s * (s - .pi / sinh(y)) }
        case .powerCosine(_,let a): variance = 2 * RealLawMath.logGammaMoments(1 + a).1
        case .wrappedExponential(_,let rate):
            let width = 2 * Double.pi, t = width * rate
            let mean: Double
            if t < 0.1 {
                let d = t * t
                let shift = 1.0 / 12 - d * (1.0 / 720 - d * (1.0 / 30240 - d / 1209600))
                mean = width * (0.5 - t * shift)
                let v = 1.0 / 12 - d * (1.0 / 240 - d * (1.0 / 6048 - d * (1.0 / 172800 - d / 5322240)))
                variance = width * width * v
            } else {
                mean = 1 / rate - width / expm1(t)
                let norm = -expm1(-t)
                variance = 1 / rate / rate - width * width * exp(-t) / norm / norm
            }
            return try .init(m + mean,variance)
        }
        return try .init(m,variance)
    }

    /// 圓形變異數為 1 − R。在 R 接近 1 時直接求差值。
    public func circularMoments() throws -> CircularMoments {
        let (m,_,_) = try parameters()
        let resultant: Double, variance: Double, direction: Double?
        switch self {
        case .vonMises(_,let k):
            let law = try VonMisesLaw(k)
            if k < 0.5 {
                let integral = try RealQuadrature.integrate([0,.pi / 2]) { t in
                    let c = cos(t)
                    return c * exp(-law.loss(t)) * (-expm1(-2 * k * c))
                }
                resultant = 2 * integral / exp(law.logNorm)
                variance = 1 - resultant
            } else {
                variance = try law.average { t in
                    let y = sin(t / 2)
                    return 2 * y * y
                }
                resultant = 1 - variance
            }
            direction = k == 0 ? nil : m
        case .wrappedCauchy(_,let p), .cardioid(_,let p):
            resultant = p
            variance = 1 - p
            direction = p == 0 ? nil : m
        case .wrappedNormal(_,let s):
            resultant = exp(-0.5 * s * s)
            variance = -expm1(-0.5 * s * s)
            direction = m
        case .wrappedLaplace(_,let s):
            resultant = 1 / (1 + s * s)
            variance = s < 1 ? s * s * resultant : 1 - resultant
            direction = m
        case .powerCosine(_,let a):
            resultant = a / (1 + a)
            variance = 1 / (1 + a)
            direction = a == 0 ? nil : m
        case .wrappedExponential(_,let rate):
            let r = hypot(1,rate)
            resultant = rate / r
            variance = 1 / r / r / (1 + resultant)
            direction = m + atan2(1,rate)
        }
        return .init(meanDirection: direction,resultantLength: resultant,circularVariance: variance)
    }
}
