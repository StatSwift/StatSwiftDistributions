import Foundation

/// 常態母體下的樣本相關係數。密度來自 Fisher 積分，尾端在 Fisher z 尺度直接積分。
struct SampleCorrelation: ContinuousLaw {
    let n, rho, eta, logConstant: Double

    init(_ count: Int, _ rho: Double) throws {
        guard count >= 3, abs(rho) < 1 else {
            throw ProbabilityError.invalidParameter("樣本相關係數須至少三對觀測且母體相關的絕對值小於一")
        }
        self.rho = rho
        eta = atanh(rho)
        n = Double(count)
        logConstant = log(n - 2) - log(Double.pi) + 0.5 * (log(2.0) - log(n - 1))
    }

    /// Fisher 積分的變數 w 以 sinh(w/2) = √(a/(2(n−1))) tan θ 代換，a = 1−ρr。
    /// 消去 a 的主要冪次，避免大樣本時在零附近的窄峰造成溢位。
    private func logKernel(_ a: Double) throws -> Double {
        var remaining = 8_192
        let integral = try StatisticIntegral.integrate(0, .pi / 2, tolerance: 2e-13, remaining: &remaining) { theta in
            let t = tan(theta), square = (t * t) / (n - 1)
            return exp(-(n - 1) * log1p(square) - 0.5 * log1p(0.5 * a * square) + log1p(t * t))
        }
        return log(integral)
    }

    private func logCosh(_ z: Double) -> Double {
        if abs(z) < 0.5 {
            let h = sinh(z / 2)
            return log1p(2 * h * h)
        }
        return abs(z) + log1p(exp(-2 * abs(z))) - log(2.0)
    }

    /// u = atanh(r) − atanh(ρ)。統一重排大樣本的指數為 −(n−3/2) log cosh u。
    private func transformed(_ u: Double) throws -> Double {
        let c = logCosh(eta), d = logCosh(eta + u), z = logCosh(u)
        let a = exp(z - c - d)
        return try logConstant + 0.5 * (d - c) - (n - 1.5) * z + logKernel(a)
    }

    private func offset(_ x: Double) -> Double {
        let ratio = (x - rho) / 1.0.addingProduct(-x, rho)
        return abs(ratio) < 0.5 ? atanh(ratio) : atanh(x) - eta
    }

    func logDensity(at x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if abs(x) > 1 { return -.infinity }
        if abs(x) == 1 {
            if n != 4 { return n < 4 ? .infinity : -.infinity }
            if rho == 0 { return -log(2.0) }
            let a = 1 - rho * x
            return try logConstant - 3 * logCosh(eta) - 2.5 * log(a) + logKernel(a)
        }
        if rho == 0 {
            return DistributionFunctions.logBetaNormalizer(0.5, (n - 2) / 2) + (n - 4) / 2 * log1p(-x * x)
        }
        return try transformed(offset(x)) - log1p(-x) - log1p(x)
    }

    func tails(at x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= -1 { return .below }
        if x >= 1 { return .above }
        if rho == 0 {
            if n == 4 { return try ContinuousDistribution.uniform(lower: -1, upper: 1).tails(at: x) }
            let shape = (n - 2) / 2
            let small = log1p(-abs(x)) - log(2.0)
            let large = log1p((abs(x) - 1) / 2)
            let tails = try ProbabilityMath.betaTails(shape, shape, logX: small, logY: large)
            return x > 0 ? tails.reversed : tails
        }
        let start = offset(x)
        let upper = start >= 0
        let width = 1 / (sqrt(n - 2) + (n - 2) * abs(tanh(start)))
        let value = try StatisticIntegral.logIntegral(
            center: start, width: width, tolerance: 2e-12, domain: upper ? .upper : .lower, logFunction: transformed
        )
        return try .fromLog(value, upper: upper)
    }

    func quantile(_ p: Double, upperTail: Bool) throws -> Double {
        try StatisticQuantile.solve(p, upperTail, lower: -1, upper: 1, start: 2 * eta, tails: tails(at:))
    }

    func moments() throws -> DistributionMoments {
        if rho == 0 { return try .init(0, 1 / (n - 1)) }
        // 以 ρ 為原點求偏差動差，避免 |ρ| 接近 1 時由兩個接近 1 的數相減。
        func part(_ sign: Double, _ order: Double) throws -> Double {
            let result = try StatisticIntegral.logIntegral(
                center: -0.5 * log(n - 2), width: 1, tolerance: 3e-12
            ) { v in
                let distance = exp(v), u = sign * distance
                if !distance.isFinite || distance == 0 { return -.infinity }
                let logSinh = distance + log(-expm1(-2 * distance)) - log(2.0)
                let logDeviation = logSinh - logCosh(eta) - logCosh(eta + u)
                return try v + transformed(u) + order * logDeviation
            }
            return exp(result)
        }
        let bias = try part(1, 1) - part(-1, 1)
        let second = try part(1, 2) + part(-1, 2)
        return try .init(rho + bias, second - bias * bias)
    }

    func sample(using rng: inout SimulationRNG) throws -> Double {
        try sampleCorrelationProjection(0.5, (n - 2) / 2, rho, &rng)
    }
}
