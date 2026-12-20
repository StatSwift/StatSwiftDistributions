import Foundation

extension SimulationRNG {
    /// 例 2.6。由 erfc 與廣義反函數求標準常態分位數，兩側都在較小的尾端機率上反解。
    public mutating func normalByInversion() throws -> Double {
        let u = uniform()
        let x = try Self.generalizedInverse(probability: min(u, 1 - u), lower: -10, upper: 0) {
            0.5 * erfc(-$0 / sqrt(2.0))
        }
        return u < 0.5 ? x : -x
    }

    /// A.3。保留同一個半徑與角度得到的兩個獨立標準常態亂數。
    public mutating func boxMullerPair() -> (Double, Double) {
        let radius = sqrt(-2 * log(uniform()))
        let angle = 2 * Double.pi * uniform()
        return (radius * cos(angle), radius * sin(angle))
    }

    /// A.8。從正方形抽到開單位圓內為止，再改變半徑。
    public mutating func polarNormalPair(maxAttempts: Int = 100_000) throws -> (Double, Double) {
        try RandomMath.checkAttempts(maxAttempts)
        for _ in 0..<maxAttempts {
            let a = 2 * uniform() - 1, b = 2 * uniform() - 1
            let r2 = a * a + b * b
            guard r2 > 0 && r2 < 1 else { continue }
            let factor = sqrt(-2 * log(r2) / r2)
            return (a * factor, b * factor)
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }

    /// A.9 與例 2.18。由兩個單位速率指數亂數抽取半常態，再給予隨機正負號。
    public mutating func normalByExponentialRejection(maxAttempts: Int = 100_000) throws -> Double {
        try RandomMath.checkAttempts(maxAttempts)
        for _ in 0..<maxAttempts {
            let y = -log(uniform()), difference = y - 1
            if -log(uniform()) > 0.5 * difference * difference {
                return uniform() < 0.5 ? y : -y
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }

    /// 例 2.22、習題 2.34。標準柯西提議，以 1 − x²/2 作為未正規化常態的下界。
    public mutating func normalByCauchyRejection(
        maxAttempts: Int = 100_000
    ) throws -> RejectionDraw<Double> {
        try squeezedRejection(
            maxAttempts: maxAttempts, proposal: { try $0.cauchy() },
            logEnvelope: { x in
                let half = 0.5 * x * x
                // 在相切點附近保留包絡與目標的非負差距。
                if abs(half - 0.5) < 0.01 { return RandomMath.logResidual(half - 0.5) - half }
                return log(2.0) - 0.5 - log1p(x * x)
            },
            logLowerBound: { x in
                let half = 0.5 * x * x
                return half < 1 ? log1p(-half) : -.infinity
            },
            logTarget: { -0.5 * $0 * $0 }
        )
    }

    /// 習題 2.10。只供比較的中央極限定理近似，取值範圍有限，無法重現常態尾端。
    public mutating func approximateNormalByUniformSum(count: Int = 12) throws -> Double {
        guard count > 0 else { throw SimulationError.invalidSampleCount }
        var sum = 0.0
        for _ in 0..<count { sum += uniform() - 0.5 }
        return sum * sqrt(12 / Double(count))
    }

    public mutating func cauchyByNormalRatio(maxAttempts: Int = 100_000) throws -> Double {
        let (x, y) = try polarNormalPair(maxAttempts: maxAttempts)
        return try RandomMath.finite(x / y)
    }

    /// 例 2.20。遠端使用平移後的指數提議，支撐集跨過中央時使用均勻或常態提議。
    public mutating func truncatedNormal(
        mean: Double = 0, standardDeviation: Double = 1,
        lower: Double = -.infinity, upper: Double = .infinity,
        maxAttempts: Int = 100_000
    ) throws -> Double {
        guard mean.isFinite && standardDeviation.isFinite && standardDeviation > 0 else {
            throw SimulationError.invalidNormalParameters
        }
        guard lower.nextUp < upper else { throw SimulationError.invalidBounds }
        try RandomMath.checkAttempts(maxAttempts)
        func standardized(_ x: Double) -> Double {
            let delta = x - mean
            if delta.isFinite || !x.isFinite { return delta / standardDeviation }
            return x / standardDeviation - mean / standardDeviation
        }
        let a = standardized(lower), b = standardized(upper)
        guard a.nextUp < b else { throw SimulationError.numericalOverflow }
        let reflected = b <= 0
        let left = reflected ? -b : a, right = reflected ? -a : b
        let width = right - left
        let rate = left >= 0 ? 0.5 * left + 0.5 * hypot(left, 2) : 0
        let mass = left >= 0 ? -expm1(-rate * width) : 0
        for _ in 0..<maxAttempts {
            let z: Double
            if left >= 0 && mass > 0 {
                // 截短指數反函數使上界很靠近下界時仍可抽樣。
                let excess = -log1p(-uniform() * mass) / rate
                let delta = excess - 1 / rate
                guard log(uniform()) <= -0.5 * delta * delta else { continue }
                z = left + excess
            } else if width <= 2 {
                z = RandomMath.interpolate(left, right, uniform())
                guard log(uniform()) <= -0.5 * z * z else { continue }
            } else {
                z = standardNormal()
                guard z > left && z < right else { continue }
            }
            let x = try RandomMath.finite(mean.addingProduct(standardDeviation, reflected ? -z : z))
            return max(lower.nextUp, min(upper.nextDown, x))
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }

    /// A.12。分段提議的尾端為 x⁻²，只能用於自由度至少為 1 的 t 分布。
    public mutating func studentTByKinderman(
        degreesOfFreedom nu: Double, maxAttempts: Int = 100_000
    ) throws -> Double {
        guard nu >= 1 && nu.isFinite else { throw RandomGenerationError.invalidDegreesOfFreedom }
        try RandomMath.checkAttempts(maxAttempts)
        for _ in 0..<maxAttempts {
            let u = uniform(), v = uniform()
            let x = u < 0.5 ? 1 / (4 * u - 1) : 4 * u - 3
            let height = u < 0.5 ? v / (x * x) : v
            if height < 1 - abs(x) / 2 || log(height) < -0.5 * (nu + 1) * log1p(x * x / nu) {
                return x
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }
}
