import Foundation

/// 矩形機率的擬蒙地卡羅。依序將每個座標換成條件機率上的均勻變數（Genz），
/// 再以 Richtmyer 格點的 12 組獨立隨機平移估計平均與標準誤。
struct RectangleLattice {
    private static let shifts = 12

    private let lower, upper: [Double]
    private let factor: [[Double]]
    private let radius: ChiRadius?
    private let generators: [Double]

    init(problem: OrderedRectangle, degreesOfFreedom: Double?) throws {
        lower = problem.lower
        upper = problem.upper
        factor = problem.factor
        radius = try degreesOfFreedom.map(ChiRadius.init)
        generators = Self.primeRoots(count: problem.dimension - 1 + (radius == nil ? 0 : 1))
    }

    func probability(limit: Int, seed: UInt64, tolerance: (Double) -> Double) throws -> RectangleProbability {
        let m = Self.shifts, capacity = max(1, limit / m)
        var rng = SimulationRNG(seed: seed)
        let offsets = (0..<m).map { _ in generators.map { _ in rng.uniform() } }
        var sums = [CompensatedSum](repeating: CompensatedSum(), count: m)
        var y = [Double](repeating: 0, count: lower.count), done = 0, target = min(512, capacity)
        while true {
            for s in 0..<m {
                for k in done..<target {
                    if k & 1023 == 0 { try Task.checkCancellation() }
                    sums[s].add(integrand(Double(k + 1), offsets[s], &y))
                }
            }
            // 同一組平移沿用先前的點，增加點數時不必重算。
            done = target
            let means = sums.map { $0.value / Double(done) }
            let value = means.reduce(0, +) / Double(m)
            let variance = means.reduce(0) { $0 + ($1 - value) * ($1 - value) } / Double(m * (m - 1))
            let error = 3.5 * variance.squareRoot()
            guard value.isFinite, error.isFinite else { throw ProbabilityError.numerical("矩形機率") }
            let converged = error <= tolerance(value)
            if converged || done == capacity {
                return .init(
                    value: min(1, value), errorEstimate: error, evaluations: done * m,
                    converged: converged, method: .lattice
                )
            }
            target = min(capacity, 2 * done)
        }
    }

    private func integrand(_ index: Double, _ offset: [Double], _ y: inout [Double]) -> Double {
        /// 格點座標再摺疊成 |2x − 1|，使被積函數成為週期函數。
        func uniform(_ j: Int) -> Double {
            let x = index * generators[j] + offset[j]
            return min(1 - 1e-16, max(1e-16, abs(2 * (x - x.rounded(.down)) - 1)))
        }
        let last = lower.count - 1
        var s = 1.0, product = 1.0
        if let radius { (s, product) = radius.point(uniform(last)) }
        for i in 0...last {
            var shift = 0.0
            for j in 0..<i { shift += factor[i][j] * y[j] }
            let pivot = factor[i][i]
            let interval = NormalInterval((lower[i] * s - shift) / pivot, (upper[i] * s - shift) / pivot)
            product *= interval.probability
            if product == 0 { return 0 }
            if i < last { y[i] = interval.quantile(uniform(i)) }
        }
        return product
    }

    /// 前 count 個質數平方根的小數部分。
    private static func primeRoots(count: Int) -> [Double] {
        var primes: [Int] = [], candidate = 2
        while primes.count < count {
            if !primes.contains(where: { candidate % $0 == 0 }) { primes.append(candidate) }
            candidate += 1
        }
        return primes.map { Double($0).squareRoot().truncatingRemainder(dividingBy: 1) }
    }
}

/// S = √(χ²_ν/ν) 的抽樣座標。
///
/// 對 z = Φ⁻¹(u) 以分段三次多項式近似 log S，再乘上真實密度與近似座標密度的比值，
/// 所以內插誤差不會造成偏差，也不必對每一點反解卡方分位數。
struct ChiRadius {
    private static let edge = 9.0, step = 0.125

    private let nu: Double
    private let constant: Double
    private var values: [Double] = []
    private var slopes: [Double] = []

    init(_ nu: Double) throws {
        self.nu = nu
        let half = nu / 2
        constant = log(2.0) + half * log(half) - half - DistributionFunctions.logGammaPositive(half)
        if nu > 1e6 { return }
        let law = ContinuousDistribution.chiSquare(degreesOfFreedom: nu)
        for i in 0...Int(2 * Self.edge / Self.step) {
            let z = -Self.edge + Double(i) * Self.step
            // 自由度極小時 χ² 會下溢，改用 P(χ² ≤ x) ≈ (x/2)^(ν/2)/Γ(1+ν/2)。
            let tail = try ProbabilityMath.normalTails(z)
            var t = 0.5 * ((tail.logLower + DistributionFunctions.logGammaPositive(1 + half)) / half + log(2.0) - log(nu))
            if t > -200 {
                let x = try z < 0 ? law.quantile(tail.lower) : law.quantile(tail.upper, upperTail: true)
                t = 0.5 * (log(x) - log(nu))
            }
            values.append(t)
            slopes.append(exp(-0.5 * z * z - ProbabilityMath.halfLogTwoPi - logDensity(t)))
        }
    }

    /// log S 的對數密度。
    private func logDensity(_ t: Double) -> Double { constant + nu * (t - 0.5 * expm1(2 * t)) }

    /// 第 u 分位附近的 S 與權重。
    func point(_ u: Double) -> (Double, Double) {
        let z = min(Self.edge - 1e-9, max(-Self.edge, NormalInterval.inverse(u)))
        if values.isEmpty {
            // Wilson–Hilferty 近似，ν > 10⁶ 時誤差遠小於格點法的誤差。
            let c = 2 / (9 * nu), root = 1 - c + z * c.squareRoot()
            return ((root * root * root).squareRoot(), 1)
        }
        let position = (z + Self.edge) / Self.step, i = Int(position), x = position - Double(i)
        let h = Self.step, change = values[i + 1] - values[i]
        let a = h * slopes[i] - change, b = change - h * slopes[i + 1]
        let t = values[i] + x * change + x * (1 - x) * (a * (1 - x) + b * x)
        let slope = (change + (1 - 2 * x) * (a * (1 - x) + b * x) + x * (1 - x) * (b - a)) / h
        let weight = slope * exp(logDensity(t) + 0.5 * z * z + ProbabilityMath.halfLogTwoPi)
        return (max(exp(t), .leastNormalMagnitude), weight)
    }
}
