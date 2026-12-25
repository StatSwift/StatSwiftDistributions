import Foundation

/// 低維矩形機率的逐層求積。給定前面的座標後，常態與 t 的條件分配都是同族的一維分配。
struct RectangleQuadrature {
    private struct LimitReached: Error {}

    let problem: OrderedRectangle
    let limit: Int
    private(set) var evaluations = 0
    private var errorSum = 0.0

    init(problem: OrderedRectangle, limit: Int) {
        self.problem = problem
        self.limit = limit
    }

    /// 超過求值上限時傳回 nil，由呼叫端改用格點法。
    mutating func probability(degreesOfFreedom: Double?) throws -> (value: Double, error: Double)? {
        do {
            guard let n = degreesOfFreedom else { return try integral(nil, scale: 1) }
            if n <= 1e6 {
                // 一維 t 的尾機率在自由度大時會損失位數，計入誤差估計。
                let result = try integral(n, scale: 1)
                return (result.value, result.error + 2e-17 * n)
            }
            // 自由度極大時，V = χ²/ν 集中在 1 附近。三點公式配合 V 的平均與變異數，餘項為 O(ν⁻²)。
            let step = sqrt(6 / n)
            var value = 0.0, error = 4 / n / n
            for (v, w) in [(1, 2.0 / 3), (1 - step, 1.0 / 6), (1 + step, 1.0 / 6)] {
                let part = try integral(nil, scale: v.squareRoot())
                value += w * part.value
                error += w * part.error
            }
            return (value, error)
        } catch is LimitReached {
            return nil
        }
    }

    private mutating func integral(_ n: Double?, scale: Double) throws -> (value: Double, error: Double) {
        errorSum = 0
        let a = problem.lower.map { $0 * scale }, b = problem.upper.map { $0 * scale }
        let value = try level(0, [], 0, a, b, n)
        return (value, errorSum + 1e-12 * value)
    }

    /// 給定前 i 個標準化座標 y，其餘座標的條件機率。
    private mutating func level(
        _ i: Int, _ y: [Double], _ squares: Double, _ a: [Double], _ b: [Double], _ n: Double?
    ) throws -> Double {
        let l = problem.factor, d = problem.dimension
        func shift(_ j: Int) -> Double { y.indices.reduce(0) { $0 + l[j][$1] * y[$1] } }
        let low = (a[i] - shift(i)) / l[i][i], high = (b[i] - shift(i)) / l[i][i]
        // t 的條件分配：自由度 ν + i，尺度 √((ν + Σy²)/(ν + i))。
        let df = n.map { $0 + Double(i) }
        let spread = n.map { (($0 + squares) / ($0 + Double(i))).squareRoot() } ?? 1
        if i == d - 1 {
            evaluations += 1
            if evaluations > limit { throw LimitReached() }
            guard let df else { return NormalInterval(low, high).probability }
            return try exp(TruncatedContinuous.interval(
                ContinuousDistribution.studentT(degreesOfFreedom: df), after: low / spread, through: high / spread
            ))
        }

        // 後面座標的界限在 y 軸上的位置與轉折寬度，用來切開積分範圍。
        var marks = [0.0, -2, 2, -6, 6].map { $0 * spread }
        for j in (i + 1)..<d where l[j][i] != 0 {
            let used = (0...i).reduce(0) { $0 + l[j][$1] * l[j][$1] }
            let width = max(0, 1 - used).squareRoot() * spread / abs(l[j][i])
            for bound in [a[j], b[j]] where bound.isFinite {
                let center = (bound - shift(j)) / l[j][i]
                marks += [center - 3 * width, center, center + 3 * width]
            }
        }
        // t 以 y = spread·√ν·sinh(v) 代換，密度變成 cosh(v)^(−ν) 的常數倍。
        let unit = df.map { spread * $0.squareRoot() } ?? 1
        let front = df.map { exp(DistributionFunctions.logBetaNormalizer($0 / 2, 0.5)) }
            ?? exp(-ProbabilityMath.halfLogTwoPi)
        let edge = df.map { min(700, 90 / $0 + min(log(2.0), 14 / $0.squareRoot())) } ?? 38
        func coordinate(_ t: Double) -> Double { df == nil ? t : asinh(t / unit) }
        let start = max(-edge, coordinate(low)), end = min(edge, coordinate(high))
        guard start < end else { return 0 }
        let points = [start] + marks.map(coordinate).filter { $0 > start && $0 < end }.sorted() + [end]
        return try adaptive(points, tolerance: i == 0 ? 1e-11 : 1e-13, outermost: i == 0) { solver, v in
            let t: Double, weight: Double
            if let df {
                t = unit * sinh(v)
                weight = front * exp(-df * (abs(v) + log1p(exp(-2 * abs(v))) - log(2.0)))
            } else {
                t = v
                weight = front * exp(-0.5 * v * v)
            }
            if weight == 0 { return 0 }
            return try weight * solver.level(i + 1, y + [t], squares + t * t, a, b, n)
        }
    }

    /// 各段以 8 點公式對照兩段 8 點公式，容許差相對於整個積分的初估。
    private mutating func adaptive(
        _ points: [Double], tolerance: Double, outermost: Bool,
        _ f: (inout Self, Double) throws -> Double
    ) throws -> Double {
        func estimate(_ solver: inout Self, _ a: Double, _ b: Double) throws -> Double {
            let center = 0.5 * (a + b), half = 0.5 * (b - a)
            var sum = 0.0
            for (node, weight) in CompositeQuadrature.eight {
                sum += try weight * (f(&solver, center - half * node) + f(&solver, center + half * node))
            }
            return half * sum
        }
        var stack: [(a: Double, b: Double, value: Double, depth: Int)] = []
        for (a, b) in zip(points, points.dropFirst()) where a < b {
            stack.append((a, b, try estimate(&self, a, b), 0))
        }
        var accepted = CompensatedSum()
        var pending = stack.reduce(0) { $0 + $1.value }
        while let panel = stack.popLast() {
            try Task.checkCancellation()
            let middle = 0.5 * (panel.a + panel.b)
            let left = try estimate(&self, panel.a, middle), right = try estimate(&self, middle, panel.b)
            let change = abs(left + right - panel.value)
            pending += left + right - panel.value
            let total = abs(accepted.value + pending)
            if change <= tolerance * total || panel.depth >= 40 {
                accepted.add(left + right)
                pending -= left + right
                if outermost { errorSum += change }
            } else {
                stack.append((panel.a, middle, left, panel.depth + 1))
                stack.append((middle, panel.b, right, panel.depth + 1))
            }
        }
        return accepted.value
    }
}
