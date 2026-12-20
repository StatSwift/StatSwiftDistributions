import Foundation

/// 離散時間的吸收分配。時間從 1 起算，包含首次進入終止狀態的那一次。
public struct WaitingTimeDistribution: IntegerLaw, Equatable {
    private static let maxStates = 64
    private let initial: [Double]
    private let powers: [[[Double]]]
    private let low: Int
    private let high: Int?

    /// 每次獨立抽到等機率類別，直到集滿 target 種。省略 target 時收集全部類別。
    public static func couponCollector(categories n: Int, target: Int? = nil) throws -> Self {
        let r = target ?? n
        guard (1...DiscreteMath.limit).contains(n), (1...min(n, maxStates)).contains(r) else {
            throw ProbabilityError.invalidParameter("集滿類別數或狀態數")
        }
        var rows = emptyRows(r)
        for i in 0..<r {
            rows[i][i] = Double(i) / Double(n)
            rows[i][i + 1] = Double(n - i) / Double(n)
        }
        return try starting(at: 0, rows: rows)
    }

    /// 首次出現指定的連續伯努利結果。樣式內可有重疊的前後綴。
    public static func pattern(_ values: [Bool], probability p: Double) throws -> Self {
        let n = values.count
        guard (1...maxStates).contains(n), (0...1).contains(p) else {
            throw ProbabilityError.invalidParameter("樣式長度或伯努利機率")
        }
        let matcher = BernoulliPattern(values)
        var rows = emptyRows(n)
        for i in 0..<n {
            rows[i][matcher.next[i][1]] += p
            rows[i][matcher.next[i][0]] += 1 - p
        }
        return try starting(at: 0, rows: rows)
    }

    /// 每次資本增減 1，首次碰到 0 或 goal 的時間。
    public static func gamblerRuin(initial: Int, goal: Int, winProbability p: Double) throws -> Self {
        guard (2...(maxStates + 1)).contains(goal), (1..<goal).contains(initial), (0...1).contains(p) else {
            throw ProbabilityError.invalidParameter("起始資本、目標或勝率")
        }
        let n = goal - 1
        var rows = emptyRows(n)
        for i in 0..<n {
            rows[i][i + 1] += p
            rows[i][i == 0 ? n : i - 1] += 1 - p
        }
        return try starting(at: initial - 1, rows: rows)
    }

    private static func emptyRows(_ n: Int) -> [[Double]] {
        [[Double]](repeating: [Double](repeating: 0, count: n + 1), count: n)
    }

    private static func starting(at i: Int, rows: [[Double]]) throws -> Self {
        var start = [Double](repeating: 0, count: rows.count)
        start[i] = 1
        return try phaseType(initial: start, transitions: rows)
    }

    /// 離散相位型分配。initial 為 n 個暫態的起始機率。
    /// transitions 每列有 n+1 個機率，最後一欄為吸收機率，所有暫態都須可達吸收狀態。
    public static func phaseType(initial: [Double], transitions rows: [[Double]]) throws -> Self {
        let n = initial.count
        func valid(_ row: [Double]) -> Bool {
            row.allSatisfy { (0...1).contains($0) } && abs(compensatedSum(row) - 1) <= 1e-13
        }
        guard (1...maxStates).contains(n), rows.count == n, valid(initial),
              rows.allSatisfy({ $0.count == n + 1 && valid($0) }) else {
            throw ProbabilityError.invalidParameter("起始機率或轉移矩陣")
        }
        var reachable = Set([n])
        for _ in 0..<n {
            for i in 0..<n where rows[i].indices.contains(where: { rows[i][$0] > 0 && reachable.contains($0) }) {
                reachable.insert(i)
            }
        }
        guard reachable.count == n + 1 else { throw ProbabilityError.invalidParameter("存在無法吸收的狀態") }

        var active = Set(initial.indices.filter { initial[$0] > 0 })
        var first = n, last = 0
        for t in 1...n {
            var next = Set<Int>()
            for i in active {
                if rows[i][n] > 0 { first = min(first, t); last = t }
                for j in 0..<n where rows[i][j] > 0 { next.insert(j) }
            }
            active = next
            if active.isEmpty { break }
        }
        let high = active.isEmpty ? last : nil
        var matrix = rows.map { normalized($0.map { log($0) }) }
        matrix.append([Double](repeating: -.infinity, count: n) + [0])
        var powers = [matrix]
        // 儲存 T^(2^j)。可表示的最大片段為 2^52，有限等待時間只需到最後一次吸收。
        var span = 1
        while span <= (high ?? DiscreteMath.limit) / 2 {
            try Task.checkCancellation()
            matrix = matrix.map { advance($0, by: matrix) }
            powers.append(matrix)
            span *= 2
        }
        let start = normalized(initial.map { log($0) }) + [-Double.infinity]
        return Self(initial: start, powers: powers, low: first, high: high)
    }

    private static func normalized(_ logs: [Double]) -> [Double] {
        let z = logs.reduce(-Double.infinity, ProbabilityMath.logAdd)
        return logs.map { $0 - z }
    }

    /// 以對數相乘與相加，保留極小的首次到達機率。每次平方重新正規化，避免長時間累積誤差。
    private static func advance(_ row: [Double], by matrix: [[Double]]) -> [Double] {
        var out = [Double](repeating: -.infinity, count: row.count)
        for i in row.indices where row[i].isFinite {
            for j in row.indices where matrix[i][j].isFinite {
                out[j] = ProbabilityMath.logAdd(out[j], row[i] + matrix[i][j])
            }
        }
        return normalized(out)
    }

    private func state(after k: Int) -> [Double] {
        var row = initial, remaining = k, bit = 0
        while remaining > 0 {
            if remaining & 1 == 1 { row = Self.advance(row, by: powers[bit]) }
            remaining >>= 1
            bit += 1
        }
        return row
    }

    public func logProbability(of k: Int) throws -> Double {
        if k < low || k > (high ?? Int.max) { return -.infinity }
        try DiscreteMath.checkIndex(k)
        let row = state(after: k - 1), n = initial.count - 1
        var mass = -Double.infinity
        for i in 0..<n { mass = ProbabilityMath.logAdd(mass, row[i] + powers[0][i][n]) }
        return try DiscreteMath.checkedLog(mass)
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        if k < low { return .below }
        if let high, k >= high { return .above }
        try DiscreteMath.checkIndex(k)
        let row = state(after: k)
        let lower = row[initial.count - 1], upper = row.dropLast().reduce(-Double.infinity, ProbabilityMath.logAdd)
        return try .fromLog(min(lower, upper), upper: upper < lower)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        try DiscreteMath.quantile(p, upper: upperTail, low: low, high: high, tails: tails)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int { try quantile(rng.uniform()) }

    public func moments() throws -> DistributionMoments {
        let n = initial.count - 1
        let matrix = powers[0].dropLast().map { row in row.map { exp($0) } }
        // 解 (I−T)h = c。消去狀態時保留離開該狀態的各個正項，不從 1 減去接近 1 的機率。
        func solve(_ costs: [Double]) throws -> [Double] {
            var p = matrix, h = costs
            for i in (0..<n).reversed() {
                p[i][i] = 0
                let exit = compensatedSum(p[i])
                guard exit > 0 else { throw ProbabilityError.numerical("吸收狀態的離開機率") }
                h[i] /= exit
                guard h[i].isFinite else { throw ProbabilityError.numerical("吸收時間動差") }
                for j in 0...n { p[i][j] /= exit }
                for j in 0..<i where p[j][i] > 0 {
                    let weight = p[j][i]
                    h[j] += weight * h[i]
                    p[j][i] = 0
                    for k in 0...n { p[j][k] += weight * p[i][k] }
                }
            }
            for i in 0..<n {
                for j in 0..<i { h[i] += p[i][j] * h[j] }
            }
            return h
        }
        let means = try solve([Double](repeating: 1, count: n)) + [0.0]
        func average(_ p: [Double]) -> Double {
            compensatedSum((0..<n).lazy.map { p[$0] * means[$0] })
        }
        func spread(_ p: [Double]) -> Double {
            let center = average(p)
            return compensatedSum((0...n).lazy.map { i in
                let d = means[i] - center
                return p[i] * d * d
            })
        }
        let variances = try solve(matrix.map(spread)), start = initial.map { exp($0) }
        let variance = spread(start) + compensatedSum((0..<n).lazy.map { start[$0] * variances[$0] })
        return try .init(average(start), variance)
    }
}
