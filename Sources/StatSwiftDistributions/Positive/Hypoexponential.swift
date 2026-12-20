import Foundation

/// 依序完成 n 個獨立指數階段。狀態 j 代表已完成 j 個階段，n 為吸收狀態。
/// 以共同卜瓦松時鐘推進各階段，機率全為正項，容許相等或極接近的率。
struct PositiveHypoexponential: PositiveKernel {
    let rates: [Double]

    private var common: ContinuousDistribution? {
        guard rates.allSatisfy({ $0 == rates[0] }) else { return nil }
        return .gamma(shape: Double(rates.count), rate: rates[0])
    }

    private func transition(_ x: Double) throws -> [Double] {
        let n = rates.count, maxRate = rates.max() ?? 0
        let logTime = log(x), full = logTime + log(maxRate)
        let jump = rates.map { ProbabilityMath.logRatio($0, maxRate) }
        let stay = rates.map {
            $0 < 0.5 * maxRate ? log1p(-$0 / maxRate) : log(maxRate - $0) - log(maxRate)
        } + [0]
        // 長鏈採線性記憶體逐步遞推。其餘先求短時間轉移矩陣，再連續平方。
        let direct = full <= 0 || n > 128
        if direct && Double(n) * (Double(n) + 4 * exp(full) + 32) > 50_000_000 {
            throw ProbabilityError.didNotConverge("串聯指數的卜瓦松級數")
        }
        let steps = direct ? 0 : max(0, Int(ceil(full / PositiveMath.logTwo)) + 1)
        let logMu = full - Double(steps) * PositiveMath.logTwo
        let mu = exp(logMu)
        func row(_ start: Int) throws -> [Double] {
            var state = [Double](repeating: -.infinity, count: n + 1)
            var total = state
            state[start] = 0
            total[start] = -mu
            // 完成 j 階後再多 k 步，與恰好 j 步相比，權重比至多 μ^k/k!。
            let last = n - start + Int(ceil(4 * mu)) + 32
            var weight = -mu
            for k in 1...last {
                if k & 1023 == 0 { try Task.checkCancellation() }
                if k.isMultiple(of: 64) {
                    weight = ProbabilityMath.gammaFront(Double(k), z: mu, logZ: logMu) - log(Double(k))
                } else {
                    weight += logMu - log(Double(k))
                }
                for j in (start...min(start + k, n)).reversed() {
                    let move = j > start ? state[j - 1] + jump[j - 1] : -.infinity
                    state[j] = ProbabilityMath.logAdd(state[j] + stay[j], move)
                    total[j] = ProbabilityMath.logAdd(total[j], state[j] + weight)
                }
            }
            total[start] = -exp(log(rates[start]) + logTime - Double(steps) * PositiveMath.logTwo)
            return total
        }
        if steps == 0 { return try row(0) }
        var matrix = try (0..<n).map { try row($0) }
        var absorbed = [Double](repeating: -.infinity, count: n + 1)
        absorbed[n] = 0
        matrix.append(absorbed)
        for count in (0..<steps).reversed() {
            try Task.checkCancellation()
            var next = matrix
            for i in 0..<n {
                next[i][i] = -exp(log(rates[i]) + logTime - Double(count) * PositiveMath.logTwo)
                for j in (i + 1)...n {
                    var sum = -Double.infinity
                    for k in i...j {
                        sum = ProbabilityMath.logAdd(sum, matrix[i][k] + matrix[k][j])
                    }
                    next[i][j] = sum
                }
            }
            matrix = next
        }
        return matrix[0]
    }

    func logPDF(_ x: Double) throws -> Double {
        if let common { return try common.logDensity(at: x) }
        if x == 0 { return -.infinity }
        let last = rates.count - 1
        return try transition(x)[last] + log(rates[last])
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        if let common { return try common.tails(at: x) }
        let row = try transition(x)
        let lower = row[rates.count]
        let upper = row.dropLast().reduce(-Double.infinity, ProbabilityMath.logAdd)
        return try .fromLog(min(lower, upper), upper: upper < lower)
    }

    func moments() throws -> DistributionMoments {
        var m = CompensatedSum(), v = CompensatedSum()
        for rate in rates {
            m.add(1 / rate)
            v.add(1 / rate / rate)
        }
        return try .init(m.value, v.value)
    }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        var sum = CompensatedSum()
        for rate in rates { sum.add(try rng.exponential(rate: rate)) }
        return sum.value
    }
}
