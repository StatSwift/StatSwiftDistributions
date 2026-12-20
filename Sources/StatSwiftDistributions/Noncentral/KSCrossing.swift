import Foundation

extension FiniteKS {
    /// 在 [0,n] 上放置單位率卜瓦松過程。給定總數 n 後，抵達時刻除以 n 即為均勻次序統計量。
    /// pᵢ = i − nx 處須有至多 i−1 個點，qⱼ = j + nx 處須有至少 j+1 個點。
    func crossing(_ x: Double) throws -> (density: Double, tails: ProbabilityTails) {
        let width = n * x, first = Int(floor(width)) + 1
        var i = first, j = 0, previous = 0.0, last = 0
        var state = Array(repeating: 0.0, count: size + 1)
        var left = state, right = state
        state[0] = 1
        let collectUpper = width * x > 0.4
        var crossed = CompensatedSum()
        while i <= size || Double(j) + width < n {
            if (i + j) & 63 == 0 { try Task.checkCancellation() }
            let p = i <= size ? Double(i) - width : .infinity
            let q = Double(j) + width
            let time = min(p, q)
            let top = min(size, i - 1)
            let steps = poissonWeights(time - previous)
            let suffix = collectUpper ? poissonWeights(n - time) : []
            var next = Array(repeating: 0.0, count: size + 1)
            // 點數超過下一個 pᵢ 的上限便必然跨界，當下即計入，後續不重複計數。
            for k in j...last where state[k] > 0 {
                let weight = state[k]
                for index in k...top {
                    let mass = steps[index - k]
                    if mass == 0 { break }
                    next[index] += weight * mass
                }
                if collectUpper && top < size {
                    var failure = 0.0
                    for index in (top + 1)...size {
                        let mass = steps[index - k]
                        if mass == 0 { break }
                        let term = mass * suffix[size - index]
                        failure += term
                        // 相鄰項的比值單調遞減。比值低於 1/2 後剩餘總和不超過當前項。
                        if term < 1e-17 * failure && Double(size - index) * (time - previous)
                            <= 0.5 * Double(index - k + 1) * (n - time) { break }
                    }
                    crossed.add(weight * failure)
                }
            }
            if p <= q {
                left[i] = next[i - 1]
                i += 1
            } else {
                right[j] = next[j]
                if collectUpper { crossed.add(next[j] * suffix[size - j]) }
                next[j] = 0
                j += 1
            }
            previous = time
            state = next
            last = top
        }

        let normalizer = ProbabilityMath.gammaFront(n, z: n, logZ: log(n)) - log(n)
        let tails: ProbabilityTails
        if collectUpper {
            tails = try .fromLog(log(crossed.value) - normalizer, upper: true)
        } else {
            let suffix = poissonWeights(n - previous)
            var inside = CompensatedSum()
            for k in j...last { inside.add(state[k] * suffix[size - k]) }
            tails = try .fromLog(log(inside.value) - normalizer)
        }

        // 在 pᵢ 固定一點，左側恰有 i−1 點，右側反射後恰為 qₙ₋ᵢ 的前段。
        // 兩個方向的密度相同。各項皆非負，無須對極小尾機率作數值微分。
        var hits = CompensatedSum()
        for index in first...size { hits.add(left[index] * right[size - index]) }
        guard hits.value > 0 else { throw ProbabilityError.numerical("雙側 KS 密度") }
        return (log(2 * n) + log(hits.value) - normalizer, tails)
    }

    private func poissonWeights(_ rate: Double) -> [Double] {
        var weights = Array(repeating: 0.0, count: size + 1)
        weights[0] = exp(-rate)
        for i in 1...size {
            weights[i] = weights[i - 1] * (rate / Double(i))
            if weights[i] == 0 { break }
        }
        return weights
    }
}
