import Foundation

enum CompoundEvent {
    case point, lower, upper

    func logValue(_ d: CountDistribution, at k: Int) throws -> Double {
        switch self {
        case .point: try d.logProbability(of: k)
        case .lower: try d.tails(at: k).logLower
        case .upper: try d.tails(at: k).logUpper
        }
    }
}

enum CompoundSeries {
    /// 條件事件的機率至多為 1，故剩餘卜瓦松機率即可控制誤差。
    /// 有 end 時，超過 end 的條件事件全屬上尾。
    static func mixture(
        rate: Double, end: Int? = nil, event: CompoundEvent, conditional: (Int) throws -> Double
    ) throws -> Double {
        if rate == 0 { return try conditional(0) }
        guard rate <= Double(DiscreteMath.limit) else { throw ProbabilityError.numerical("混合計數眾數") }
        let d = CountDistribution.poisson(rate: rate)
        let center = min(end ?? DiscreteMath.limit, Int(rate))
        var total = try d.logProbability(of: center) + conditional(center)
        if event == .upper, let end { total = try ProbabilityMath.logAdd(total, d.tails(at: end).logUpper) }
        for direction in [-1, 1] {
            var j = center
            for count in 1...DiscreteMath.maxTerms {
                if direction < 0 ? j == 0 : j == end { break }
                if count & 4095 == 0 { try Task.checkCancellation() }
                j += direction
                let lp = try d.logProbability(of: j)
                total = ProbabilityMath.logAdd(total, try lp + conditional(j))
                let ratio = direction > 0 ? rate / Double(j + 1) : Double(j) / rate
                if ratio < 1 && lp - log1p(-ratio) < total - 38 { break }
                if count == DiscreteMath.maxTerms { throw ProbabilityError.didNotConverge("卜瓦松混合級數") }
            }
        }
        return total
    }

    /// 令 G 為機率母函數，則 (1−az)G″ = aG′/2 + c²G。由係數得到正項遞推。
    /// 參閱 actuar 手冊 C.4，使用 shape = λ = 1/φ。
    static func inverseGaussian(mean: Double, shape: Double, k: Int, event: CompoundEvent) throws -> Double {
        let t = log(2.0) + 2 * log(mean) - log(shape)
        let logRoot = ProbabilityMath.softplus(t) / 2
        let logA = -ProbabilityMath.softplus(-t), logC = log(mean) - logRoot
        let p0 = -exp(log(2.0) + log(mean) - ProbabilityMath.softplus(logRoot))
        if k == 0 { return event == .upper ? DiscreteMath.logComplement(p0) : p0 }
        guard k <= DiscreteMath.maxTerms else { throw ProbabilityError.didNotConverge("卜瓦松－逆高斯遞推") }
        var previous = p0, current = p0 + logC, total = event == .lower ? p0 : -Double.infinity
        for n in 1...DiscreteMath.maxTerms {
            if n & 4095 == 0 { try Task.checkCancellation() }
            if event == .lower || n > k { total = ProbabilityMath.logAdd(total, current) }
            if n == k && event != .upper { return event == .point ? current : total }
            let b = 2 * logC - log(Double(n)) - log(Double(n + 1))
            if n > k {
                // 後續 pⱼ₊₁ ≤ a pⱼ + b pⱼ₋₁，將不等式對 j ≥ n 加總。
                let q = ProbabilityMath.logAdd(logA, b)
                if q < 0 {
                    let bound = ProbabilityMath.logAdd(q + current, b + previous) - DiscreteMath.logComplement(q)
                    if bound < total - 38 { return total }
                }
            }
            let a = logA + log1p(-1.5 / Double(n + 1))
            (previous, current) = (current, ProbabilityMath.logAdd(a + current, b + previous))
        }
        throw ProbabilityError.didNotConverge("卜瓦松－逆高斯尾端級數")
    }

    /// Panjer 遞推 pₖ = λ/k Σⱼ j fⱼ pₖ₋ⱼ。用最大單次損失額乘上事件數來界定剩餘上尾。
    static func panjer(rate: Double, severity d: DiscreteMassTable, k: Int, event: CompoundEvent) throws -> Double {
        guard k <= DiscreteMath.maxTerms else { throw ProbabilityError.didNotConverge("複合卜瓦松遞推") }
        let logRate = log(rate), active = try logRate + d.tails(at: 0).logUpper
        let p0 = -exp(active)
        if k == 0 {
            if event == .upper { return active < -36 ? active : DiscreteMath.logComplement(p0) }
            return p0
        }
        let jumps = try d.support.filter { $0 > 0 }.map { j in
            (j, try logRate + log(Double(j)) + d.logProbability(of: j))
        }
        guard let largest = jumps.last?.0 else { return event == .lower ? 0 : -.infinity }
        var terms = [p0], total = event == .lower ? p0 : -Double.infinity
        let counts = CountDistribution.poisson(rate: exp(active))
        var work = 0
        for i in 1...DiscreteMath.maxTerms {
            if i & 4095 == 0 { try Task.checkCancellation() }
            var term = -Double.infinity
            for (j, logWeight) in jumps {
                if j > i { break }
                term = ProbabilityMath.logAdd(term, logWeight + terms[i - j])
                work += 1
            }
            if work > DiscreteMath.maxWork { throw ProbabilityError.didNotConverge("複合卜瓦松遞推") }
            term -= log(Double(i))
            terms.append(term)
            if event == .lower || i > k { total = ProbabilityMath.logAdd(total, term) }
            if i == k && event != .upper { return event == .point ? term : total }
            if i > k && i % largest == 0 && total.isFinite {
                let bound = try counts.tails(at: i / largest).logUpper
                if bound < total - 38 { return total }
            }
        }
        throw ProbabilityError.didNotConverge("複合卜瓦松尾端級數")
    }
}
