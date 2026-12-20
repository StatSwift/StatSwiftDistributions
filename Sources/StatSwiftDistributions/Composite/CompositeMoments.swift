import Foundation

/// 保留無界一側、只去掉有界部分時，動差存在的條件不變。
enum CompositeMomentOrder {
    case neither, meanOnly, both

    init(_ original: DistributionMoments) {
        self = original.mean == nil ? .neither : (original.variance == nil ? .meanOnly : .both)
    }

    static func retained(_ base: any ContinuousLaw, lower: Double, upper: Double) throws -> Self {
        if lower.isFinite && upper.isFinite { return .both }
        if let powers = tailPowers(base) { return .power(lower.isFinite ? powers.right : powers.left) }
        let boundedRemoval = try lower.isFinite ? base.quantile(0).isFinite : base.quantile(1).isFinite
        if boundedRemoval { return try .init(base.moments()) }
        // 被移除的一側也可能有厚尾。若只知原分配的總動差，不能由此斷定保留側的動差不存在。
        return .both
    }
}

/// 以中位數為中心，分別計算左右兩側位移的絕對一次與二次動差。
struct CompositeMomentPlan {
    let tolerance: Double
    let maximum: Int

    init(_ relativeTolerance: Double, _ maxEvaluations: Int) throws {
        guard relativeTolerance >= 16 * Double.ulpOfOne, relativeTolerance < 1, maxEvaluations > 0 else {
            throw ProbabilityError.invalidParameter("動差相對容許誤差或計算次數上限")
        }
        tolerance = relativeTolerance
        maximum = maxEvaluations
    }

    struct Pair {
        var first = 0.0
        var second = 0.0

        static func + (x: Self, y: Self) -> Self {
            .init(first: x.first + y.first, second: x.second + y.second)
        }

        func small(relativeTo total: Pair, tolerance: Double) -> Bool {
            first <= tolerance * total.first && second <= tolerance * total.second
        }

        func result(left: Pair, center: Double, order: CompositeMomentOrder) throws -> DistributionMoments {
            let shift = first - left.first
            let mean = center + shift
            if order == .meanOnly { return try .init(mean, nil) }
            let variance = (second + left.second).addingProduct(-shift, shift)
            return try .init(mean, variance)
        }
    }

    /// 無界時以連續三個遞減的倍距區間判斷尾端的數值收斂，並非理論餘項上界。
    private struct Series {
        var first = CompensatedSum(), second = CompensatedSum()
        var previous: Pair?
        var quiet = 0
        var total: Pair { .init(first: first.value, second: second.value) }

        mutating func add(_ panel: Pair, tolerance: Double) throws {
            first.add(panel.first)
            second.add(panel.second)
            guard first.value.isFinite, second.value.isFinite else { throw ProbabilityError.numerical("尾端動差") }
            if let previous, panel.small(relativeTo: previous, tolerance: 0.9),
               panel.small(relativeTo: total, tolerance: tolerance / 16) {
                quiet += 1
            } else { quiet = 0 }
            previous = panel
        }
    }

    func continuous(
        order: CompositeMomentOrder = .both,
        quantile: (Double) throws -> Double, tails: (Double) throws -> ProbabilityTails
    ) throws -> DistributionMoments {
        if order == .neither { return try .init(nil, nil) }
        let lower = try quantile(0), upper = try quantile(1)
        if lower == upper { return try .init(lower, 0) }
        let center = try quantile(0.5)
        let widths = try [center - quantile(0.25), quantile(0.75) - center]
        let scale = widths.filter { $0 > 0 && $0.isFinite }.min() ?? max(1, center.ulp)
        var remaining = maximum

        func side(right: Bool) throws -> Pair {
            let distance = right ? upper - center : center - lower
            if distance == 0 { return Pair() }
            var state = Series()
            var a = 0.0, b = min(scale, distance)
            while a < b {
                let panel = try integrate(
                    a, b, order: order, remaining: &remaining, previous: state.total
                ) { t in
                    let x = right ? center + t : center - t
                    guard x.isFinite else { throw ProbabilityError.numerical("動差積分位置") }
                    let p = try tails(x)
                    return right ? p.logUpper : p.logLower
                }
                try state.add(panel, tolerance: tolerance)
                if b == distance || (!distance.isFinite && state.quiet >= 3) { return state.total }
                a = b
                b = min(distance, b * 2)
                if !b.isFinite { throw ProbabilityError.didNotConverge("無界動差積分") }
            }
            throw ProbabilityError.numerical("動差積分界限")
        }
        let left = try side(right: false)
        return try side(right: true).result(left: left, center: center, order: order)
    }

    private struct Panel {
        let a: Double
        let b: Double
        let value: Pair
        let discrepancy: Pair
    }

    /// E[D] = ∫ P(D > t) dt，E[D²] = ∫ 2t P(D > t) dt，其中 D 是單側非負位移。
    private func integrate(
        _ a: Double, _ b: Double, order: CompositeMomentOrder, remaining: inout Int,
        previous: Pair, logTail: (Double) throws -> Double
    ) throws -> Pair {
        func panel(_ a: Double, _ b: Double) throws -> Panel {
            guard remaining >= 24 else { throw ProbabilityError.didNotConverge("動差積分") }
            remaining -= 24
            let width = b - a
            func estimate(_ rule: CompositeQuadrature.Rule) throws -> Pair {
                var sum = Pair()
                for (node, w) in rule {
                    let weight = log(width) + log(0.5 * w)
                    let l = a.addingProduct(width, 0.5 * (1 - node))
                    let r = b.addingProduct(-width, 0.5 * (1 - node))
                    for t in [l, r] {
                        let v = try logTail(t) + weight
                        sum.first += exp(v)
                        if order == .both { sum.second += exp(v + log(2.0) + log(t)) }
                    }
                }
                return sum
            }
            let coarse = try estimate(CompositeQuadrature.eight), fine = try estimate(CompositeQuadrature.sixteen)
            let error = Pair(first: abs(fine.first - coarse.first), second: abs(fine.second - coarse.second))
            return Panel(a: a, b: b, value: fine, discrepancy: error)
        }

        // 每次細分相對誤差最大的區段，使端點奇異性不會耗掉其他區段的精度。
        var panels = [try panel(a, b)]
        while true {
            var value = Pair(), discrepancy = Pair()
            for part in panels {
                value = value + part.value
                discrepancy = discrepancy + part.discrepancy
            }
            let scale = Pair(first: value.first + previous.first / 64, second: value.second + previous.second / 64)
            if discrepancy.small(relativeTo: scale, tolerance: tolerance) { return value }
            var worst = 0, largest = 0.0
            for (i, part) in panels.enumerated() {
                let error = part.discrepancy
                let score = max(scale.first > 0 ? error.first / scale.first : 0,
                                scale.second > 0 ? error.second / scale.second : 0)
                if score > largest { largest = score; worst = i }
            }
            let section = panels[worst]
            let mid = section.a + (section.b - section.a) / 2
            guard section.a < mid, mid < section.b else { throw ProbabilityError.didNotConverge("動差積分精度") }
            panels[worst] = try panel(section.a, mid)
            panels.append(try panel(mid, section.b))
        }
    }

    /// 整數位移 D 的二次動差為 Σ (2j+1) P(D > j)。有界時可利用最遠端點估計餘項上界。
    func integer(
        _ law: any IntegerLaw, order: CompositeMomentOrder = .both
    ) throws -> DistributionMoments {
        if order == .neither { return try .init(nil, nil) }
        let center = try law.quantile(0.5)
        var remaining = maximum
        func side(right: Bool) throws -> Pair {
            let end = try CompositeProbability.endpoint(law, high: right)
            var k = center, state = Series()
            var terms = 1, j = 0
            while end != k {
                var s = CompensatedSum(), q = CompensatedSum(), lastLogTail = 0.0
                for _ in 0..<terms {
                    if end == k { break }
                    guard remaining > 0 else { throw ProbabilityError.didNotConverge("整數動差尾和") }
                    guard right ? k < Int.max : k > Int.min else { throw ProbabilityError.numerical("整數動差範圍") }
                    remaining -= 1
                    let p = try law.tails(at: right ? k : k - 1)
                    let logTail = right ? p.logUpper : p.logLower
                    if logTail == -.infinity {
                        return state.total + Pair(first: s.value, second: q.value)
                    }
                    lastLogTail = logTail
                    s.add(exp(logTail))
                    if order == .both { q.add(exp(logTail + log(2 * Double(j) + 1))) }
                    k += right ? 1 : -1
                    j += 1
                }
                try state.add(Pair(first: s.value, second: q.value), tolerance: tolerance)
                if let end, end != k {
                    // 尾機率單調。至最遠端點的距離為 M，剩餘的 r 次動差至多為 Mʳ 乘末項尾機率。
                    let distance = UInt(bitPattern: max(end, center) &- min(end, center))
                    let logM = log(Double(distance))
                    let bound = Pair(first: exp(logM + lastLogTail),
                                     second: order == .both ? exp(2 * logM + lastLogTail) : 0)
                    if bound.small(relativeTo: state.total, tolerance: tolerance) { break }
                }
                if end == nil && state.quiet >= 3 { break }
                terms = terms > Int.max / 2 ? Int.max : 2 * terms
            }
            return state.total
        }
        let left = try side(right: false)
        return try side(right: true).result(left: left, center: Double(center), order: order)
    }
}
