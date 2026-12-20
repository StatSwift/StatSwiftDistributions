import Foundation

enum CompositeProbability {
    static func check(_ x: Double) throws {
        if x.isNaN { throw ProbabilityError.invalidObservation("NaN") }
    }

    static func parameter(_ p: Double) throws {
        guard (0...1).contains(p) else { throw ProbabilityError.invalidParameter("機率") }
    }

    static func finite(_ x: Double) throws -> Double {
        guard x.isFinite else { throw ProbabilityError.numerical("變換結果") }
        return x
    }

    static func tails(_ lower: Double, _ upper: Double) throws -> ProbabilityTails {
        guard !lower.isNaN, !upper.isNaN, max(lower, upper) > -.infinity else {
            throw ProbabilityError.numerical("組合分配的雙尾機率")
        }
        return try .fromLog(min(lower, upper), upper: upper < lower)
    }

    /// 回傳 log P(a < X ≤ b)。兩種相減公式中選擇相對間距較大的一組。
    /// 當兩個機率過近時改用區間內的密度或質量。
    static func interval(
        _ a: ProbabilityTails, _ b: ProbabilityTails, narrow: () throws -> Double
    ) throws -> Double {
        if a.logLower == -.infinity { return b.logLower }
        if b.logUpper == -.infinity { return a.logUpper }
        let (larger, smaller) = b.logLower <= a.logUpper
            ? (b.logLower, a.logLower) : (a.logUpper, b.logUpper)
        let delta = smaller - larger
        if delta > -min(0.1, 1e-6 * max(1, abs(larger))) { return try narrow() }
        let factor = delta < -log(2.0) ? log1p(-exp(delta)) : log(-expm1(delta))
        return larger + factor
    }

    static func logSum(_ x: Double, _ y: Double) -> Double {
        if x == .infinity || y == .infinity { return .infinity }
        return ProbabilityMath.logAdd(x, y)
    }

    /// 整數無窮分位數無法用 Int 表示，內部以 nil 標示。
    static func endpoint(_ d: any IntegerLaw, high: Bool) throws -> Int? {
        do { return try d.quantile(high ? 1 : 0) }
        catch ProbabilityError.numerical { return nil }
    }
}

/// 比較較小側的對數機率，兩個方向均採下尾廣義反函數的跳躍點慣例。
struct CompositeTarget {
    private let upper: Bool
    private let logTarget: Double
    private let p: Double
    let highEndpoint: Bool?

    init(_ p: Double, upperTail: Bool) throws {
        try CompositeProbability.parameter(p)
        self.p = p
        upper = p > 0.5 ? !upperTail : upperTail
        logTarget = p > 0.5 ? log1p(-p) : log(p)
        highEndpoint = p == 0 || p == 1 ? (p == 0 ? upperTail : !upperTail) : nil
    }

    func below(_ t: ProbabilityTails) -> Bool {
        if p > 0.5, abs((upper ? t.logUpper : t.logLower) - logTarget) <= 4 * logTarget.ulp,
           (upper ? t.lower : t.upper) == p { return false }
        return upper ? t.logUpper > logTarget : t.logLower < logTarget
    }

    /// 先以倍增步幅找出有限邊界，再以浮點數序位二分。
    /// 使用序位可在 64 步內抵達相鄰浮點數，亦可處理跨零的跳躍。
    func real(
        lower: Double, upper: Double, tails: (Double) throws -> ProbabilityTails
    ) throws -> Double {
        guard lower <= upper else { throw ProbabilityError.numerical("實數支撐集") }
        if let high = highEndpoint { return high ? upper : lower }
        if lower == upper { return try CompositeProbability.finite(lower) }
        let limit = Double.greatestFiniteMagnitude
        var l = lower, r = upper
        if !l.isFinite {
            l = min(-1, r)
            while try !below(tails(l)) {
                if l == -limit { throw ProbabilityError.numerical("實數分位數下界") }
                r = l
                l = max(-limit, 2 * l)
            }
        } else if try !below(tails(l)) {
            return l
        }
        if !r.isFinite {
            r = max(1, l)
            while try below(tails(r)) {
                if r == limit { throw ProbabilityError.numerical("實數分位數上界") }
                l = r
                r = min(limit, 2 * r)
            }
        }
        let sign: UInt64 = 1 << 63
        func key(_ x: Double) -> UInt64 {
            x.sign == .minus ? ~x.bitPattern : x.bitPattern ^ sign
        }
        func value(_ key: UInt64) -> Double {
            Double(bitPattern: key < sign ? ~key : key ^ sign)
        }
        var a = key(l), b = key(r)
        while b > a + 1 {
            let mid = a + (b - a) / 2
            if try below(tails(value(mid))) { a = mid } else { b = mid }
        }
        return value(b) == 0 ? 0 : value(b)
    }

    func integer(
        endpoint: (Bool) throws -> Int, tails: (Int) throws -> ProbabilityTails
    ) throws -> Int {
        if let high = highEndpoint { return try endpoint(high) }
        return try Self.firstInteger { try below(tails($0)) }
    }

    /// 允許負整數與無界支撐集，避免直接計算相距過遠的兩個 Int 之差。
    static func firstInteger(below: (Int) throws -> Bool) throws -> Int {
        var l = 0, r = 0
        if try below(0) {
            r = 1
            while try below(r) {
                if r == Int.max { throw ProbabilityError.numerical("整數分位數上界") }
                l = r
                r = r > Int.max / 2 ? Int.max : 2 * r
            }
        } else {
            l = -1
            while try !below(l) {
                if l == Int.min { return l }
                r = l
                l *= 2
            }
        }
        while l + 1 < r {
            let mid = l + Int(UInt(bitPattern: r &- l) / 2)
            if try below(mid) { l = mid } else { r = mid }
        }
        return r
    }
}
