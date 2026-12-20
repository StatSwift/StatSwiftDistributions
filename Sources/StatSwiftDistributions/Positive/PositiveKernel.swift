import Foundation

/// 只處理已檢查參數的正半軸分配。有限右端亦採支撐集內的單側密度。
protocol PositiveKernel {
    var right: Double { get }
    func logPDF(_ x: Double) throws -> Double
    func probabilities(_ x: Double) throws -> ProbabilityTails
    func inverse(_ target: PositiveTarget) throws -> Double
    func moments() throws -> DistributionMoments
    func draw(_ rng: inout SimulationRNG) throws -> Double
}

struct PositiveTarget {
    let logLower, logUpper: Double

    init(_ p: Double, upper: Bool) {
        logLower = upper ? log1p(-p) : log(p)
        logUpper = upper ? log(p) : log1p(-p)
    }

    func below(_ t: ProbabilityTails) -> Bool {
        logLower <= logUpper ? t.logLower < logLower : t.logUpper > logUpper
    }
}

extension PositiveKernel {
    var right: Double { .infinity }

    func checkedLogDensity(_ x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        guard x.isFinite, x >= 0, x <= right else { return -.infinity }
        let v = try logPDF(x)
        guard !v.isNaN, v != .infinity || x == 0 || x == right else {
            throw ProbabilityError.numerical("正值分配的對數密度")
        }
        return v
    }

    func checkedTails(_ x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= 0 { return .below }
        if x >= right { return .above }
        return try probabilities(x)
    }

    func checkedQuantile(_ p: Double, upper: Bool) throws -> Double {
        guard p >= 0 && p <= 1 else { throw ProbabilityError.invalidParameter("分位機率") }
        if p == 0 { return upper ? right : 0 }
        if p == 1 { return upper ? 0 : right }
        let x = try inverse(PositiveTarget(p, upper: upper))
        guard x > 0, x.isFinite, x <= right else { throw ProbabilityError.numerical("正值分位數") }
        return x
    }

    func checkedSample(_ rng: inout SimulationRNG) throws -> Double {
        let x = try draw(&rng)
        guard x > 0, x.isFinite, x <= right else { throw ProbabilityError.numerical("正值樣本") }
        return x
    }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        try inverse(PositiveTarget(rng.uniform(), upper: true))
    }

    func inverse(_ target: PositiveTarget) throws -> Double { try bisect(target) }

    /// 正數的位元順序與數值順序相同。先在對數尺度擴大範圍，再二分到相鄰的 Double。
    func bisect(_ target: PositiveTarget) throws -> Double {
        var lo = 0.0, hi = min(right, 1)
        let last = min(right, Double.greatestFiniteMagnitude)
        while try target.below(checkedTails(hi)) {
            if hi == last { throw ProbabilityError.numerical("正值分位數上界") }
            lo = hi
            hi = min(last, max(hi * hi, 2 * hi))
        }
        while hi.bitPattern - lo.bitPattern > 1 {
            let bits = lo.bitPattern + (hi.bitPattern - lo.bitPattern) / 2
            let mid = Double(bitPattern: bits)
            if try target.below(probabilities(mid)) { lo = mid } else { hi = mid }
        }
        if hi == .leastNonzeroMagnitude {
            let boundary = try checkedTails(hi)
            let upper = target.logUpper < target.logLower
            let gap = upper ? target.logUpper - boundary.logUpper : boundary.logLower - target.logLower
            if gap > 8 * min(target.logLower, target.logUpper).ulp {
                throw ProbabilityError.numerical("正值分位數下界")
            }
        }
        return hi
    }
}

enum PositiveMath {
    static let logTwo = log(2.0)

    /// s exp(t)。極接近 s 時直接加上增量，避免 exp(log(s)+t) 丟失相鄰的值。
    static func scaled(_ s: Double, _ t: Double) -> Double {
        if abs(t) < 0.5 { return s.addingProduct(s, expm1(t)) }
        if abs(t) < 700 { return s * exp(t) }
        return exp(log(s) + t)
    }

    static func nonnegative(_ values: Double...) throws {
        guard values.allSatisfy({ $0 >= 0 && $0.isFinite }) else {
            throw ProbabilityError.invalidParameter("需要有限非負參數")
        }
    }

    static func atZero(_ exponent: Double, finite: Double) -> Double {
        if exponent == 1 { return finite }
        return exponent < 1 ? .infinity : -.infinity
    }

    /// 以 log H 傳入累積危險率，H 過小時 log F ≈ log H。
    static func hazardTails(_ logH: Double) throws -> ProbabilityTails {
        if logH < -36 { return try .fromLog(logH) }
        return try .fromLog(-exp(logH), upper: true)
    }

    /// log(log(1 + exp(x)))。
    static func logSoftplus(_ x: Double) -> Double {
        x < -36 ? x : log(ProbabilityMath.softplus(x))
    }

    /// log(exp(exp(x)) − 1)，適用於反解分位數及小變異數。
    static func logExpm1Exp(_ x: Double) -> Double {
        if x < -36 { return x }
        let y = exp(x)
        return y > 36 ? y : log(expm1(y))
    }

    /// log(1 − exp(−exp(x)))，x 為大負值時不先轉回一般尺度。
    static func logOneMinusExpMinusExp(_ x: Double) -> Double {
        x < -36 ? x : RandomMath.logComplement(-exp(x))
    }

    static func fromLogMoments(_ first: Double, _ logVariance: Double) throws -> DistributionMoments {
        try .init(exp(first), exp(logVariance))
    }
}
