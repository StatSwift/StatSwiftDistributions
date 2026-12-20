import Foundation

/// 逐筆指定設限事件。區間採 (a, b]，與下尾含等號、上尾不含等號的定義一致。
public enum CensoredObservation<Value: Sendable>: Sendable {
    case exact(Value)
    case left(through: Value)
    case right(after: Value)
    case interval(after: Value, through: Value)

    fileprivate func logValue(
        exact: (Value) throws -> Double,
        tails: (Value) throws -> ProbabilityTails,
        interval: (Value, Value) throws -> Double
    ) throws -> Double {
        switch self {
        case .exact(let x): return try exact(x)
        case .left(let x): return try tails(x).logLower
        case .right(let x): return try tails(x).logUpper
        case .interval(let a, let b): return try interval(a, b)
        }
    }
}

extension ContinuousLaw {
    public func logProbability(after lower: Double, through upper: Double) throws -> Double {
        try TruncatedContinuous.interval(self, after: lower, through: upper)
    }

    public func probability(after lower: Double, through upper: Double) throws -> Double {
        exp(try logProbability(after: lower, through: upper))
    }

    /// 設限機制不含待估參數時，獨立觀測的對數概似。
    public func logLikelihood(censored observations: some Sequence<CensoredObservation<Double>>) throws -> Double {
        try ProbabilityMath.likelihood(observations) { event in
            try event.logValue(exact: logDensity(at:), tails: tails(at:), interval: logProbability(after:through:))
        }
    }
}

extension IntegerLaw {
    public func logProbability(after lower: Int, through upper: Int) throws -> Double {
        try TruncatedInteger.interval(self, after: lower, through: upper)
    }

    public func probability(after lower: Int, through upper: Int) throws -> Double {
        exp(try logProbability(after: lower, through: upper))
    }

    public func logLikelihood(censored observations: some Sequence<CensoredObservation<Int>>) throws -> Double {
        try ProbabilityMath.likelihood(observations) { event in
            try event.logValue(exact: logProbability(of:), tails: tails(at:), interval: logProbability(after:through:))
        }
    }
}

extension MixedLaw {
    public func probability(after lower: Double, through upper: Double) throws -> Double {
        exp(try logProbability(after: lower, through: upper))
    }

    public func logLikelihood(censored observations: some Sequence<CensoredObservation<Double>>) throws -> Double {
        try ProbabilityMath.likelihood(observations) { event in
            try event.logValue(exact: exactLogValue, tails: tails(at:), interval: logProbability(after:through:))
        }
    }
}
