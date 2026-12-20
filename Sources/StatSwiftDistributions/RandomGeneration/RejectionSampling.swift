import Foundation

/// 接受值與這次抽樣的成本。attempts 包含最後一次成功的提議。
public struct RejectionDraw<Value> {
    public let value: Value
    public let attempts: Int
    public let densityEvaluations: Int
    public let acceptedBySqueeze: Bool
}

extension RejectionDraw: Sendable where Value: Sendable {}
extension RejectionDraw: Equatable where Value: Equatable {}

extension SimulationRNG {
    /// A.4。logEnvelope 為 log(Mg)，須在整個支撐集上涵蓋未正規化的目標。
    public mutating func acceptReject<Value>(
        maxAttempts: Int = 100_000,
        proposal: (inout SimulationRNG) throws -> Value,
        logEnvelope: (Value) throws -> Double,
        logTarget: (Value) throws -> Double
    ) throws -> RejectionDraw<Value> {
        try generalizedRejection(maxAttempts: maxAttempts, proposal: { _, rng in
            let x = try proposal(&rng)
            return (x, try logEnvelope(x))
        }, logTarget: logTarget)
    }

    /// A.5。先檢查便宜的下界，只有未能直接接受時才計算目標。
    public mutating func squeezedRejection<Value>(
        maxAttempts: Int = 100_000,
        proposal: (inout SimulationRNG) throws -> Value,
        logEnvelope: (Value) throws -> Double,
        logLowerBound: (Value) throws -> Double,
        logTarget: (Value) throws -> Double
    ) throws -> RejectionDraw<Value> {
        try drawWithEnvelope(maxAttempts: maxAttempts, proposal: { _, rng in
            let x = try proposal(&rng)
            return (x, try logEnvelope(x))
        }, lower: logLowerBound, target: logTarget)
    }

    /// A.16。從第 1 輪起，提議與上界可一起改變。傳回當輪的 x 及 log(gᵢ(x)/εᵢ)。
    public mutating func generalizedRejection<Value>(
        maxAttempts: Int = 100_000,
        proposal: (Int, inout SimulationRNG) throws -> (value: Value, logEnvelope: Double),
        logTarget: (Value) throws -> Double
    ) throws -> RejectionDraw<Value> {
        try drawWithEnvelope(
            maxAttempts: maxAttempts, proposal: proposal, lower: { _ in -.infinity }, target: logTarget
        )
    }

    private mutating func drawWithEnvelope<Value>(
        maxAttempts: Int,
        proposal: (Int, inout SimulationRNG) throws -> (value: Value, logEnvelope: Double),
        lower: (Value) throws -> Double,
        target: (Value) throws -> Double
    ) throws -> RejectionDraw<Value> {
        try RandomMath.checkAttempts(maxAttempts)
        for attempt in 1...maxAttempts {
            let (x, top) = try proposal(attempt, &self)
            if let y = x as? Double, !y.isFinite {
                throw SimulationError.nonFiniteProposal(index: attempt - 1)
            }
            if let y = x as? [Double], !y.allSatisfy(\.isFinite) {
                throw SimulationError.nonFiniteProposal(index: attempt - 1)
            }
            let bottom = try lower(x)
            guard top.isFinite, bottom <= top else { throw RandomGenerationError.invalidEnvelope }
            let logU = log(uniform())
            if logU <= bottom - top {
                return .init(value: x, attempts: attempt, densityEvaluations: attempt - 1, acceptedBySqueeze: true)
            }
            let value = try target(x)
            guard value.isFinite || value == -.infinity else { throw RandomGenerationError.invalidDensity }
            guard bottom <= value, value <= top else { throw RandomGenerationError.invalidEnvelope }
            if logU <= value - top {
                return .init(value: x, attempts: attempt, densityEvaluations: attempt, acceptedBySqueeze: false)
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }

    /// 習題 2.27。以 f₁ 為提議，抽取與 f₁ − ε f₂ 成正比的分布，logRatio 回傳 log(f₂/f₁)。
    public mutating func differenceMixture<Value>(
        weight: Double, maxAttempts: Int = 100_000,
        proposal: (inout SimulationRNG) throws -> Value,
        logRatio: (Value) throws -> Double
    ) throws -> RejectionDraw<Value> {
        guard (0..<1).contains(weight) else { throw SimulationError.invalidProbability }
        return try acceptReject(maxAttempts: maxAttempts, proposal: proposal, logEnvelope: { _ in 0 }) { x in
            if weight == 0 { return 0 }
            let removed = try log(weight) + logRatio(x)
            guard removed <= 0 else { throw RandomGenerationError.invalidEnvelope }
            return RandomMath.logComplement(removed)
        }
    }

    /// 習題 2.30(f)。已被舊上界拒絕的值，能否用同一提議下更小的常數重新接受。
    /// 若兩次的接受機率為 a、b，已知第一次失敗後，新增的接受機率為 (b−a)/(1−a)。
    public mutating func recycleRejected(
        logTarget: Double, oldLogEnvelope: Double, tighterLogEnvelope: Double
    ) throws -> Bool {
        guard oldLogEnvelope.isFinite, tighterLogEnvelope.isFinite,
              logTarget < oldLogEnvelope, logTarget <= tighterLogEnvelope,
              tighterLogEnvelope <= oldLogEnvelope else { throw RandomGenerationError.invalidEnvelope }
        if logTarget == -.infinity || oldLogEnvelope == tighterLogEnvelope { return false }
        let logProbability = logTarget - tighterLogEnvelope
            + RandomMath.logComplement(tighterLogEnvelope - oldLogEnvelope)
            - RandomMath.logComplement(logTarget - oldLogEnvelope)
        return log(uniform()) <= logProbability
    }

    /// A.13。保留小於 α 的均勻亂數，成功機率為 α。
    public mutating func uniformByRejection(
        upperBound: Double, maxAttempts: Int = 100_000
    ) throws -> RejectionDraw<Double> {
        guard upperBound > 0 && upperBound <= 1 else { throw SimulationError.invalidBounds }
        try RandomMath.checkAttempts(maxAttempts)
        for i in 1...maxAttempts {
            let u = uniform()
            if u < upperBound {
                return .init(value: u, attempts: i, densityEvaluations: 0, acceptedBySqueeze: false)
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }

    /// 習題 2.29。X｜θ 為單位變異數常態，先驗為標準柯西。以概似最大值作上界。
    public mutating func cauchyPriorNormalPosterior(
        observation: Double, maxAttempts: Int = 100_000
    ) throws -> RejectionDraw<Double> {
        guard observation.isFinite else { throw SimulationError.nonFiniteObservation(index: 0) }
        return try acceptReject(maxAttempts: maxAttempts, proposal: { try $0.cauchy() }, logEnvelope: { _ in 0 }) {
            let delta = $0 - observation
            return -0.5 * delta * delta
        }
    }
}
