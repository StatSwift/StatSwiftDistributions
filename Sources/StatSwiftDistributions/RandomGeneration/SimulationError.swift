/// 亂數與模擬研究共用的輸入及數值錯誤，供舊有 MonteCarloError 保持來源相容。
public enum SimulationError: Error, Equatable, Sendable {
    case invalidUpperBound
    case invalidProbability
    case invalidTrialCount
    case invalidNormalParameters
    case invalidRate
    case emptyConditions
    case duplicateConditionID(UInt64)
    case invalidTruth(conditionID: UInt64)
    case invalidReplicationCount
    case invalidWorkerCount
    case invalidPrecisionGoal
    case invalidSampleCount
    case invalidBounds
    case nonFiniteIntegrand(index: Int)
    case nonFiniteProposal(index: Int)
    case invalidLogWeight(index: Int)
    case zeroTotalWeight
    case emptySample
    case nonFiniteObservation(index: Int)
    case invalidResampleCount
    case invalidConfidenceLevel
    case nonFiniteStatistic(resample: Int?)
    case statisticFailed(resample: Int?, reason: String)
    case numericalOverflow
}
