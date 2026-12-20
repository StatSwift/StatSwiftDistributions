import Foundation
import Testing

/// 固定種子，比對獨立求得的分布函數值，避免只檢查前兩個動差。
@discardableResult
func checkSample(
    count: Int = 20_000, threshold: Double, probability: Double,
    mean target: Double? = nil, variance scale: Double? = nil,
    varianceTolerance: Double = 0.08, sourceLocation: SourceLocation = #_sourceLocation,
    draw: () throws -> Double
) rethrows -> (mean: Double, variance: Double) {
    var mean = 0.0, sum = 0.0, hits = 0
    for i in 1...count {
        let x = try draw()
        if x <= threshold { hits += 1 }
        let delta = x - mean
        mean += delta / Double(i)
        sum += delta * (x - mean)
    }
    let n = Double(count)
    let variance = sum / (n - 1)
    let tolerance = 5.5 * sqrt(probability * (1 - probability) / n) + 1 / n
    #expect(abs(Double(hits) / n - probability) < tolerance, sourceLocation: sourceLocation)
    if let target, let scale {
        #expect(abs(mean - target) < 5.5 * sqrt(scale / n), sourceLocation: sourceLocation)
        #expect(abs(variance - scale) < varianceTolerance * scale, sourceLocation: sourceLocation)
    }
    return (mean, variance)
}
