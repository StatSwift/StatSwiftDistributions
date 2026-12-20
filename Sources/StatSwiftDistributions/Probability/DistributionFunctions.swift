import Foundation
#if canImport(Darwin)
import Darwin
#else
import Glibc
#endif

/// 分配與統計模型共用的正規化函數。正引數範圍外回傳 NaN。
public enum DistributionFunctions {
    /// 計算正數的 log Γ，避免多條鏈共用 signgam。
    public static func logGammaPositive(_ x: Double) -> Double {
        guard x > 0 else { return .nan }
        var sign: Int32 = 0
        return lgamma_r(x, &sign)
    }

    /// 回傳 −log B(a,b)，兩個引數皆須為正。
    public static func logBetaNormalizer(_ a: Double, _ b: Double) -> Double {
        guard a > 0, b > 0 else { return .nan }
        let x = min(a, b), y = max(a, b)
        if x == 1 { return log(y) }
        if y < 10 { return logGammaPositive(x + y) - logGammaPositive(x) - logGammaPositive(y) }
        // 先展開 log Γ(y+x) − log Γ(y)，讓 x 比 y 小時仍保留差值。
        // Stirling 餘項係數見 https://dlmf.nist.gov/5.11.E1
        let correction = ProbabilityMath.correction
        let s = log1p(x / y)
        let adjustment = correction(y + x) - correction(y)
        if x < 10 {
            return x * (log(y) - 1) + (y - 0.5) * s + x * s + adjustment - logGammaPositive(x)
        }
        return x * log(y / x) + (y - 0.5) * s + x * s + 0.5 * log(x / (2 * Double.pi))
            + adjustment - correction(x)
    }
}
