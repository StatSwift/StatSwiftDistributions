import Foundation

/// 亂數方法的額外前提。既有的機率、速率、樣本數與範圍錯誤沿用 SimulationError。
public enum RandomGenerationError: Error, Equatable, Sendable {
    case invalidShape
    case invalidScale
    case invalidLocation
    case invalidDegreesOfFreedom
    case invalidNoncentrality
    case invalidWeights
    case invalidPopulation
    case invalidDimension
    case invalidMatrix
    case invalidCDF
    case unbracketedProbability
    case invalidAttemptLimit
    case attemptLimitExceeded(Int)
    case invalidDensity
    case invalidEnvelope
    case nonintegrableEnvelope
    case nonconcaveLogDensity
    case invalidSupportPoints
    case unsupportedMagnitude
    case invalidSeed
    case indexExhausted
}

enum RandomMath {
    static func checkAttempts(_ limit: Int) throws {
        guard limit > 0 else { throw RandomGenerationError.invalidAttemptLimit }
    }

    static func checkShape(_ shape: Double) throws {
        guard shape.isFinite && shape > 0 else { throw RandomGenerationError.invalidShape }
    }

    static func checkRate(_ rate: Double) throws {
        guard rate.isFinite && rate > 0 else { throw SimulationError.invalidRate }
    }

    static func checkLocationScale(_ location: Double, _ scale: Double) throws {
        guard location.isFinite else { throw RandomGenerationError.invalidLocation }
        guard scale.isFinite && scale > 0 else { throw RandomGenerationError.invalidScale }
    }

    static func checkDegrees(_ degrees: Double) throws {
        guard degrees.isFinite && degrees > 0 else { throw RandomGenerationError.invalidDegreesOfFreedom }
    }

    static func finite(_ x: Double) throws -> Double {
        guard x.isFinite else { throw SimulationError.numericalOverflow }
        return x
    }

    static func positive(_ x: Double) throws -> Double {
        guard x.isFinite && x > 0 else { throw SimulationError.numericalOverflow }
        return x
    }

    /// log(1 − exp(x))，假定 x ≤ 0。靠近零時用 expm1 保留尾數。
    static func logComplement(_ x: Double) -> Double {
        x < -0.6931471805599453 ? log1p(-exp(x)) : log(-expm1(x))
    }

    static func logSum(_ x: Double, _ y: Double) -> Double {
        if x == -.infinity { return y }
        if y == -.infinity { return x }
        return max(x, y) + log1p(exp(-abs(x - y)))
    }

    /// x − log(1 + x)。接近零時避免一階項相消。
    static func logResidual(_ x: Double) -> Double {
        if abs(x) > 0.001 { return x - log1p(x) }
        return x * x * (0.5 - x * (1.0 / 3 - x * (0.25 - x * (0.2 - x / 6))))
    }

    static func logistic(_ x: Double) -> Double {
        let z = exp(-abs(x))
        return x >= 0 ? 1 / (1 + z) : z / (1 + z)
    }

    static func interpolate(_ a: Double, _ b: Double, _ u: Double) -> Double {
        let width = b - a
        let x = width.isFinite ? a.addingProduct(width, u) : (1 - u) * a + u * b
        return min(b.nextDown, max(a.nextUp, x))
    }
}
