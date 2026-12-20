import Foundation

/// 條件於 J ~ Poisson(shift²/2) 後，X²/(2 scale²) 為形狀 df/2 + J 的伽瑪。
struct PositiveNoncentralChi: PositiveKernel {
    let df, shift, scale: Double
    private var rate: Double { (0.5 * shift) * shift }
    private var central: PositivePower { PositivePower(df / 2, power: 2, scale: scale, offset: -PositiveMath.logTwo) }

    private func weight(_ j: Double) -> Double {
        j == 0 ? -rate : ProbabilityMath.gammaFront(j, z: rate, logZ: log(rate)) - log(j)
    }

    /// 從密度項的眾數往兩端加總，避免從 j = 0 開始時的極小權重。
    private func series(center: Double, term: (Double) throws -> Double) throws -> Double {
        guard center.isFinite, center < 0x1p52 else { throw ProbabilityError.numerical("非中央 χ 混合項索引") }
        let start = floor(center)
        var total = try term(start)
        for side in [-1.0, 1.0] {
            var j = start, done = false
            for i in 0..<100_000 {
                if i & 1023 == 0 { try Task.checkCancellation() }
                j += side
                if j < 0 { done = true; break }
                let next = try term(j)
                if next < total - 44 { done = true; break }
                total = ProbabilityMath.logAdd(total, next)
            }
            if !done { throw ProbabilityError.didNotConverge("非中央 χ 混合級數") }
        }
        return total
    }

    private func mixture(_ x: Double, upper: Bool?) throws -> Double {
        let logY = 2 * ProbabilityMath.logRatio(x, scale) - PositiveMath.logTwo
        let y = exp(logY)
        if y == .infinity { return upper == false ? 0 : -.infinity }
        let v = exp(0.5 * (log(rate) + logY))
        let d = 0.5 * (df / 2 - 1), h = hypot(v, d)
        let mode = d > 0 ? v * (v / (h + d)) : h - d
        var blockStart = -1.0
        var block: [Double] = []
        let blockSize = mode >= 100_000 ? 512 : 64
        return try series(center: mode) { j in
            let shape = df / 2 + j
            // 大位移下分段重用不完全伽瑪遞迴。下尾從大形狀往回、上尾從小形狀往前，
            // 每一步都只加正值。每段重新求一次起點，控制捨入誤差。
            if let upper, mode > 256 {
                let start = floor(j / Double(blockSize)) * Double(blockSize)
                if start != blockStart {
                    blockStart = start
                    let first = df / 2 + start, last = blockSize - 1
                    block = [Double](repeating: 0, count: blockSize)
                    let origin = upper ? first : first + Double(last)
                    let t = try ProbabilityMath.gammaTails(origin, z: y, logZ: logY)
                    block[upper ? 0 : last] = upper ? t.logUpper : t.logLower
                    for k in 1...last {
                        let index = upper ? k : last - k
                        let a = first + Double(upper ? index - 1 : index)
                        let increment = ProbabilityMath.gammaFront(a, z: y, logZ: logY) - log(a)
                        block[index] = ProbabilityMath.logAdd(block[upper ? index - 1 : index + 1], increment)
                    }
                }
                return weight(j) + block[Int(j - start)]
            }
            if let upper {
                let t = try ProbabilityMath.gammaTails(shape, z: y, logZ: logY)
                return weight(j) + (upper ? t.logUpper : t.logLower)
            }
            return weight(j) + ProbabilityMath.gammaFront(shape, z: y, logZ: logY)
        }
    }

    func logPDF(_ x: Double) throws -> Double {
        if rate == 0 { return try central.logPDF(x) }
        guard rate.isFinite else { throw ProbabilityError.numerical("非中央 χ 位移平方") }
        if x == 0 { return try central.logPDF(0) - rate }
        return try mixture(x, upper: nil) + PositiveMath.logTwo - log(x)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        if rate == 0 { return try central.probabilities(x) }
        guard rate.isFinite else { throw ProbabilityError.numerical("非中央 χ 位移平方") }
        let upper = x / scale > hypot(sqrt(df), shift)
        let value = try mixture(x, upper: upper)
        if value < -PositiveMath.logTwo { return try .fromLog(value, upper: upper) }
        return try .fromLog(mixture(x, upper: !upper), upper: !upper)
    }

    func moments() throws -> DistributionMoments {
        if rate == 0 { return try central.moments() }
        let center = floor(rate)
        let ref = exp(0.5 * PositiveMath.logTwo + PositiveMath.gammaRatio(df / 2 + center, 0.5))
        var mass = CompensatedSum(), first = CompensatedSum(), second = CompensatedSum()
        _ = try series(center: center) { j in
            let logW = weight(j), w = exp(logW), shape = df / 2 + j
            let logM = 0.5 * PositiveMath.logTwo + PositiveMath.gammaRatio(shape, 0.5)
            let cv = PositiveMath.logExpm1Exp(PositiveMath.logGammaCurvature(shape, 0.5))
            // 全變異數公式，先移除中心項的條件平均數，避免大位移時相消。
            let offset = exp(logM) - ref
            mass.add(w)
            first.add(w * offset)
            second.add(w * (exp(2 * logM + cv) + offset * offset))
            return logW
        }
        let offset = first.value / mass.value
        let variance = second.value / mass.value - offset * offset
        return try .init((ref + offset) * scale, variance * scale * scale)
    }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        if df >= 1 {
            let z = rng.standardNormal() + shift
            let r = df == 1 ? 0 : try sqrt(rng.chiSquared(degreesOfFreedom: df - 1))
            return scale * hypot(z, r)
        }
        let square = try rng.noncentralChiSquared(degreesOfFreedom: df, noncentrality: shift * shift)
        return scale * sqrt(square)
    }
}
