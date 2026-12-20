import Foundation

enum DiscreteSeries {
    private static let euler = 0.5772156649015329

    /// Euler–Maclaurin 修正項 B₂ᵢ/(2i)!。
    private static let coefficients = [
        1.0 / 12, -1.0 / 720, 1.0 / 30240, -1.0 / 1209600,
        2.08767569878681e-8, -5.284190138687493e-10, 1.338253653068468e-11,
        -3.389680296322583e-13, 8.586062056277845e-15, -2.174868698558062e-16
    ]

    /// Σ iʲ (1+i/a)⁻ˢ，i ≥ 0，j = 0、1、2。直接求中心偏移後的和，避免相近的 ζ 值相減。
    /// Hurwitz ζ 的 Euler–Maclaurin 展開參閱 https://dlmf.nist.gov/25.11.iii 。
    static func powerSums(_ s: Double, _ a: Double, order: Int = 0)
        -> (z: Double, first: Double, second: Double, logAdjustment: Double?) {
        var z = CompensatedSum(), first = CompensatedSum(), second = CompensatedSum()
        var x = 0.0
        while a + x < 32 || s > (a + x) / 2 {
            let term = exp(-s * log1p(x / a))
            z.add(term)
            if order >= 1 { first.add(term * x) }
            if order >= 2 { second.add(term * x * x) }
            x += 1
            // 若至此仍不宜展開，s > (a+255)/2，則前 256 項之外的二階餘項已小於 10⁻⁴⁶。
            if x >= 256 { return (z.value, first.value, second.value, nil) }
        }
        let u = a + x
        var correction = 0.5, correction1 = 0.0, correction2 = 0.0
        var d = 1.0, previous = 0.0
        for n in 1...19 {
            let next = d * ((s + Double(n - 1)) / u)
            if n % 2 == 1 {
                let c = coefficients[n / 2]
                correction += c * next
                correction1 -= c * Double(n) * d
                correction2 += c * Double(n * (n - 1)) * previous
            }
            previous = d
            d = next
        }
        let logRatio = log1p(x / a), w = exp(-s * logRatio)
        let integral = u / (s - 1), tail = w * (integral + correction)
        let adjust: Double?
        if x == 0 || s < 1.125 {
            // 將 a/(s−1) 提出；s 極接近 1 時存活機率不會捨入成 1。
            let delta = (z.value + w * correction) * ((s - 1) / a) + expm1((1 - s) * logRatio)
            adjust = log1p(delta)
        } else {
            adjust = nil
        }
        z.add(tail)
        if order >= 1 {
            let i1 = integral * (u / (s - 2))
            let tail1 = w * (i1 + correction1)
            first.add(x * tail + tail1)
            if order >= 2 {
                let i2 = 2 * i1 * (u / (s - 3))
                second.add(x * x * tail + 2 * x * tail1 + w * (i2 + correction2))
            }
        }
        return (z.value, first.value, second.value, adjust)
    }

    static func zetaTails(_ k: Int, _ s: Double, _ a: Double) throws -> ProbabilityTails {
        let base = powerSums(s, a), tail = powerSums(s, a + Double(k))
        let ratio = log1p(Double(k) / a)
        let upper: Double
        if let left = base.logAdjustment, let right = tail.logAdjustment {
            upper = (1 - s) * ratio + (right - left)
        } else {
            upper = -s * ratio + (log(tail.z) - log(base.z))
        }
        return try .fromLog(upper, upper: true)
    }

    /// eˣ E₁(x)。小 x 用冪級數，大 x 用 Γ(0,x) 的連分數。
    /// https://dlmf.nist.gov/6.6.E2 、https://dlmf.nist.gov/8.9.E2
    private static func scaledExponentialIntegral(_ x: Double) throws -> Double {
        if x <= 1 {
            var total = CompensatedSum(-euler - log(x)), term = 1.0
            for n in 1...30 {
                term *= -x / Double(n)
                total.add(-term / Double(n))
            }
            return exp(x) * total.value
        }
        var b = 1 + x, c = 1e290, d = 1 / b, result = d
        for i in 1...512 {
            let a = -Double(i * i)
            b += 2
            d = 1 / (b + a * d)
            c = b + a / c
            let step = c * d
            result *= step
            if abs(step - 1) <= 4 * Double.ulpOfOne { return result }
        }
        throw ProbabilityError.didNotConverge("指數積分連分數")
    }

    /// 對數級數存活機率。令 a = −log p，從 m 起的積分為 E₁(am)。
    /// 全程提出 p^(k+1)，避免在極小上尾提前下溢。
    static func logSeriesUpper(_ k: Int, _ p: Double) throws -> Double {
        let start = Double(k + 1), a = -log(p)
        var total = CompensatedSum()
        if a >= 0.5 {
            var weight = 1.0
            for i in 0..<96 {
                total.add(weight / (start + Double(i)))
                weight *= p
            }
        } else {
            let m = max(32, k + 1)
            for i in (k + 1)..<m { total.add(exp(-a * Double(i - k - 1)) / Double(i)) }
            let x = Double(m)
            var sum = try scaledExponentialIntegral(a * x) + 0.5 / x
            // (-1)ⁿ eᵃˣ (e⁻ᵃˣ/x)⁽ⁿ⁾ = (aⁿ+nDₙ₋₁)/x。
            var derivative = 1 / x, power = 1.0
            for n in 1...19 {
                power *= a
                derivative = (power + Double(n) * derivative) / x
                if n % 2 == 1 { sum += coefficients[n / 2] * derivative }
            }
            total.add(exp(-a * (x - start)) * sum)
        }
        return -a * start + log(total.value) - log(-log1p(-p))
    }

    /// Yule–Simon 與 Sibuya 的尾機率為 ∏(1+d/i) 或其倒數。
    /// 形狀接近零時改用廣義調和數，避免兩個 log Γ 抵消。
    static func logProduct(_ k: Int, delta: Double) -> Double {
        if k == 0 { return 0 }
        if k < 32 { return compensatedSum((1...k).lazy.map { log1p(delta / Double($0)) }) }
        let x = Double(k)
        if abs(delta) > 1e-5 { return DistributionFunctions.logBetaNormalizer(x, 1 + delta) - log(x) }
        let u = 1 / x, v = u * u
        let h1 = log(x) + euler + u / 2 - v * (1.0 / 12 - v * (1.0 / 120 - v * (1.0 / 252 - v / 240)))
        let h2 = Double.pi * .pi / 6 - u + v / 2 - u * v * (1.0 / 6 - v / 30)
        let h3 = 1.2020569031595942 - v / 2 + u * v / 2 - v * v / 4
        return delta * (h1 - delta * (h2 / 2 - delta * h3 / 3))
    }
}
