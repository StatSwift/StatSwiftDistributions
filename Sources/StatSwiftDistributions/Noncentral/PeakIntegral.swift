import Foundation

/// 以對數傳入的平滑正值函數在全實數上的積分，用於峰值位置沒有簡單公式的混合積分。
///
/// 兩端快速衰減的解析函數適合梯形法。步幅減半時，相對誤差約成為原本的平方，
/// 所以前後兩次的差是較細一次誤差的保守估計。
enum PeakIntegral {
    struct Peak {
        let position, height, width: Double
    }

    /// 步幅成功時加倍、失敗時減半。結束時兩側各走一步的下降量均不到 1/2。
    /// symmetric 表示函數對零點對稱，只在正半軸搜尋。
    static func climb(
        from start: Double, step: Double, symmetric: Bool = false, _ f: (Double) throws -> Double
    ) throws -> Peak {
        var x = start, height = try f(start), h = step
        for _ in 0..<512 {
            let right = try f(x + h)
            if right > height {
                (x, height) = (x + h, right)
                h *= 2
                continue
            }
            let left = try f(symmetric ? abs(x - h) : x - h)
            if left > height {
                (x, height) = (symmetric ? abs(x - h) : x - h, left)
                h *= 2
                continue
            }
            if height - min(left, right) < 0.5 { return Peak(position: x, height: height, width: 2 * h) }
            h /= 2
            guard x + h != x else { break }
        }
        throw ProbabilityError.didNotConverge("積分峰值")
    }

    /// centers 是其他可能的局部峰值，resolution 是函數中最窄的轉折寬度。
    static func logIntegral(
        start: Double, step: Double, centers: [Double] = [], resolution: Double = .infinity,
        symmetric: Bool = false, _ f: (Double) throws -> Double
    ) throws -> Double {
        var origin = start, best = try f(start)
        for c in centers {
            let v = try f(c)
            if v > best { (origin, best) = (c, v) }
        }
        let peak = try climb(from: origin, step: step, symmetric: symmetric, f)
        guard peak.height.isFinite else { throw ProbabilityError.numerical("積分峰值") }

        // 對稱時節點對齊零點，零點本身只計一半。其餘情形由峰值往兩側展開。
        let anchor = symmetric ? 0 : peak.position
        let last = max(peak.position, centers.max() ?? peak.position) - anchor
        let first = anchor - min(peak.position, centers.min() ?? peak.position)
        var h = min(peak.width, resolution) / 2
        var evaluations = 0
        // 峰值的對數很大時，指數的捨入誤差決定能達到的解析度。
        let accuracy = max(1e-11, 64 * peak.height.ulp)

        /// 加總 anchor ± (offset + k·stride)，直到通過所有峰值且尾端可忽略。
        func side(_ sign: Double, offset: Double, stride: Double, beyond: Double) throws -> Double {
            var sum = CompensatedSum(), k = 0.0, small = 0
            while true {
                let t = offset + k * stride
                let v = exp(try f(anchor + sign * t) - peak.height)
                sum.add(v)
                // 對數函數為凹時，尾端總和小於 v × t／剩餘的對數落差。
                small = v * (1 + t / stride) < 1e-18 ? small + 1 : 0
                if small >= 2 && t > beyond { return sum.value }
                k += 1
                evaluations += 1
                if evaluations & 1023 == 0 { try Task.checkCancellation() }
                guard evaluations < 1_000_000 else { throw ProbabilityError.didNotConverge("梯形積分") }
            }
        }
        func pass(offset: Double, stride: Double) throws -> Double {
            let right = try side(1, offset: offset, stride: stride, beyond: last)
            return symmetric ? 2 * right : try right + side(-1, offset: offset, stride: stride, beyond: first)
        }
        var sum = exp(try f(anchor) - peak.height) + (try pass(offset: h, stride: h))
        for _ in 0..<20 {
            let middle = try pass(offset: h / 2, stride: h)
            let change = abs(middle - sum) / (middle + sum)
            sum += middle
            h /= 2
            if change < accuracy { return peak.height + log(h) + log(sum) }
        }
        throw ProbabilityError.didNotConverge("梯形積分")
    }
}
