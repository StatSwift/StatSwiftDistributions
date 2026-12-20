import Foundation

/// Ewens 抽樣公式。第 i 個座標（從 0 起算）是大小恰為 i+1 的群數。
public struct EwensDistribution: IntegerVectorLaw {
    public let sampleSize: Int
    public let theta: Double
    private let logFactors: [Double]

    public init(sampleSize n: Int, theta: Double) throws {
        guard (1...1_000_000).contains(n) else { throw ProbabilityError.invalidParameter("Ewens 樣本數") }
        try ProbabilityMath.positive(theta)
        sampleSize = n
        self.theta = theta
        var sum = CompensatedSum(), factors = [0.0]
        for i in 0..<n {
            sum.add(ProbabilityMath.logRatio(Double(n - i),theta + Double(n - i - 1)))
            factors.append(sum.value)
        }
        logFactors = factors
    }

    public var mean: [Double] {
        (1...sampleSize).map { exp(log(theta) - log(Double($0)) + logFactors[$0]) }
    }

    /// 這裡傳入兩個群大小，各為 1 到 sampleSize 的整數。
    public func covariance(betweenSizes i: Int, and j: Int) throws -> Double {
        guard (1...sampleSize).contains(i), (1...sampleSize).contains(j) else {
            throw ProbabilityError.invalidObservation("群大小")
        }
        let a = log(theta) - log(Double(i)), b = log(theta) - log(Double(j))
        let joint = i + j > sampleSize ? 0 : exp(a + b + logFactors[i+j])
        let x = exp(a + logFactors[i]), y = exp(b + logFactors[j])
        let c = joint.addingProduct(-x,y) + (i == j ? x : 0)
        return i == j ? max(0,c) : c
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: sampleSize)
        var left = sampleSize, sum = CompensatedSum(logFactors[sampleSize])
        for i in counts.indices where counts[i] != 0 {
            let size = i + 1, k = counts[i]
            guard k > 0, k <= left / size else { return -.infinity }
            left -= k * size
            sum.add(Double(k) * (log(theta) - log(Double(size))))
            sum.add(-DistributionFunctions.logGammaPositive(Double(k + 1)))
        }
        if left != 0 { return -.infinity }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        // 新成員另開一群，或均勻挑一位舊成員並加入他的群。
        var labels = [0], sizes = [1]
        for i in 1..<sampleSize {
            if rng.uniform() < theta / (theta + Double(i)) {
                labels.append(sizes.count)
                sizes.append(1)
            } else {
                let label = labels[try rng.integer(lessThan: i)]
                labels.append(label)
                sizes[label] += 1
            }
        }
        var counts = [Int](repeating: 0, count: sampleSize)
        for size in sizes { counts[size-1] += 1 }
        return counts
    }
}
