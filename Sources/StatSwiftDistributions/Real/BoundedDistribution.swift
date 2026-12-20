import Foundation

/// 有限支撐集上的分配。密度包含區間內側的端點極限。
public enum BoundedDistribution: ContinuousLaw, Sendable, Equatable {
    case arcsine(lower: Double = 0, upper: Double = 1)
    case kumaraswamy(alpha: Double, beta: Double, lower: Double = 0, upper: Double = 1)
    case triangular(lower: Double, mode: Double, upper: Double)
    case trapezoidal(lower: Double, plateauStart: Double, plateauEnd: Double, upper: Double)
    case pert(lower: Double, mode: Double, upper: Double, weight: Double = 4)
    case wignerSemicircle(center: Double = 0, radius: Double = 1)
    case powerFunction(shape: Double, lower: Double = 0, upper: Double = 1)
    /// 形狀小於 1 時，兩側接合點 mode 會是谷底。
    case twoSidedPower(lower: Double, mode: Double, upper: Double, shape: Double)
    case logitNormal(logitMean: Double = 0, logitSD: Double = 1, lower: Double = 0, upper: Double = 1)
    case raisedCosine(center: Double = 0, halfWidth: Double = .pi)
    case sine(lower: Double = 0, upper: Double = .pi)
    case uQuadratic(lower: Double = 0, upper: Double = 1)
    case logUniform(lower: Double, upper: Double)
    /// count 個獨立 U(0,1) 的和。遞迴計算支援 1 至 512 項。
    case irwinHall(count: Int)
    case argus(shape: Double, lower: Double = 0, upper: Double = 1)

    /// Johnson SB 與區間上的 logit 常態是同一族。Z = γ + δ logit((X − l)/(r − l))。
    public static func johnsonSB(gamma: Double, delta: Double, lower: Double = 0, upper: Double = 1) -> Self {
        .logitNormal(logitMean: -gamma / delta,logitSD: 1 / delta,lower: lower,upper: upper)
    }

    func interval() throws -> LawInterval {
        let l: Double, r: Double
        switch self {
        case .arcsine(let a,let b), .sine(let a,let b), .uQuadratic(let a,let b):
            (l,r) = (a,b)
        case .kumaraswamy(let alpha,let beta,let a,let b):
            try ProbabilityMath.positive(alpha,beta)
            (l,r) = (a,b)
        case .triangular(let a,let m,let b), .twoSidedPower(let a,let m,let b,_), .pert(let a,let m,let b,_):
            guard a <= m, m <= b else { throw ProbabilityError.invalidParameter("接合點") }
            if case .twoSidedPower(_,_,_,let n) = self { try ProbabilityMath.positive(n) }
            if case .pert(_,_,_,let w) = self, !w.isFinite || w < 0 { throw ProbabilityError.invalidParameter("PERT 權重") }
            (l,r) = (a,b)
        case .trapezoidal(let a,let c,let d,let b):
            guard a <= c, c <= d, d <= b else { throw ProbabilityError.invalidParameter("梯形平臺") }
            (l,r) = (a,b)
        case .wignerSemicircle(let m,let s), .raisedCosine(let m,let s): (l,r) = (m - s,m + s)
        case .powerFunction(let n,let a,let b), .argus(let n,let a,let b):
            try ProbabilityMath.positive(n)
            (l,r) = (a,b)
        case .logitNormal(let m,let s,let a,let b):
            guard m.isFinite else { throw ProbabilityError.invalidParameter("對數勝算平均數") }
            try ProbabilityMath.positive(s)
            (l,r) = (a,b)
        case .logUniform(let a,let b):
            try ProbabilityMath.positive(a)
            (l,r) = (a,b)
        case .irwinHall(let n):
            guard (1...512).contains(n) else { throw ProbabilityError.invalidParameter("Irwin–Hall 項數") }
            (l,r) = (0,Double(n))
        }
        guard r > l, (r - l).isFinite else { throw ProbabilityError.invalidParameter("支撐區間") }
        return LawInterval(l: l,r: r)
    }

    public func logDensity(at x: Double) throws -> Double {
        let i = try interval()
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x < i.l || x > i.r { return -.infinity }
        let result = try logPDF(x,i)
        guard !result.isNaN else { throw ProbabilityError.numerical("有限區間對數密度") }
        return result
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        let i = try interval()
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= i.l { return .below }
        if x >= i.r { return .above }
        return try probabilities(x,i)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        let i = try interval(), q = try RealQuantile(p,upperTail: upperTail)
        if q.u == 0 { return q.upper ? i.r : i.l }
        let x = try inverse(q,i)
        guard x.isFinite else { throw ProbabilityError.numerical("有限區間分位數") }
        return min(i.r,max(i.l,x))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        let i = try interval()
        switch self {
        case .irwinHall(let n):
            var sum = CompensatedSum()
            for _ in 0..<n { sum.add(rng.uniform()) }
            return sum.value
        case .logitNormal(let m,let s,_,_):
            return i.logistic(m.addingProduct(s,rng.standardNormal()))
        case .argus(let k,_,_):
            return try i.shift(ArgusLaw(k).sample(&rng))
        case .pert(_,let m,_,let w):
            let (a,b) = i.pert(m,w)
            return try i.shift(rng.beta(alpha: a,beta: b))
        case .wignerSemicircle:
            return try i.shift(rng.beta(alpha: 1.5,beta: 1.5))
        case .raisedCosine:
            for _ in 0..<10_000 {
                let t = rng.uniform(), y = sin(.pi * t)
                if rng.uniform() <= y * y { return i.shift(t) }
            }
            throw ProbabilityError.didNotConverge("升餘弦拒絕抽樣")
        default: return try quantile(rng.uniform())
        }
    }
}

struct LawInterval {
    let l: Double
    let r: Double
    var width: Double { r - l }

    func pert(_ mode: Double, _ weight: Double) -> (Double,Double) {
        (1 + weight * ((mode - l) / width),1 + weight * ((r - mode) / width))
    }

    func shift(_ u: Double, upper: Bool = false) -> Double {
        let x = upper ? r.addingProduct(-width,u) : l.addingProduct(width,u)
        return min(r,max(l,x))
    }

    func logistic(_ z: Double) -> Double {
        shift(RandomMath.logistic(-abs(z)),upper: z >= 0)
    }

    /// 正反兩個方向均由較近端點計算，避免將右端點附近的 t 捨入成 1。
    func logs(_ x: Double) -> (Double,Double) {
        let a = x - l, b = r - x
        if a <= b { return (log(a) - log(width),log1p(-a / width)) }
        return (log1p(-b / width),log(b) - log(width))
    }
}
