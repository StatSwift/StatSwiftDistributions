import Foundation
import StatSwiftDistributions
import Testing

@Suite("跨分配的解析特例與平移縮放")
struct RealConsistencyTests {
    private func agree(_ law: some ContinuousLaw, _ reference: some ContinuousLaw, _ values: [Double]) throws {
        for x in values {
            let d = try law.logDensity(at: x), expected = try reference.logDensity(at: x)
            let t = try law.tails(at: x), target = try reference.tails(at: x)
            #expect(d == expected || abs(d - expected) < 1e-10, "\(law) 在 \(x) 的密度")
            #expect(t.logLower == target.logLower || abs(t.logLower - target.logLower) < 1e-10, "\(law) 在 \(x) 的下尾")
            #expect(t.logUpper == target.logUpper || abs(t.logUpper - target.logUpper) < 1e-10, "\(law) 在 \(x) 的上尾")
        }
    }

    @Test("常態、Student t、Laplace 和邏輯斯的特例")
    func reductions() throws {
        let x = [-20.0,-3,-1,-1e-10,0,1e-10,1,3,20]
        let normals: [RealDistribution] = [
            .generalizedNormal(shape: 2,scale: sqrt(2)), .splitNormal(leftScale: 1,rightScale: 1),
            .skewNormal(shape: 0), .sinhArcsinh(skewness: 0,tailweight: 1), .tukeyGH(g: 0,h: 0)
        ]
        let students: [RealDistribution] = [
            .skewT(degreesOfFreedom: 4.6,shape: 0), .splitStudentT(degreesOfFreedom: 4.6,leftScale: 1,rightScale: 1),
            .jonesFaddyT(alpha: 2.3,beta: 2.3), .generalizedT(power: 2,shape: 2.3,scale: sqrt(2))
        ]
        let laplace: [RealDistribution] = [
            .generalizedNormal(shape: 1), .doubleGamma(shape: 1), .doubleWeibull(shape: 1),
            .asymmetricLaplace(leftScale: 1,rightScale: 1),
            .twoPiecePower(leftShape: 1,rightShape: 1,leftScale: 1,rightScale: 1)
        ]
        let logistic: [RealDistribution] = [
            .tukeyLambda(shape: 0), .logitBeta(alpha: 1,beta: 1), .splitLogistic(leftScale: 1,rightScale: 1)
        ]
        for law in normals { try agree(law,ContinuousDistribution.normal(),x) }
        for law in students { try agree(law,ContinuousDistribution.studentT(degreesOfFreedom: 4.6),x) }
        for law in laplace { try agree(law,ContinuousDistribution.laplace(),x) }
        for law in logistic { try agree(law,ContinuousDistribution.logistic(),x) }
    }

    @Test("端點、單側眾數與零寬平頂的解析特例")
    func boundedReductions() throws {
        let x = [0.0,1e-50,0.25,0.5,0.75,(1.0).nextDown,1]
        let uniform = ContinuousDistribution.uniform()
        try checkTailRoundTrip(BoundedDistribution.triangular(lower: 0,mode: 0,upper: 1),1e-110,upper: false)
        try checkTailRoundTrip(BoundedDistribution.triangular(lower: -1,mode: 0,upper: 0),1e-110,upper: true)
        try checkTailRoundTrip(BoundedDistribution.trapezoidal(lower: 0,plateauStart: 0,plateauEnd: 0,upper: 1),
                               1e-110,upper: false)
        try agree(BoundedDistribution.trapezoidal(lower: 0,plateauStart: 0,plateauEnd: 1,upper: 1),uniform,x)
        try agree(BoundedDistribution.pert(lower: 0,mode: 0.9,upper: 1,weight: 0),uniform,x)
        try agree(BoundedDistribution.irwinHall(count: 1),uniform,x)
        try agree(BoundedDistribution.triangular(lower: 0,mode: 0,upper: 1),
                  ContinuousDistribution.beta(alpha: 1,beta: 2),x)
        try agree(BoundedDistribution.triangular(lower: 0,mode: 1,upper: 1),
                  ContinuousDistribution.beta(alpha: 2,beta: 1),x)
        try agree(BoundedDistribution.trapezoidal(lower: 0,plateauStart: 0.5,plateauEnd: 0.5,upper: 1),
                  BoundedDistribution.triangular(lower: 0,mode: 0.5,upper: 1),x)
        try agree(RealDistribution.tukeyLambda(shape: 2),ContinuousDistribution.uniform(lower: -0.5,upper: 0.5),
                  [-0.5,(-0.5).nextUp,0,0.375,(0.5).nextDown,0.5])
        try agree(CircularDistribution.cardioid(concentration: 0.5),BoundedDistribution.raisedCosine(),
                  [-.pi,(-Double.pi).nextUp,-1,0,0.7,Double.pi.nextDown,.pi])
    }

    @Test("兩側形狀相差大與強偏斜時仍保持單調性")
    func monotonicity() throws {
        let laws: [RealDistribution] = [
            .skewNormal(shape: 1e5), .skewT(degreesOfFreedom: 0.4,shape: -30),
            .splitNormal(leftScale: 1e-15,rightScale: 10), .asymmetricLaplace(leftScale: 1e8,rightScale: 1e-8),
            .splitStudentT(degreesOfFreedom: 3,leftScale: 1e-7,rightScale: 1),
            .generalizedExtremeValue(shape: -0.1), .normalLaplace(leftRate: 1e-8,rightRate: 1e5),
            .tukeyLambda(shape: 0.01), .tukeyLambda(shape: -1e-12), .tukeyGH(g: 1.2,h: 0.4)
        ]
        for law in laws {
            var previous = -Double.infinity
            for p in [1e-9,0.001,0.05,0.2,0.4,0.5,0.85,0.99,1 - 1e-9] {
                let x = try law.quantile(p)
                #expect(x > previous, "\(law) 的第 \(p) 分位數")
                let observed = try law.cdf(x)
                #expect(abs(observed - p) < 1e-10, "\(law) 在 \(x) 的機率為 \(observed)，預期 \(p)")
                previous = x
            }
        }
    }

    @Test("強濃度、弱濃度與週期邊界")
    func circularScales() throws {
        let laws: [CircularDistribution] = [
            .wrappedCauchy(concentration: 1 - 1e-12), .vonMises(concentration: 1e8),
            .powerCosine(shape: 500), .wrappedExponential(rate: 1e-12),
            .wrappedLaplace(scale: 1e-6), .wrappedLaplace(scale: 1e6),
            .wrappedNormal(sd: 1e-5), .wrappedNormal(sd: 10)
        ]
        for law in laws {
            for p in [0.001,0.1,0.3] {
                try checkTailRoundTrip(law,p,upper: true)
                try checkTailRoundTrip(law,p,upper: false)
            }
            let m = try law.moments()
            #expect(try #require(m.variance) > 0)
        }
    }
}
