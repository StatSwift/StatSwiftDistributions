import Foundation
import StatSwiftDistributions
import Testing

@Suite("偏斜、變換及圓形分配的數值驗證")
struct RealNumericalTests {
    @Test("85 位精度的摺積及偏斜密度積分，含機率已下溢的區域")
    func extremeTails() throws {
        let rows: [(RealDistribution, Double, Double, Double, Bool)] = [
            (.exGaussian(rate: 1e-12),-45,-1044.857115357881,-1048.6647635578422,false),
            (.exGaussian(rate: 3),-60,-1803.9637127650576,-1808.0585990782445,false),
            (.exGaussian(rate: 1e-22),5,-50.65687233252062,-49.04743412274257,false),
            (.exGaussian(rate: 20_000),0.4,-0.99891853550477,-0.422504465319453,false),
            (.skewNormal(shape: 8),-5,-817.3342333663985,-823.1192862897833,false),
            (.skewNormal(shape: -100),0.1,-53.462076503157206,-60.38918169761551,true),
            (.skewT(degreesOfFreedom: 4.8,shape: -2.4),1e60,-804.352211646782,-667.7657219850531,true)
        ]
        for (law,x,d,p,upper) in rows {
            let density = try law.logDensity(at: x)
            let t = try law.tails(at: x)
            let y = upper ? t.logUpper : t.logLower
            #expect(abs(density - d) < 3e-12, "\(law)")
            #expect(abs(y - p) < 3e-12, "\(law) 的對數機率 \(y)，預期 \(p)")
        }
        let heavy = try RealDistribution.slash().tails(at: 1e200)
        #expect(abs(heavy.logUpper + 200 * log(10.0) + 0.5 * log(2 * Double.pi)) < 1e-12)
    }

    @Test("直接反解極小的上尾與下尾")
    func quantiles() throws {
        let laws: [RealDistribution] = [
            .gumbelMax(location: 2,scale: 0.7), .gumbelMin(), .generalizedExtremeValue(shape: 1e-10),
            .generalizedNormal(shape: 1.8), .hyperbolicSecant(), .moyal(), .logGamma(shape: 1.8),
            .logitBeta(alpha: 0.7,beta: 3.1), .doubleGamma(shape: 0.3), .doubleWeibull(shape: 0.6),
            .slash(shape: 3.8), .splitNormal(leftScale: 0.25,rightScale: 5),
            .splitStudentT(degreesOfFreedom: 3,leftScale: 0.5,rightScale: 2),
            .splitLogistic(leftScale: 0.5,rightScale: 1), .asymmetricLaplace(leftScale: 3,rightScale: 1),
            .twoPiecePower(leftShape: 0.8,rightShape: 2,leftScale: 3,rightScale: 1),
            .jonesFaddyT(alpha: 1.8,beta: 4.3), .generalizedT(power: 1.3,shape: 3.5),
            .normalLaplace(leftRate: 1.9,rightRate: 0.7), .skewNormal(shape: -8), .skewT(degreesOfFreedom: 7.2,shape: 4),
            .exGaussian(mean: 1,sd: 0.7,rate: 0.5), .johnsonSU(gamma: 0.5,delta: 1.4),
            .sinhArcsinh(skewness: -1,tailweight: 2), .tukeyLambda(shape: -0.32), .tukeyGH(g: 0.4,h: 0.15)
        ]
        for law in laws {
            for upper in [true,false] {
                try checkTailRoundTrip(law,1e-160,upper: upper)
                try checkTailRoundTrip(law,0.13,upper: upper)
            }
        }
        let bounded: [BoundedDistribution] = [
            .kumaraswamy(alpha: 2.4,beta: 0.7), .arcsine(), .argus(shape: 1.5), .irwinHall(count: 5),
            .triangular(lower: 0,mode: 0.3,upper: 1), .trapezoidal(lower: 0,plateauStart: 0.4,plateauEnd: 0.6,upper: 1),
            .logitNormal(logitMean: -0.5,logitSD: 0.7), .pert(lower: 0,mode: 0.2,upper: 1),
            .powerFunction(shape: 2), .twoSidedPower(lower: 0,mode: 0.3,upper: 1,shape: 1.7),
            .raisedCosine(center: 1,halfWidth: 1), .sine(), .uQuadratic()
        ]
        for law in bounded { try checkTailRoundTrip(law,1e-110,upper: false) }
        try checkTailRoundTrip(BoundedDistribution.argus(shape: 45),1e-270,upper: false)
        try checkTailRoundTrip(RealDistribution.generalizedExtremeValue(shape: 0.72),1e-130,upper: true)
    }

    @Test("GEV 與 Tukey 的極限、有限端點和動差存在條件")
    func momentsAndBounds() throws {
        let nearZero = try RealDistribution.generalizedExtremeValue(shape: 1e-11).moments()
        let shape = try RealDistribution.tukeyLambda(shape: -1e-9).moments()
        #expect(abs(try #require(nearZero.mean) - 0.5772156649114234) < 1e-14)
        #expect(abs(try #require(nearZero.variance) - 1.6449340668912573) < 1e-14)
        #expect(abs(try #require(shape.variance) - 3.2898681450844167) < 1e-14)
        let rows: [(RealDistribution,Bool,Bool)] = [
            (.generalizedExtremeValue(shape: 1),false,false), (.generalizedExtremeValue(shape: 0.5),true,false),
            (.skewT(degreesOfFreedom: 1,shape: 0.7),false,false), (.skewT(degreesOfFreedom: 2,shape: 1),true,false),
            (.splitStudentT(degreesOfFreedom: 1,leftScale: 1,rightScale: 1),false,false),
            (.jonesFaddyT(alpha: 0.5,beta: 5),false,false), (.jonesFaddyT(alpha: 2,beta: 1),true,false),
            (.generalizedT(power: 0.5,shape: 2),false,false), (.generalizedT(power: 1,shape: 2),true,false),
            (.slash(),false,false), (.slash(shape: 2),true,false),
            (.tukeyLambda(shape: -1),false,false), (.tukeyLambda(shape: -0.5),true,false),
            (.tukeyGH(g: 0,h: 1),false,false), (.tukeyGH(g: 0.4,h: 0.5),true,false)
        ]
        for (law,hasMean,hasVariance) in rows {
            let moments = try law.moments()
            #expect((moments.mean != nil) == hasMean, "\(law)")
            #expect((moments.variance != nil) == hasVariance, "\(law)")
        }
        let edge: [(RealDistribution,Double,Double,Bool)] = [
            (.generalizedExtremeValue(shape: 0.5),-2,0,false), (.generalizedExtremeValue(shape: -0.5),2,0,true),
            (.generalizedExtremeValue(shape: -1,scale: 2),2,0.5,true),
            (.generalizedExtremeValue(shape: -2),0.5,.infinity,true),
            (.tukeyLambda(shape: 0.5),-2,0,false), (.tukeyLambda(shape: 1),1,0.5,true),
            (.tukeyLambda(shape: 2),0.5,1,true), (.tukeyGH(g: 2,h: 0),-0.5,0,false)
        ]
        for (law,x,d,upper) in edge {
            #expect(try law.quantile(0,upperTail: upper) == x)
            #expect(try law.density(at: x) == d)
            #expect(try law.density(at: upper ? x.nextUp : x.nextDown) == 0)
            #expect(try law.cdf(x) == (upper ? 1 : 0))
        }
        #expect(try RealDistribution.doubleGamma(shape: 0.3).density(at: 0) == .infinity)
        #expect(try RealDistribution.doubleWeibull(shape: 1).density(at: 0) == 0.5)
    }

    @Test("有限支撐的遞迴、極端形狀與狹窄區間")
    func boundedPrecision() throws {
        let values: [(Int,Double,Double,Double)] = [
            (17,6.125,-3.068435489587459,-3.7865461432350034),
            (11,4,-2.0759379861281366,-2.8289147858642503),
            (99,35,-14.983105432434561,-15.633557261477662)
        ]
        for (n,x,d,p) in values {
            let law = BoundedDistribution.irwinHall(count: n)
            #expect(abs(try law.logDensity(at: x) - d) < 1e-12)
            #expect(abs(try law.tails(at: x).logLower - p) < 1e-12)
            #expect(abs(try law.tails(at: Double(n) - x).logUpper - p) < 1e-12)
        }
        let large = try BoundedDistribution.argus(shape: 45).tails(at: 0.5)
        let small = try BoundedDistribution.argus(shape: 1e-5).tails(at: 0.5)
        #expect(abs(large.logLower + 755.9373121119604) < 1e-11)
        #expect(abs(small.logLower + 1.0484489330240865) < 1e-12)
        let narrow = try BoundedDistribution.logitNormal(logitSD: 1e-10).moments()
        let wide = try BoundedDistribution.logitNormal(logitMean: 2.7,logitSD: 35).moments()
        #expect(abs(try #require(narrow.variance) / 6.25e-22 - 1) < 1e-12)
        #expect(abs(try #require(wide.mean) - 0.5307039629975624) < 1e-12)
        #expect(abs(try #require(wide.variance) - 0.23770790840083986) < 1e-12)
        let uniform = try BoundedDistribution.logUniform(lower: 1,upper: 1.0000000001).moments()
        #expect(abs(try #require(uniform.variance) / pow(1.0000000001 - 1,2) - 1 / 12.0) < 1e-12)
    }

    @Test("有限支撐分配接近點質量時仍保留小變異數")
    func concentratedMoments() throws {
        let rows: [(Double,Double,Double)] = [
            (20,1e-5,5.280546878085623e-8), (200,1e-5,5.929927534235653e-10),
            (1e4,1e-5,2.403432092769408e-13), (2000,300,4.075330934412839e-7),
            (100,1e-10,2.340596203316326e-14)
        ]
        for (a,b,v) in rows {
            let law = BoundedDistribution.kumaraswamy(alpha: a,beta: b)
            let variance = try #require(law.moments().variance)
            #expect(abs(variance / v - 1) < 2e-11, "\(law)")
        }
        let small = try BoundedDistribution.kumaraswamy(alpha: 1e-7,beta: 100).moments()
        #expect(small.mean == 0 && small.variance == 0)
        let ln = try BoundedDistribution.logitNormal(logitMean: -1e5,logitSD: 1e4).moments()
        #expect(abs(try #require(ln.mean) / 7.619865681282075e-24 - 1) < 1e-11)
        #expect(abs(try #require(ln.variance) / 7.612171070124818e-24 - 1) < 1e-11)
    }

    @Test("高濃度 von Mises 的極小上尾與纏繞常態的兩種展開")
    func circularPrecision() throws {
        let rows: [(Double,Double,Double,Double,Double)] = [
            (1000,1.5,-926.727984288576,-933.6333014872022,0.9994998748748043),
            (1e6,0.04,-793.9045224012823,-804.5015143130596,0.999999499999875)
        ]
        for (k,t,lp,ls,r) in rows {
            let law = CircularDistribution.vonMises(concentration: k)
            #expect(abs(try law.logDensity(at: t) - lp) < 3e-12)
            #expect(abs(try law.tails(at: t).logUpper - ls) < 3e-12)
            #expect(abs(try law.circularMoments().resultantLength - r) < 1e-13)
            try checkTailRoundTrip(law,1e-180,upper: true)
        }
        let normal = CircularDistribution.wrappedNormal(sd: 0.05)
        #expect(abs(try normal.tails(at: 2).logUpper + 804.6084420137538) < 1e-12)
        try checkTailRoundTrip(normal,1e-200,upper: true)
        for t in [0.1,1.7,Double.pi.nextDown] {
            let a = CircularDistribution.wrappedNormal(sd: (2.0).nextDown)
            let b = CircularDistribution.wrappedNormal(sd: 2)
            #expect(abs(try a.logDensity(at: t) - b.logDensity(at: t)) < 1e-12)
            #expect(abs(try a.tails(at: t).logUpper - b.tails(at: t).logUpper) < 1e-12)
        }
    }
}
