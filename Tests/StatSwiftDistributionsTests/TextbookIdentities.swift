import Testing
import Foundation
import StatSwiftDistributions

@Test("連續分配位置、尺度、端點及尾端")
func continuousLaws() throws {
    let x = ContinuousDistribution.uniform(lower:-4,upper:6)
    #expect(try x.cdf(1)==0.5)
    for w in [1e-300,1e-100,1e100,1e300] {
        let law = ContinuousDistribution.uniform(lower:-w,upper:w)
        let midpoint = try law.tails(at:0)
        #expect(midpoint.lower==0.5 && midpoint.upper==0.5)
    }
    let tiny = try ContinuousDistribution.uniform(lower:0,upper:1e300).tails(at:1e-300)
    #expect(tiny.lower==0 && tiny.logLower.isFinite)
    #expect(abs(tiny.logLower+600*log(10.0))<5e-13)
    #expect(try x.quantile(0) == -4)
    #expect(try x.quantile(1)==6)
    #expect(try x.density(at:7)==0)
    let e = ContinuousDistribution.exponential(rate:2)
    #expect(abs(try e.tails(at:400).logUpper+800)<1e-12)
    #expect(abs(try e.quantile(0.5)-log(2.0)/2)<1e-14)
    let logistic = ContinuousDistribution.logistic(location:1,scale:2)
    #expect(abs(try logistic.cdf(1)-0.5)<1e-15)
    #expect(abs(try logistic.density(at:1)-0.125)<1e-14)
    #expect(abs(try logistic.quantile(0.8)-1-2*log(4.0))<1e-14)
    let cauchy = ContinuousDistribution.cauchy(location:-2,scale:3)
    #expect(try cauchy.moments().mean == nil)
    #expect(abs(try cauchy.cdf(1)-0.75)<1e-14)
    let y = ContinuousDistribution.logNormal(logMean:1,logSD:0.5)
    #expect(abs(try y.quantile(0.5)-exp(1.0))<1e-14)
    #expect(abs(try #require(y.moments().mean)-exp(1.125))<1e-13)
}

@Test("計數分配、零點與共用成功率")
func countLaws() throws {
    let b = FiniteDiscreteDistribution.bernoulli(probability:0.3)
    #expect(abs(try b.probability(of:1)-0.3)<1e-14)
    #expect(abs(try #require(b.moments().variance)-0.21)<1e-14)
    let beta = FiniteDiscreteDistribution.betaBinomial(trials:8,alpha:1,beta:1)
    for k in 0...8 { #expect(abs(try beta.probability(of:k)-1.0/9)<1e-14) }
    let g = DiscreteDistribution.geometric(probability:0.2)
    #expect(abs(try g.probability(of:0)-0.2)<1e-14)
    #expect(abs(try g.tails(at:2).upper-0.512)<1e-14)
    let q = CompoundCountDistribution.neymanTypeA(rate:3,clusterMean:2)
    #expect(abs(try q.logProbability(of:0)-3*expm1(-2.0))<1e-14)
    #expect(try q.moments().variance==18)
}

@Test("連續變數組合、原子與次序統計量")
func compositeLaws() throws {
    let d = try AffineContinuous(ContinuousDistribution.exponential(rate:3),location:2,scale:-2)
    #expect(abs(try d.cdf(0)-exp(-3.0))<1e-14)
    let step = try AffineInteger(FiniteDiscreteDistribution.bernoulli(probability:0.4),location:3,scale:4)
    #expect(abs(try step.probability(of:7)-0.4)<1e-14)
    #expect(try step.probability(of:4)==0)
    let mixed = try MixedDistribution.spikeAndSlab(probability:0.2,slab:ContinuousDistribution.normal())
    #expect(abs(try mixed.probability(of:0)-0.2)<1e-14)
    #expect(abs(try mixed.cdf(0)-0.6)<1e-14)
    #expect(try mixed.quantile(0.5)==0)
    let median = try ContinuousOrderStatistic(ContinuousDistribution.uniform(),rank:2,sampleSize:3)
    #expect(abs(try median.cdf(0.25)-0.15625)<1e-14)
    #expect(abs(try median.density(at:0.5)-1.5)<1e-14)
}

@Test("Maxwell、Irwin–Hall、FGM 及卡方分配特例")
func additionalLaws() throws {
    let m = try PositiveDistribution.maxwell(scale:2).moments()
    let a = try #require(m.mean), b = try #require(m.variance)
    #expect(abs(b+a*a-12)<1e-13)
    let d = BoundedDistribution.irwinHall(count:2)
    #expect(abs(try d.cdf(0.5)-0.125)<1e-14)
    #expect(abs(try d.density(at:1)-1)<1e-14)
    let c = try BivariateCopula.farlieGumbelMorgenstern(theta:-1)
    #expect(abs(try c.cdf([0.5,0.5])-0.1875)<1e-14)
    #expect(abs(try c.cdf([0.3,1])-0.3)<1e-14)
    let x = ContinuousDistribution.chiSquare(degreesOfFreedom:2)
    #expect(abs(try x.tails(at:2).upper-exp(-1.0))<1e-14)
}
