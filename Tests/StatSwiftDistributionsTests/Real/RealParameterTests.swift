import Foundation
import StatSwiftDistributions
import Testing

@Suite("形狀與尺度的數值範圍")
struct RealParameterTests {
    @Test("極大、極小及不對稱參數下的機率、密度與動差")
    func parameterRanges() throws {
        func probabilities(_ law: some ContinuousLaw, _ x: Double) throws {
            let t = try law.tails(at: x)
            let d = try law.logDensity(at: x)
            #expect(d.isFinite, "\(law) 在 \(x) 的對數密度")
            #expect(abs(t.upper + t.lower - 1) < 1e-14, "\(law) 在 \(x) 的兩尾總和")
        }
        func moments(_ law: some ContinuousLaw) throws {
            let m = try law.moments()
            #expect(m.mean != nil && m.variance != nil, "\(law)")
        }
        for shape in [1e-7,0.01,0.1,1.0,5.0,20.0,200.0,1e4] {
            try moments(BoundedDistribution.argus(shape: shape))
            try moments(CircularDistribution.vonMises(concentration: shape))
            try moments(CircularDistribution.wrappedLaplace(scale: shape))
            for x in [1e-17,1e-5,0.1,0.5,0.999,1.5,5,35] {
                try probabilities(RealDistribution.skewNormal(shape: -shape),x)
                if x < 1 { try probabilities(BoundedDistribution.argus(shape: shape),x) }
                if x < 3 {
                    try probabilities(CircularDistribution.vonMises(concentration: shape),x)
                    try probabilities(CircularDistribution.wrappedNormal(sd: shape),x)
                }
                for other in [1e-5,0.1,1.0,5.0,35.0,100.0,1e5] {
                    if x == 0.5 {
                        try moments(BoundedDistribution.logitNormal(logitMean: other,logitSD: shape))
                        try moments(BoundedDistribution.kumaraswamy(alpha: shape,beta: other))
                    }
                    try probabilities(RealDistribution.skewT(degreesOfFreedom: shape,shape: -other),x)
                    try probabilities(RealDistribution.skewT(degreesOfFreedom: shape,shape: other),x)
                    try probabilities(RealDistribution.exGaussian(sd: other,rate: shape),x)
                    try probabilities(RealDistribution.exGaussian(sd: other,rate: shape),-x)
                    if x < 1 { try probabilities(BoundedDistribution.kumaraswamy(alpha: shape,beta: other),x) }
                }
            }
        }
    }
}
