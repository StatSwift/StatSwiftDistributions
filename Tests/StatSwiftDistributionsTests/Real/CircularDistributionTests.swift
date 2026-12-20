import Foundation
import StatSwiftDistributions
import Testing

@Suite("圓形分配的一圈機率與動差")
struct CircularDistributionTests {
    @Test("SciPy vonmises_line 及獨立的週期密度積分")
    func circularReferences() throws {
        let rows: [(CircularDistribution,LawReference,Double)] = [
            (.vonMises(concentration: 2.2), (0.8, -1.271780191527046, -0.15668596192401096,
                -1.9308319723623242, 0.3860364255491355, 0, 0.6720594032289344), 0.7280299131365097),
            (.wrappedCauchy(concentration: 0.72), (0.8, -1.9052064204057524, -0.12442071843212278,
                -2.145651986602961, 0.23545488348877028, 0, 0.8087843056489988), 0.72),
            (.cardioid(concentration: 0.38), (0.8, -1.4129380784326953, -0.3367410395180948,
                -1.252091277198933, 0.7426774215526603, 0, 1.769868133696453), 0.38),
            (.wrappedNormal(sd: 1.2), (0.8, -1.3234457397595847, -0.2910077200287085,
                -1.3763832674637078, 0.6292763882206152, 0, 1.398314658995339), exp(-0.72)),
            (.wrappedLaplace(scale: 1.2), (0.8, -1.5168124574214126, -0.29151840296553727,
                -1.3748728915390143, 0.6018537822147382, 0, 1.7740687931449906), 1 / 2.44),
            (.powerCosine(shape: 1.8), (0.8, -1.1990232551267286, -0.22910135541809823,
                -1.585955430459397, 0.51308249661651, 0, 0.8566643243861165), 1.8 / 2.8),
            (.wrappedExponential(rate: 1.1), (0.8, -0.7836930651422044, -0.5347756543915025,
                -0.881408013309898, 1.092409908151528, 0.902824990109656, 0.7870370891720702), 1.1 / hypot(1,1.1))
        ]
        for (law,row,resultant) in rows {
            try compareLaw(law,row)
            let moments = try law.circularMoments()
            let direction = try #require(moments.meanDirection)
            #expect(abs(moments.resultantLength - resultant) < 1e-12, "\(law)")
            #expect(abs(moments.circularVariance - (1 - resultant)) < 1e-12, "\(law)")
            if case .wrappedExponential = law { #expect(abs(direction - atan(1 / 1.1)) < 1e-12) }
            else { #expect(direction == 0) }
            let periodic = try law.periodicDensity(at: 0.8 - 6 * .pi)
            let ordinary = try law.density(at: 0.8)
            #expect(abs(periodic - ordinary) < 2e-14, "\(law)")
        }
    }

    @Test("圓形均勻極限及方向平移")
    func circularLimits() throws {
        let laws: [CircularDistribution] = [
            .vonMises(direction: 1,concentration: 0), .cardioid(direction: 1,concentration: 0),
            .powerCosine(direction: 1,shape: 0), .wrappedCauchy(direction: 1,concentration: 0)
        ]
        for law in laws {
            let q = try law.quantile(0.75)
            let v = try #require(law.moments().variance)
            #expect(abs(q - 1 - .pi / 2) < 1e-13)
            #expect(abs(v - .pi * .pi / 3) < 1e-13)
            #expect(try law.circularMoments().meanDirection == nil)
            #expect(try law.density(at: 2 + .pi) == 0)
        }
    }

    @Test("濃度範圍與非有限角度")
    func invalidParameters() {
        let invalid: [CircularDistribution] = [
            .vonMises(concentration: -1), .wrappedCauchy(concentration: 1), .cardioid(concentration: 0.51),
            .wrappedNormal(sd: 0), .wrappedLaplace(scale: .nan), .powerCosine(shape: -0.1),
            .wrappedExponential(origin: .infinity,rate: 1), .wrappedExponential(rate: 0)
        ]
        for law in invalid {
            checkInvalidLaw(law)
            #expect(throws: ProbabilityError.self) { try law.circularMoments() }
        }
        let law = CircularDistribution.vonMises(concentration: 2)
        #expect(throws: ProbabilityError.self) { try law.periodicDensity(at: .infinity) }
    }
}
