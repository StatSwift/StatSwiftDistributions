import Foundation
import StatSwiftDistributions
import Testing

@Suite("有限區間上的機率分配")
struct BoundedDistributionTests {
    @Test("SciPy 與密度獨立積分對照，含 PERT 權重及 Johnson SB 轉換")
    func boundedReferences() throws {
        let rows: [(BoundedDistribution,LawReference)] = [
            (.arcsine(), (0.28, -0.34399501445693836, -1.0356982290248793, -0.43847153348292306,
                           0.7938926261462367, 0.5, 0.125)),
            (.kumaraswamy(alpha: 1.7, beta: 2.2), (0.28, 0.281598349972858, -1.4464098489458128,
                -0.26842069537169577, 0.6015516587419814, 0.4672630839607733, 0.05030528016750933)),
            (.triangular(lower: 0, mode: 0.3, upper: 1), (0.28, 0.624154309072994, -1.3419585472998388,
                -0.30290851978307237, 0.541742430504416, 0.43333333333333335, 0.04388888888888889)),
            (.trapezoidal(lower: 0, plateauStart: 0.15, plateauEnd: 0.4, upper: 1),
                (0.28, 0.47000362924573563, -1.1147416705979933, -0.39749693845898754,
                 0.525658350974743, 0.4100000000000001, 0.047983333333333295)),
            (.pert(lower: 0, mode: 0.3, upper: 1), (0.28, 0.6968518683253362, -1.0278534162960968,
                -0.4428152131707216, 0.46098520105665086, 0.3666666666666667, 0.03317460317460317)),
            (.wignerSemicircle(), (0.28, -0.49240469980970997, -0.391715812357892, -1.1266913454177567,
                                   0.31969150979050376, 0, 0.25)),
            (.powerFunction(shape: 1.7), (0.28, -0.3604477220068507, -2.1640416488819083,
                -0.12200940698713454, 0.8107392521551093, 0.6296296296296295, 0.06302598895191487)),
            (.twoSidedPower(lower: 0, mode: 0.3, upper: 1, shape: 1.6), (0.28, 0.42860790635356477,
                -1.3143613987050584, -0.31285743047293385, 0.5877956702923338, 0.453846153846154, 0.05539119000657464)),
            (.johnsonSB(gamma: 0.7, delta: 1.4), (0.28, 0.825408246902734, -1.320918771083442,
                -0.310459490801497, 0.4686839938333523, 0.38960140929504383, 0.023706472309153487)),
            (.raisedCosine(), (0.28, -1.164394249165991, -0.5300989134896971, -0.8880598779222711,
                               0.6508077870414856, 0, 1.2898681336964528)),
            (.sine(), (0.28, -1.9792138415798484, -3.9387633198431073, -0.019664363316591073,
                       1.9823131728623846, 1.570796326794897, 0.4674011002723396)),
            (.uQuadratic(), (0.28, -0.5433488154715509, -0.7821795073846233, -0.6113976226920199,
                             0.8684031498640385, 0.5, 0.15)),
            (.logUniform(lower: 0.1, upper: 1), (0.28, 0.43893323056493144, -0.8048432091699447,
                -0.5926830892625264, 0.501187233627272, 0.39086503371292664, 0.06220029396270236)),
            (.irwinHall(count: 5), (1.8, -1.0439347273774138, -1.9392576593483541, -0.15526374349730246,
                                    2.8481657773876337, 2.5, 0.4166666666666667)),
            (.argus(shape: 1.4), (0.28, -0.5640419047276326, -2.5478279971253546, -0.08148280836379906,
                                  0.803164447431385, 0.6472121037265972, 0.050473540726391763))
        ]
        for (law,row) in rows { try compareLaw(law,row) }
    }

    @Test("非法區間、眾數、平臺及形狀")
    func invalidParameters() {
        let invalid: [BoundedDistribution] = [
            .arcsine(upper: 0), .kumaraswamy(alpha: 0,beta: 1), .triangular(lower: 1,mode: 0,upper: 2),
            .trapezoidal(lower: 1,plateauStart: 3,plateauEnd: 2,upper: 4),
            .pert(lower: 0,mode: 0.2,upper: 1,weight: -3), .wignerSemicircle(radius: -1),
            .powerFunction(shape: 0), .twoSidedPower(lower: 1,mode: 2,upper: 3,shape: .infinity),
            .johnsonSB(gamma: 2,delta: 0), .logitNormal(logitSD: .nan), .raisedCosine(halfWidth: 0),
            .sine(lower: .nan), .uQuadratic(upper: .infinity), .logUniform(lower: -1,upper: 1),
            .irwinHall(count: 0), .irwinHall(count: .max), .argus(shape: 0)
        ]
        for law in invalid { checkInvalidLaw(law) }
    }

    @Test("端點由支撐集內取單側極限，區間外密度為零")
    func endpointLimits() throws {
        let laws: [(BoundedDistribution,Double,Double)] = [
            (.arcsine(),.infinity,.infinity), (.kumaraswamy(alpha: 1,beta: 3),3,0),
            (.kumaraswamy(alpha: 0.5,beta: 1),.infinity,0.5),
            (.triangular(lower: -1,mode: -1,upper: 3),0.5,0),
            (.trapezoidal(lower: 0,plateauStart: 0,plateauEnd: 1,upper: 1),1,1),
            (.pert(lower: -1,mode: 1,upper: 1),0,2.5), (.wignerSemicircle(),0,0),
            (.powerFunction(shape: 0.2),.infinity,0.2), (.logitNormal(),0,0),
            (.raisedCosine(),0,0), (.sine(),0,0), (.uQuadratic(),3,3),
            (.irwinHall(count: 1),1,1), (.irwinHall(count: 3),0,0), (.argus(shape: 0.1),0,0)
        ]
        for (law,a,b) in laws {
            let l = try law.quantile(0), r = try law.quantile(1)
            let left = try law.density(at: l), right = try law.density(at: r)
            #expect(left == a || abs(left - a) < 1e-12, "\(law)")
            #expect(right == b || abs(right - b) < 1e-12, "\(law)")
            #expect(try law.logDensity(at: l.nextDown) == -.infinity)
            #expect(try law.logDensity(at: r.nextUp) == -.infinity)
        }
    }
}
