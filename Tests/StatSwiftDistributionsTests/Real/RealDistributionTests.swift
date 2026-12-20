import Foundation
import StatSwiftDistributions
import Testing

/// 對照欄位依序為觀測、對數密度、兩個對數尾機率、第 70 百分位數、平均數與變異數。
typealias LawReference = (Double, Double, Double, Double, Double, Double, Double)

func compareLaw(_ law: some ContinuousLaw, _ row: LawReference) throws {
    let (x,d,l,u,q,m,v) = row
    let density = try law.logDensity(at: x)
    let tails = try law.tails(at: x)
    let quantile = try law.quantile(0.7)
    let upper = try law.quantile(0.3, upperTail: true)
    let moments = try law.moments()
    let mean = try #require(moments.mean)
    let variance = try #require(moments.variance)
    #expect(abs(density - d) < 3e-12, "\(law)")
    #expect(abs(tails.logLower - l) < 5e-12, "\(law)")
    #expect(abs(tails.logUpper - u) < 5e-12, "\(law)")
    #expect(abs(quantile - q) < 8e-12 && abs(upper - q) < 8e-12, "\(law)")
    #expect(abs(mean - m) < 1e-11 && abs(variance - v) < 1e-11, "\(law)")

    var first = SimulationRNG(seed: 78556)
    var second = first
    let draws = try law.sample(count: 24, using: &first)
    let repeated = try law.sample(count: 24, using: &second)
    #expect(draws == repeated && Set(draws).count > 1, "\(law)")
    let sample = try law.sample(count: 1_600, using: &first)
    let empirical = Double(sample.filter { $0 <= q }.count) / Double(sample.count)
    #expect(abs(empirical - 0.7) < 0.055, "\(law) 的經驗累積機率 \(empirical)")
    let lowerBound = try law.quantile(0)
    let upperBound = try law.quantile(0, upperTail: true)
    #expect(draws.allSatisfy { $0.isFinite && $0 >= lowerBound && $0 <= upperBound }, "\(law)")
    #expect(try law.cdf(lowerBound) == 0)
    #expect(try law.cdf(upperBound) == 1)
    #expect(try law.logDensity(at: -.infinity) == -.infinity)
    #expect(try law.logDensity(at: .infinity) == -.infinity)
    #expect(throws: ProbabilityError.self) { try law.tails(at: .nan) }
    #expect(throws: ProbabilityError.self) { try law.logDensity(at: .nan) }
    #expect(throws: ProbabilityError.self) { try law.quantile(.nan) }
    #expect(throws: ProbabilityError.self) { try law.quantile(1.1) }
    #expect(throws: ProbabilityError.self) { try law.quantile(-0.1, upperTail: true) }
}

func checkInvalidLaw(_ law: some ContinuousLaw) {
    #expect(throws: ProbabilityError.self) { try law.logDensity(at: .infinity) }
    #expect(throws: ProbabilityError.self) { try law.tails(at: -.infinity) }
    #expect(throws: ProbabilityError.self) { try law.quantile(0) }
    #expect(throws: ProbabilityError.self) { try law.moments() }
    var rng = SimulationRNG(seed: 4)
    #expect(throws: ProbabilityError.self) { try law.sample(using: &rng) }
}

func checkTailRoundTrip(_ law: some ContinuousLaw, _ p: Double, upper: Bool, tolerance: Double = 3e-10) throws {
    let x = try law.quantile(p, upperTail: upper)
    let tails = try law.tails(at: x)
    let observed = upper ? tails.logUpper : tails.logLower
    #expect(abs(observed - log(p)) < tolerance, "\(law) 在 \(x) 的對數尾機率 \(observed)，預期 \(log(p))")
}

@Suite("實軸、偏斜與極值分配")
struct RealDistributionTests {
    @Test("SciPy 對照，GEV 使用 ξ = −c，指數修正常態使用率")
    func realReferences() throws {
        let rows: [(RealDistribution, LawReference)] = [
            (.gumbelMax(), (0.8, -1.2493289641172216, -0.44932896411722156, -1.0162662354982694,
                            1.0309304331587228, 0.5772156649015329, 1.6449340668482264)),
            (.gumbelMin(), (0.8, -1.4255409284924678, -0.11429921113505445, -2.225540928492468,
                            0.18562675886236557, -0.5772156649015329, 1.6449340668482264)),
            (.generalizedExtremeValue(shape: 0.32), (0.8, -1.430740523065156, -0.49052074237537757,
                -0.9475426676860502, 1.2213309168853745, 1.034012087464942, 6.850419355737754)),
            (.generalizedNormal(shape: 1.6), (0.8, -1.283724774126848, -0.16461161348923353,
                -1.8853434580115216, 0.3896450078913372, 0, 0.6646450229734775)),
            (.hyperbolicSecant(), (0.8, -1.4354834461777937, -0.3131254616913559, -1.3136320815187217,
                                   0.6742754776268166, 0, 2.4674011002723395)),
            (.skewNormal(shape: -2.4), (0.8, -4.141947617463778, -0.0022357232634895195,
                -6.104308148803684, -0.34095214552512476, -0.7365088253564911, 0.45755475017200176)),
            (.exGaussian(rate: 1.3), (0.8, -1.1085474971261278, -0.6268554074393183,
                -0.7641475397917892, 1.3419165163655067, 0.7692307692307692, 1.5917159763313609)),
            (.johnsonSU(gamma: 0.7, delta: 1.4), (0.8, -2.3188960263743073, -0.04311367978540943,
                -3.165394327353472, -0.12575734166408434, -0.6725221137610594, 1.1882190721846655)),
            (.tukeyLambda(shape: 0.17), (0.8, -1.4227897000982919, -0.33691743448858347,
                -1.2516508401856106, 0.7426772610992995, 0, 1.9358300046539552)),
            (.moyal(), (0.8, -1.5436030152632834, -0.687853634228204, -0.6984688977141394,
                        1.9073598213026013, 1.2703628454614782, 4.934802200544679)),
            (.logGamma(shape: 2.4), (0.8, -0.5224002509413095, -0.6145419922634237,
                -0.7784623309254751, 1.0696938891222296, 0.6529011697005981, 0.5151525088969443)),
            (.doubleGamma(shape: 0.7), (0.8, -1.687071361697349, -0.16469729248386014,
                -1.8848647660318738, 0.2756800740891268, 0, 1.19)),
            (.doubleWeibull(shape: 2.4), (0.8, -0.7154298815129169, -0.32636098244874184,
                -1.2784976470269231, 0.7558697192366202, 0, 0.9406558582567716))
        ]
        for (law,row) in rows { try compareLaw(law, row) }
    }

    @Test("用 SciPy 積分密度或變換常態分位數分別計算")
    func transformedReferences() throws {
        let rows: [(RealDistribution, LawReference)] = [
            (.jonesFaddyT(alpha: 1.8, beta: 4.3), (0.8, -2.740560930254722, -0.03265297628472728,
                -3.4381013329830767, -0.6332454720712838, -1.5769587700808634, 3.491894219283233)),
            (.generalizedT(power: 1.3, shape: 3.5), (0.8, -1.4653897077102112, -0.22300874294197032,
                -1.609977327729561, 0.4510963642636824, 0, 1.9868139445324027)),
            (.normalLaplace(leftRate: 1.9, rightRate: 0.7), (0.8, -1.382991303587343, -0.6420767030075792,
                -0.7469668857833375, 1.5758118612835244, 0.9022556390977444, 3.31782463677992)),
            (.skewT(degreesOfFreedom: 4.8, shape: -2.4), (0.8, -3.673479170202539, -0.007271547599386555,
                 -4.927419706006453, -0.3558520389423047, -0.8834299387623443, 0.9338372575840755)),
            (.sinhArcsinh(skewness: 0.7, tailweight: 1.4), (0.8, -0.832629942595892, -0.4622313832752078,
                 -0.9939187618657574, 0.9689339537804265, 0.6102582125200221, 0.5277006890281677)),
            (.logitBeta(alpha: 1.8, beta: 3.3), (0.8, -2.1188639328388046, -0.0588156890611987,
                 -2.8626103506980045, -0.1925416115859266, -0.7498310557657601, 1.090475679342762)),
            (.splitNormal(leftScale: 0.8, rightScale: 1.7), (0.8, -1.2528087281174984, -0.5688002609818338,
                 -0.8351816594269553, 1.3093537391883088, 0.7180961047225788, 1.6543379843822592)),
            (.splitStudentT(degreesOfFreedom: 4.8, leftScale: 0.8, rightScale: 1.7),
                (0.8, -1.3246062380656876, -0.5938570631107012, -0.8033936742201454,
                 1.426501502134397, 0.8613441902932851, 2.978086185848005)),
            (.splitLogistic(leftScale: 0.8, rightScale: 1.7), (0.8, -1.664297802098739, -0.7400055970317693,
                 -0.6483865432913627, 2.145810911164849, 1.2476649250079015, 5.5823460850263285)),
            (.asymmetricLaplace(leftScale: 0.8, rightScale: 1.7), (0.8, -1.3868789671682729, -0.5529533576154733,
                 -0.8562507161061023, 1.391127549973718, 0.8999999999999998, 3.5300000000000002)),
            (.twoPiecePower(leftShape: 1.2, rightShape: 2.4, leftScale: 0.8, rightScale: 1.7),
                (0.8, -0.9789724435437586, -0.3992444378078854, -1.1111709371073968,
                 0.8792441879368176, 0.38847814166758, 0.9212773294321662)),
            (.slash(shape: 4), (0.8, -1.3682931692955604, -0.3048466893431539, -1.3365004795995106,
                                 0.6590836661487949, 0, 2)),
            (.tukeyGH(g: 0.4, h: 0.19), (1.0019213237518205, -1.7187358760718692, -0.23807370162332808,
                -1.5518513191877767, 0.598899064159802, 0.2883537539328308, 3.0924546637671337))
        ]
        for (law,row) in rows { try compareLaw(law, row) }
    }

    @Test("非法形狀、位置與尺度在每個入口都會擲錯")
    func invalidParameters() {
        let invalid: [RealDistribution] = [
            .gumbelMax(scale: 0), .gumbelMin(location: .infinity), .generalizedExtremeValue(shape: .nan),
            .generalizedNormal(shape: 0), .hyperbolicSecant(scale: .infinity), .skewNormal(shape: .nan),
            .exGaussian(rate: 0), .johnsonSU(gamma: .nan, delta: 1), .tukeyLambda(shape: .infinity),
            .moyal(scale: -2), .logGamma(shape: -1), .doubleGamma(shape: .nan), .doubleWeibull(shape: 0),
            .skewT(degreesOfFreedom: -3, shape: 1), .sinhArcsinh(skewness: 2, tailweight: -0.1),
            .logitBeta(alpha: 2, beta: 0), .splitNormal(leftScale: -2, rightScale: 3),
            .splitStudentT(degreesOfFreedom: 0, leftScale: 2, rightScale: 1),
            .splitLogistic(leftScale: 1, rightScale: .nan), .asymmetricLaplace(leftScale: 1, rightScale: 0),
            .twoPiecePower(leftShape: -1, rightShape: 2, leftScale: 1, rightScale: 1),
            .jonesFaddyT(alpha: 0,beta: 5), .generalizedT(power: .nan,shape: 3),
            .normalLaplace(leftRate: 0,rightRate: 1), .slash(shape: 0), .tukeyGH(g: 1, h: -0.1)
        ]
        for law in invalid { checkInvalidLaw(law) }
    }
}
