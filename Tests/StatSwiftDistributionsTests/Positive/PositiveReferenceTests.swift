import Foundation
import StatSwiftDistributions
import Testing

/// 各列為 x = 1.35 的對數密度、對數下尾、對數上尾，再接上尾 0.27 的分位數、平均數及變異數。
private struct PositiveReference: Sendable {
    let law: any ContinuousLaw
    let density, lower, upper, quantile: Double
    let mean, variance: Double?

    init(_ law: any ContinuousLaw, _ density: Double, _ lower: Double, _ upper: Double,
         _ quantile: Double, _ mean: Double?, _ variance: Double?) {
        self.law = law
        self.density = density
        self.lower = lower
        self.upper = upper
        self.quantile = quantile
        self.mean = mean
        self.variance = variance
    }

    static let cases: [PositiveReference] = [
        .init(PositiveDistribution.kolmogorov,
              -1.26552516189226, -0.05365596599895136, -2.9518706429693973,
              0.9999996937143585, 0.8687311606361591, 0.0677732039638651),
        .init(PositiveDistribution.hoyt(shape: 0.36, spread: 2.8),
              -0.8382659276951955, -0.5939593071374702, -0.8032676108355905,
              1.8410634054036232, 1.4171697688264773, 0.7916298463243088),
        .init(PositiveDistribution.powerLogNormal(power: 1.6, logMean: -0.3, logSD: 0.7),
              -1.7387218227775, -0.07635053232732021, -2.610352661281175,
              0.8216908728536713, 0.6756006440765225, 0.19585201232057725),
        .init(LifetimeDistribution.hypoexponential(rates: [1.1, 2, 0.75, 1.1]),
              -1.9291327310006146, -2.654940582775603, -0.07289656931518938,
              4.5347870706033815, 3.6515151515151514, 3.6806703397612486),
        .init(PositiveDistribution.rayleigh(scale: 1.7),
              -1.0764633283591238, -1.3077110800888987, -0.31531141868512114,
              2.750990110761241, 2.1306340334363503, 1.2403986155627489),
        .init(PositiveDistribution.chi(degreesOfFreedom: 3.7, scale: 1.2),
              -1.0303711509780151, -1.8044256002446277, -0.1798074691259644,
              2.6295686795739504, 2.159080971917727, 0.6663693567028023),
        .init(PositiveDistribution.maxwell(scale: 0.9),
              -0.43450062077057244, -0.7384943765765833, -0.6497674559139921,
              1.7823857454432428, 1.4361922094451578, 0.36735193752903633),
        .init(PositiveDistribution.rice(noncentrality: 2.6, scale: 1.3),
              -2.797922903893605, -3.509006178805333, -0.0303835829147739,
              4.399419711517852, 3.642728558846537, 1.5349286465638379),
        .init(PositiveDistribution.noncentralChi(degreesOfFreedom: 3.7, noncentrality: 1.6, scale: 0.8),
              -0.7447123755311089, -1.5249775330794118, -0.2454223231262881,
              2.282827433416213, 1.8893940960771214, 0.4365899497089183),
        .init(PositiveDistribution.nakagami(shape: 1.4, spread: 3.4),
              -0.6397172883289267, -1.0361093749703327, -0.4382453372548917,
              2.1100270272490884, 1.6892425543084955, 0.5464595927133099),
        .init(PositiveDistribution.generalizedGamma(shape: 2.1, power: 0.75, scale: 1.8),
              -1.8922511164258156, -1.7685001007260808, -0.18703906216076954,
              6.7989762178702176, 5.314921717251575, 24.360906627256036),
        .init(PositiveDistribution.inverseGeneralizedGamma(shape: 2.1, power: 1.4, scale: 1.8),
              -0.6592249952936405, -0.5276248260996408, -0.8916095106859748,
              1.690594281204351, 1.5276308118717823, 1.8327058204762985),
        .init(PositiveDistribution.inverseChiSquare(degreesOfFreedom: 8.3, scale: 4.2),
              -2.0053802547291064, -0.06321115473366426, -2.7927135919428934,
              0.7626564894726173, 0.6666666666666666, 0.20671834625322988),
        .init(PositiveDistribution.halfGeneralizedNormal(shape: 1.8, scale: 0.85),
              -2.019715946956418, -0.03843838093134459, -3.2778564434822726,
              0.6916545458518497, 0.5028502788304174, 0.15460514834721378),
        .init(PositiveDistribution.halfNormal(scale: 2.35),
              -1.2452134712036922, -0.8339071307998979, -0.5697778373031268,
              2.5921970070690534, 1.8750287178867338, 2.006767307100032),
        .init(PositiveDistribution.halfStudentT(degreesOfFreedom: 3.6, scale: 1.4),
              -1.1593184956012004, -0.5027097900953146, -0.9285893350924278,
              1.822650482618858, 1.4440956528087374, 2.324587745538906),
        .init(PositiveDistribution.halfCauchy(scale: 1.4),
              -1.4454956353486161, -0.7165665450284, -0.6702637553020839,
              3.1006562969387055, nil, nil),
        .init(PositiveDistribution.halfLogistic(scale: 1.5),
              -1.2946256770123947, -0.8629893176408102, -0.5480066941721424,
              2.786182092740175, 2.0794415416798357, 3.0781261755532063),
        .init(PositiveDistribution.foldedNormal(mean: -1.25, sd: 2.6),
              -1.400833328679442, -1.030902526318629, -0.4411206246216359,
              3.200781601920848, 2.3097354538464088, 2.9876221332449235),
        .init(PositiveDistribution.foldedCauchy(location: -1.2, scale: 1.8),
              -1.4506008529262053, -1.1062069095567506, -0.40168931807126856,
              4.269877191199991, nil, nil),
        .init(PositiveDistribution.levy(scale: 1.25),
              -1.7204866091860378, -1.0908708913020386, -0.4093583968584314,
              10.49435705018734, nil, nil),
        .init(PositiveDistribution.betaPrime(alpha: 0.62, beta: 2.8, scale: 3.2),
              -1.8100035751124741, -0.2560197113101048, -1.4877810988431635,
              1.1129759905232972, 1.1022222222222227, 5.927506172839511),
        .init(PositiveDistribution.generalizedBetaPrime(alpha: 1.2, beta: 3.1, power: 1.5, scale: 1.8),
              -1.085527339526139, -0.30720643580405393, -1.3299093091997223,
              1.333886436090693, 1.0770447568501238, 0.85734291179282),
        .init(PositiveDistribution.logLogistic(shape: 3.6, scale: 2.7),
              -1.6729901347494718, -2.5745746188885, -0.07924476887269702,
              3.559200075283191, 3.07579346258164, 3.45922455138736),
        .init(PositiveDistribution.burrXII(shape: 2.1, tail: 1.8, scale: 1.9),
              -0.8006517882047095, -0.6715306095468927, -0.7152413712232816,
              1.9619565153627678, 1.6155399493745919, 1.6277917399643305),
        .init(PositiveDistribution.dagum(shape: 3.1, power: 2.3, scale: 0.65),
              -0.9273052505218747, -0.2270452778286956, -1.5939814821859641,
              1.207451902264977, 1.0818459587928018, 0.5588771034190453),
        .init(PositiveDistribution.doublePareto(upperShape: 4.5, lowerShape: 1.7, scale: 1.6),
              -0.37877659921511553, -0.6093002578269475, -0.7846731862132431,
              1.6054893163739616, 1.2952380952380953, 0.43954746583318016),
        .init(PositiveDistribution.doubleParetoLogNormal(logMean: 0.2, logSD: 0.6, upperShape: 4.5, lowerShape: 1.7),
              -1.0773574631176293, -0.3584710885699124, -1.1997943038639727,
              1.4471938026736872, 1.183754191446753, 1.1334432742529428),
        .init(PositiveDistribution.inverseGaussian(mean: 2.7, shape: 4.2),
              -1.0404420481244074, -1.2715771667067874, -0.3290445638318352,
              3.257913984406416, 2.7, 4.686428571428573),
        .init(PositiveDistribution.reciprocalInverseGaussian(mean: 2.7, shape: 4.2),
              -1.8442751176158472, -0.07154693764881996, -2.6729617617954737,
              0.7571761871891111, 0.6084656084656084, 0.20156210632401106),
        .init(PositiveDistribution.generalizedInverseGaussian(order: -1.4, concentration: 1.3, scale: 2.6),
              -0.9495174198885935, -0.5231903312310179, -0.89802569013067,
              1.7997133406474095, 1.5513431862493026, 1.8711852204790096),
        .init(LifetimeDistribution.lomax(shape: 3.5, scale: 2.8),
              -1.5475565754623093, -0.2907282167111036, -1.3772112097150706,
              1.2702916341194195, 1.1199999999999997, 2.926933333333333),
        .init(LifetimeDistribution.generalizedPareto(shape: -0.3, scale: 1.7),
              -1.1655692148537322, -0.5170281265755484, -0.9070585197022312,
              1.8407386392672729, 1.3076923076923075, 1.0687869822485205),
        .init(LifetimeDistribution.frechet(shape: 3.1, scale: 1.9),
              -0.9939851574728777, -2.8847054870520155, -0.05749272586425684,
              2.7587834397093567, 2.537058167108788, 2.6247041269855615),
        .init(LifetimeDistribution.birnbaumSaunders(shape: 0.7, scale: 1.6),
              -0.8882900019410883, -0.9063384522563346, -0.5175159328936442,
              2.449171933613633, 1.992, 2.0227199999999996),
        .init(LifetimeDistribution.gompertz(rate: 0.3, growth: 0.8),
              -0.8532276359755075, -0.6582979840520958, -0.7292548316495715,
              1.877748853409573, 1.3571301038354255, 0.6388204276307832),
        .init(LifetimeDistribution.gompertzMakeham(rate: 0.3, growth: 0.8, constant: 1.2),
              -1.6152518017890152, -0.10030692301866427, -2.349254831649571,
              0.8074283897129347, 0.5897975518120895, 0.2696731186039157),
        .init(LifetimeDistribution.linearFailureRate(rate: 0.25, slope: 1.8),
              -0.9919332054772351, -0.1489412226285637, -1.9777500000000006,
              1.0752383381506616, 0.8100173313616339, 0.22997821973776755),
        .init(LifetimeDistribution.generalizedExponential(rate: 0.45, increment: 0.73, speed: 1.3),
              -1.0761740757713385, -0.39082309904400586, -1.1285556052868868,
              1.5194714804537326, 1.1528824545821545, 0.9041914793033621),
        .init(LifetimeDistribution.exponentiatedWeibull(shape: 1.4, power: 2.3, scale: 1.6),
              -0.9450277473055204, -1.3943869470359578, -0.28499903199447585,
              2.6779677882089965, 2.146550000446251, 1.1631182370879802),
        .init(LifetimeDistribution.chen(shape: 0.85, rate: 1.6),
              -2.6627641170358225, -0.014870386888785588, -4.215809480550621,
              0.5460437394206795, 0.3896170561541448, 0.11439913883810207),
        .init(LifetimeDistribution.lindley(rate: 1.5),
              -1.275945187501759, -0.27300215979011855, -1.431673154722266,
              1.244769442690826, 0.9333333333333335, 0.7288888888888887),
        .init(LifetimeDistribution.powerLindley(shape: 1.3, rate: 1.5),
              -1.0616158471985766, -0.23034223768351392, -1.5811504504738918,
              1.1834374866413875, 0.8841454830819803, 0.40106775128879313),
    ]
}

@Suite("正值與壽命分配的數值、支撐集和抽樣")
struct PositiveReferenceTests {
    @Test("與 SciPy 1.17、變數變換及獨立數值積分對照")
    func references() throws {
        for row in PositiveReference.cases {
            let law = row.law, x = 1.35
            let tails = try law.tails(at: x)
            let moments = try law.moments()
            let quantile = try law.quantile(0.27, upperTail: true)
            #expect(abs(try law.logDensity(at: x) - row.density) < 5e-12, "\(law)")
            #expect(abs(tails.logLower - row.lower) < 5e-12, "\(law)")
            #expect(abs(tails.logUpper - row.upper) < 5e-12, "\(law)")
            #expect(abs(tails.lower + tails.upper - 1) < 2e-15, "\(law)")
            #expect(abs(quantile - row.quantile) < 2e-11, "\(law)")
            #expect(abs(try law.quantile(0.73) - quantile) < 2e-12, "\(law)")
            #expect(abs(try law.logLikelihood([x, x]) - 2 * row.density) < 1e-11, "\(law)")
            if let mean = row.mean {
                let actual = try #require(moments.mean)
                #expect(abs(actual / mean - 1) < 2e-11, "\(law)")
            } else { #expect(moments.mean == nil, "\(law)") }
            if let variance = row.variance {
                let actual = try #require(moments.variance)
                #expect(abs(actual / variance - 1) < 2e-10, "\(law)")
            } else { #expect(moments.variance == nil, "\(law)") }
        }
    }

    @Test("端點與越界觀測、無效機率、兩側極小機率")
    func supportAndTails() throws {
        for row in PositiveReference.cases {
            let law = row.law
            let endpoint = try law.quantile(1)
            #expect(try law.quantile(0, upperTail: true) == endpoint)
            #expect(try law.quantile(0) == 0)
            #expect(try law.quantile(1, upperTail: true) == 0)
            #expect(try law.logDensity(at: -1) == -.infinity)
            #expect(try law.density(at: .infinity) == 0)
            #expect(try law.cdf(0) == 0)
            #expect(try law.cdf(endpoint) == 1)
            #expect(try law.cdf(-.infinity) == 0)
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: .nan) }
            #expect(throws: ProbabilityError.self) { try law.tails(at: .nan) }
            for bad in [Double.nan, -0.01, 1.0001] {
                #expect(throws: ProbabilityError.self) { try law.quantile(bad) }
            }
            for upper in [false, true] {
                // 有限右端的分位數可能因捨入而恰好落在端點。
                let p = upper && endpoint.isFinite ? 1e-10 : 1e-90
                let x = try law.quantile(p, upperTail: upper)
                let tails = try law.tails(at: x)
                let actual = upper ? tails.logUpper : tails.logLower
                #expect(abs(actual - log(p)) < 5e-10, "\(law), \(upper), \(x), \(actual)")
            }
        }
    }

    @Test("同一種子重現樣本，三個分位點的經驗下尾與理論值一致")
    func samples() throws {
        for row in PositiveReference.cases {
            let law = row.law
            var a = SimulationRNG(seed: 48017), b = SimulationRNG(seed: 48017)
            let draws = try law.sample(count: 2_048, using: &a)
            let repeated = try law.sample(count: 32, using: &b)
            #expect(draws.prefix(32).elementsEqual(repeated), "\(law)")
            let endpoint = try law.quantile(1)
            #expect(draws.allSatisfy { $0.isFinite && $0 > 0 && $0 <= endpoint }, "\(law)")
            for p in [0.1, 0.5, 0.9] {
                let q = try law.quantile(p)
                let f = Double(draws.count { $0 <= q }) / Double(draws.count)
                #expect(abs(f - p) < 0.05, "\(law) 的 \(p) 分位數")
            }
        }
    }
}
