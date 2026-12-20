import Foundation
import StatSwiftDistributions
import Testing

@Suite("正值與壽命分配的數值邊界")
struct PositiveBoundaryTests {
    typealias P = PositiveDistribution
    typealias L = LifetimeDistribution

    @Test("超出可表示範圍或迭代預算時明確擲錯")
    func numericalLimits() throws {
        let large = P.rice(noncentrality: 1e200, scale: 1e-200)
        let long = L.hypoexponential(rates: (1...150).map(Double.init))
        #expect(throws: ProbabilityError.self) { try large.tails(at: 1) }
        #expect(throws: ProbabilityError.self) { try large.moments() }
        #expect(throws: ProbabilityError.didNotConverge("串聯指數的卜瓦松級數")) {
            try long.logDensity(at: 1e10)
        }
        var rng = SimulationRNG(seed: 501)
        #expect(try large.sample(using: &rng).isFinite)
        #expect(try long.sample(using: &rng).isFinite)
        #expect(throws: ProbabilityError.self) {
            try P.halfCauchy().quantile(.leastNonzeroMagnitude, upperTail: true)
        }
        #expect(throws: ProbabilityError.self) {
            try P.betaPrime(alpha: 0.1, beta: 2).quantile(1e-100)
        }
    }

    @Test("尺度很大時，仍保留相鄰觀測與分界點的對數比")
    func neighboringValues() throws {
        let scale = 1e100, shape = 1e16
        let law = P.doublePareto(upperShape: shape, lowerShape: shape, scale: scale)
        let delta = log1p((scale.nextUp - scale) / scale)
        let tail = try law.tails(at: scale.nextUp).logUpper
        #expect(abs(tail + log(2.0) + shape * delta) < 1e-12)
        #expect(try law.quantile(0.5) == scale)
        #expect(try law.quantile(exp(tail), upperTail: true) == scale.nextUp)
    }

    @Test("所有入口皆先檢查分配參數，失敗時保留亂數狀態")
    func invalidParameters() throws {
        let invalid: [any ContinuousLaw] = [
            P.hoyt(shape: -1), P.hoyt(shape: 1.1), P.hoyt(shape: 0.5, spread: 0),
            P.powerLogNormal(power: 0), P.powerLogNormal(power: 1, logMean: .infinity),
            P.powerLogNormal(power: 1, logSD: 0), L.hypoexponential(rates: []),
            L.hypoexponential(rates: [1, 2, 0]), L.hypoexponential(rates: [.nan]),
            P.rayleigh(scale: 0), P.chi(degreesOfFreedom: 0), P.maxwell(scale: .infinity),
            P.rice(noncentrality: -1), P.noncentralChi(degreesOfFreedom: -1, noncentrality: 1),
            P.noncentralChi(degreesOfFreedom: 1, noncentrality: .nan),
            P.nakagami(shape: 0.49), P.nakagami(shape: 1, spread: 0),
            P.generalizedGamma(shape: 0, power: 1), P.inverseGeneralizedGamma(shape: 1, power: -1),
            P.inverseChiSquare(degreesOfFreedom: -1), P.halfGeneralizedNormal(shape: -1),
            P.halfNormal(scale: -1), P.halfStudentT(degreesOfFreedom: -1), P.halfCauchy(scale: .nan),
            P.halfLogistic(scale: -.infinity), P.foldedNormal(mean: .nan), P.foldedNormal(mean: 0, sd: 0),
            P.foldedCauchy(location: .infinity), P.levy(scale: -1), P.betaPrime(alpha: 0, beta: 1),
            P.generalizedBetaPrime(alpha: 1, beta: 1, power: 0), P.logLogistic(shape: -1),
            P.burrXII(shape: 1, tail: .infinity), P.dagum(shape: 2, power: 0),
            P.doublePareto(upperShape: -1, lowerShape: 1),
            P.doubleParetoLogNormal(logMean: .nan, logSD: 1, upperShape: 2, lowerShape: 1),
            P.doubleParetoLogNormal(logMean: 0, logSD: 0, upperShape: 2, lowerShape: 1),
            P.inverseGaussian(mean: 0, shape: 1), P.reciprocalInverseGaussian(mean: 1, shape: 0),
            P.generalizedInverseGaussian(order: .infinity, concentration: 1),
            P.generalizedInverseGaussian(order: 1, concentration: 0),
            L.lomax(shape: -1), L.generalizedPareto(shape: .nan), L.generalizedPareto(shape: 0, scale: 0),
            L.frechet(shape: 0), L.birnbaumSaunders(shape: .nan),
            L.gompertz(rate: 0, growth: 1), L.gompertz(rate: 1, growth: -1),
            L.gompertzMakeham(rate: 1, growth: 1, constant: -1),
            L.gompertzMakeham(rate: 0, growth: 1, constant: 0),
            L.linearFailureRate(rate: 0, slope: 0), L.linearFailureRate(rate: 1, slope: -1),
            L.generalizedExponential(rate: 1, increment: 1, speed: -1),
            L.generalizedExponential(rate: 0, increment: 1, speed: 0),
            L.exponentiatedWeibull(shape: 1, power: -1), L.chen(shape: -1, rate: 1),
            L.lindley(rate: 0), L.powerLindley(shape: 1, rate: 0)
        ]
        var rng = SimulationRNG(seed: 102), control = rng
        for law in invalid {
            #expect(throws: ProbabilityError.self) { try law.tails(at: -.infinity) }
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: -1) }
            #expect(throws: ProbabilityError.self) { try law.moments() }
            #expect(throws: ProbabilityError.self) { try law.quantile(0) }
            #expect(throws: ProbabilityError.self) { try law.sample(using: &rng) }
        }
        #expect(rng.next() == control.next())
    }

    @Test("有限支撐集的兩端採單側密度極限")
    func finiteSupport() throws {
        for (shape, density) in [(-0.25, 0.0), (-1, 0.5), (-2, Double.infinity)] {
            let law = L.generalizedPareto(shape: shape, scale: 2)
            let endpoint = -2 / shape
            #expect(try law.quantile(1) == endpoint)
            #expect(try law.quantile(0, upperTail: true) == endpoint)
            #expect(try law.density(at: endpoint) == density)
            #expect(try law.density(at: endpoint.nextUp) == 0)
            #expect(try law.cdf(endpoint.nextUp) == 1)
            #expect(try law.tails(at: endpoint.nextDown).logUpper.isFinite)
            #expect(try law.density(at: 0) == 0.5)
        }
    }

    @Test("左端單側極限可為零、有限正數或無窮大")
    func origin() throws {
        let zero: [any ContinuousLaw] = [
            P.kolmogorov, P.hoyt(shape: 0.1), P.powerLogNormal(power: 0.2), L.hypoexponential(rates: [1, 2]),
            P.rayleigh(), P.chi(degreesOfFreedom: 1.5), P.maxwell(), P.rice(noncentrality: 2),
            P.nakagami(shape: 2), P.generalizedGamma(shape: 3, power: 0.6),
            P.inverseGeneralizedGamma(shape: 0.3, power: 1), P.inverseChiSquare(degreesOfFreedom: 1),
            P.inverseGaussian(mean: 2, shape: 1), P.reciprocalInverseGaussian(mean: 2, shape: 1),
            P.generalizedInverseGaussian(order: 0, concentration: 0.1), P.levy(), P.betaPrime(alpha: 2, beta: 1),
            P.doublePareto(upperShape: 0.7, lowerShape: 2), L.birnbaumSaunders(shape: 1), L.frechet(shape: 1),
            L.linearFailureRate(rate: 0, slope: 1), L.generalizedExponential(rate: 0, increment: 1, speed: 1)
        ]
        let infinite: [any ContinuousLaw] = [
            P.chi(degreesOfFreedom: 0.5), P.noncentralChi(degreesOfFreedom: 0.7, noncentrality: 2),
            P.betaPrime(alpha: 0.7, beta: 1), P.generalizedGamma(shape: 1.25, power: 0.7),
            P.dagum(shape: 0.5, power: 1.2), P.burrXII(shape: 0.15, tail: 2),
            P.doubleParetoLogNormal(logMean: 1, logSD: 1, upperShape: 2, lowerShape: 0.8),
            L.exponentiatedWeibull(shape: 1, power: 0.8), L.chen(shape: 0.5, rate: 1),
            L.powerLindley(shape: 0.8, rate: 1)
        ]
        let finite: [(any ContinuousLaw, Double)] = [
            (P.hoyt(shape: 0), sqrt(2 / Double.pi)), (L.hypoexponential(rates: [3]), 3),
            (P.nakagami(shape: 0.5, spread: 4), 1 / sqrt(2 * Double.pi)),
            (P.noncentralChi(degreesOfFreedom: 1, noncentrality: 2), sqrt(2 / Double.pi) * exp(-2)),
            (P.halfNormal(), sqrt(2 / Double.pi)), (P.halfStudentT(degreesOfFreedom: 1), 2 / .pi),
            (P.halfGeneralizedNormal(shape: 2), 2 / sqrt(Double.pi)),
            (P.halfCauchy(scale: 2), 1 / .pi), (P.halfLogistic(), 0.5),
            (P.foldedNormal(mean: 1), sqrt(2 / Double.pi) * exp(-0.5)), (P.foldedCauchy(location: 1), 1 / .pi),
            (P.generalizedGamma(shape: 2, power: 0.5), 0.5), (P.betaPrime(alpha: 1, beta: 3), 3),
            (P.generalizedBetaPrime(alpha: 2, beta: 2, power: 0.5), 3),
            (P.dagum(shape: 2, power: 0.5), 1), (P.logLogistic(shape: 1), 1),
            (P.doublePareto(upperShape: 2, lowerShape: 1), 2.0 / 3),
            (P.doubleParetoLogNormal(logMean: 0, logSD: 1, upperShape: 2, lowerShape: 1), exp(0.5) * 2 / 3),
            (L.lomax(shape: 3, scale: 2), 1.5), (L.gompertz(rate: 1, growth: 0), 1),
            (L.gompertzMakeham(rate: 0.25, growth: 2, constant: 1), 1.25),
            (L.exponentiatedWeibull(shape: 2, power: 0.5, scale: 2), 0.5),
            (L.chen(shape: 1, rate: 3), 3), (L.lindley(rate: 2), 4.0 / 3)
        ]
        for law in zero { #expect(try law.logDensity(at: 0) == -.infinity, "\(law)") }
        for law in infinite { #expect(try law.logDensity(at: 0) == .infinity, "\(law)") }
        for (law, value) in finite { #expect(abs(try law.density(at: 0) - value) < 1e-13, "\(law)") }
    }

    @Test("平均數與變異數各自依尾指數判定是否存在")
    func momentThresholds() throws {
        for shape in [0.8, 1, 1.5, 2, 2.1] {
            let laws: [any ContinuousLaw] = [
                P.halfStudentT(degreesOfFreedom: shape), P.betaPrime(alpha: 1.25, beta: shape),
                P.generalizedBetaPrime(alpha: 2, beta: 0.5 * shape, power: 2),
                P.inverseChiSquare(degreesOfFreedom: 2 * shape),
                P.inverseGeneralizedGamma(shape: 0.5 * shape, power: 2),
                P.logLogistic(shape: shape), P.burrXII(shape: 2, tail: shape / 2),
                P.dagum(shape: shape, power: 2), P.doublePareto(upperShape: shape, lowerShape: 0.2),
                P.doubleParetoLogNormal(logMean: 1, logSD: 0.7, upperShape: shape, lowerShape: 1),
                L.generalizedPareto(shape: 1 / shape), L.lomax(shape: shape), L.frechet(shape: shape)
            ]
            for law in laws {
                let moments = try law.moments()
                #expect((moments.mean != nil) == (shape > 1), "\(law)")
                #expect((moments.variance != nil) == (shape > 2), "\(law)")
            }
        }
    }

    @Test("等價參數與斜率趨近零的極限")
    func limitingCases() throws {
        let exponential = ContinuousDistribution.exponential(rate: 0.5)
        let laws: [any ContinuousLaw] = [
            L.gompertz(rate: 0.5, growth: 0), L.gompertz(rate: 0.5, growth: 1e-25),
            L.gompertzMakeham(rate: 0.2, growth: 1e-25, constant: 0.3),
            L.gompertzMakeham(rate: 0, growth: 20, constant: 0.5),
            L.linearFailureRate(rate: 0.5, slope: 1e-25),
            L.generalizedExponential(rate: 0.5, increment: 1, speed: 1e-25),
            L.generalizedPareto(shape: -1e-25, scale: 2), L.generalizedPareto(shape: 1e-25, scale: 2),
            L.generalizedPareto(shape: 0, scale: 2), L.exponentiatedWeibull(shape: 1, power: 1, scale: 2)
        ]
        for law in laws {
            let moments = try law.moments()
            #expect(abs((moments.mean ?? 0) - 2) < 5e-12, "\(law)")
            #expect(abs((moments.variance ?? 0) - 4) < 5e-11, "\(law)")
            for x in [1e-280, 0.01, 2, 1_800] {
                let tails = try law.tails(at: x), target = try exponential.tails(at: x)
                #expect(abs(tails.logLower - target.logLower) < 2e-11, "\(law), \(x)")
                #expect(abs(tails.logUpper - target.logUpper) < 2e-11, "\(law), \(x)")
                #expect(abs(try law.logDensity(at: x) - exponential.logDensity(at: x)) < 2e-11, "\(law)")
            }
        }
    }

    @Test("極端尾機率與 mpmath 100 位數對照")
    func extremeLogs() throws {
        let dpln = P.doubleParetoLogNormal(logMean: 0.2, logSD: 0.6, upperShape: 4.5, lowerShape: 1.7)
        let rows: [(any ContinuousLaw, Double, Bool, Double)] = [
            (P.kolmogorov, 26, true, log(2.0) - 1352),
            (P.kolmogorov, 0.02, false, log(sqrt(2 * Double.pi) / 0.02) - Double.pi * .pi / (8 * 0.02 * 0.02)),
            (P.hoyt(shape: 0.5), 1e-200, false, log(1.25) - 400 * log(10.0)),
            (P.powerLogNormal(power: 2), exp(-44), false, -972.7036440307367 + log(2.0)),
            (L.hypoexponential(rates: [1, 2, 3]), 1e-200, false, -600 * log(10.0)),
            (L.hypoexponential(rates: [1, 2, 3]), 1_500, true, log(3.0) - 1_500),
            (P.inverseGaussian(mean: 1, shape: 2), 2_400, true, -2410.2482420056305),
            (P.inverseGaussian(mean: 5, shape: 2), 1e-5, false, -100005.92883307534),
            (P.inverseGaussian(mean: 1e50, shape: 1), 1e75, true, -86.57273233992184),
            (P.inverseGaussian(mean: 1e120, shape: 1), 1e80, true, -92.32919507240655),
            (P.foldedNormal(mean: 36), 1e-80, false, -832.4325987921684),
            (P.foldedNormal(mean: 36), 0.005, false, -653.5187187238289),
            (dpln, 1e-200, false, -783.0192035132503), (dpln, 1e150, true, -1550.9938588119697),
            (P.rice(noncentrality: 2), 1e-200, false, -2 - log(2.0) - 400 * log(10.0)),
            (P.rayleigh(), 1e-200, false, -log(2.0) - 400 * log(10.0)),
            (P.halfCauchy(scale: 1e-150), 1e250, true, log(2 / Double.pi) - 400 * log(10.0)),
            (P.foldedCauchy(location: 0, scale: 1e-150), 1e250, true, log(2 / Double.pi) - 400 * log(10.0)),
            (L.exponentiatedWeibull(shape: 2, power: 3), 40, true, log(3.0) - 1_600),
            (L.frechet(shape: 3), 1e230, true, -690 * log(10.0)),
            (L.gompertz(rate: 1e-300, growth: 1e-40), 1e-200, false, -500 * log(10.0))
        ]
        for (law, x, upper, reference) in rows {
            let tails = try law.tails(at: x)
            let actual = upper ? tails.logUpper : tails.logLower
            #expect(abs(actual - reference) < 5e-13 * abs(reference), "\(law), \(x), \(actual)")
        }
    }
}
