import Foundation
import StatSwiftDistributions
import Testing

@Suite("布朗橋檢定統計量的極限分配")
struct BridgeStatisticTests {
    typealias Law = TestStatisticDistribution

    @Test("mpmath 以 de Hoog 法反演伽瑪乘積，獨立計算 Cramér–von Mises 和 Anderson–Darling")
    func quadratic() throws {
        let rows: [(Law, Double, Double, Double, Double)] = [
            (.cramerVonMisesLimit, 0.02, -0.06807931169808705, -5.808938244075343, -0.0030051251705405767),
            (.cramerVonMisesLimit, 0.1, 1.5897872862820736, -0.8791718375501636, -0.5363597997599196),
            (.cramerVonMisesLimit, 0.125, 1.3533421664336957, -0.6455016586578696, -0.7431768664949352),
            (.cramerVonMisesLimit, 0.15, 1.1141850791631045, -0.49360091768523556, -0.9426971938868067),
            (.cramerVonMisesLimit, 4, -19.850331501732755, -4.734453033396124e-10, -21.470984725861822),
            (.cramerVonMisesLimit, 180, -890.2882984180756, 0, -891.8851733518862),
            (.andersonDarlingLimit, 0.09, -6.810236237006173, -11.7997858320286, -7.506193494543208e-6),
            (.andersonDarlingLimit, 0.6, -0.055879064162215966, -1.044111704946638, -0.4338713176479446),
            (.andersonDarlingLimit, 1, -0.6444919413696673, -0.4420253736066991, -1.0292727922632634),
            (.andersonDarlingLimit, 1.01, -0.660658573025471, -0.4339565374843015, -1.0439548449644088),
            (.andersonDarlingLimit, 2.5, -2.8163660201929802, -0.05081039455625969, -3.0049519569972834),
            (.andersonDarlingLimit, 1_100, -1_103.5243136242717, 0, -1_103.5247679065334)
        ]
        for (law, x, d, l, u) in rows {
            let value = try law.logDensity(at: x)
            let t = try law.tails(at: x)
            #expect(abs(value - d) < 3e-12, "\(law), \(x)")
            #expect(abs(t.logLower - l) < 3e-12)
            #expect(abs(t.logUpper - u) < 3e-12)
        }
    }

    @Test("mpmath 的 Jacobi θ 函數及其導數核對 Kuiper 和 Watson U²")
    func circular() throws {
        let rows: [(Law, Double, Double, Double, Double)] = [
            (.kuiperLimit, 0.2, -108.22780252416955, -115.3333429714112, -8.153903513376108e-51),
            (.kuiperLimit, 1, 0.2007105265488752, -1.7264024076938253, -0.1959216469625249),
            (.kuiperLimit, 1.2, 0.4021180532532417, -0.7653752123109018, -0.6257864544166296),
            (.kuiperLimit, 1.5, -0.22330372033885393, -0.19570472608152833, -1.7274052798322011),
            (.kuiperLimit, 5, -41.73640956738268, -3.818924698968557e-20, -44.711732969305465),
            (.watsonU2Limit, 0.002, -49.27674481996635, -59.61848730343363, -1.2823894742301214e-26),
            (.watsonU2Limit, 0.06, 2.370524384501752, -0.9024192698205591, -0.5201813303459259),
            (.watsonU2Limit, 0.08, 2.0609738041343605, -0.5254233038443715, -0.8947861461300578),
            (.watsonU2Limit, 0.19, -0.07474749999400665, -0.04815478802197475, -3.057315481700701),
            (.watsonU2Limit, 1, -16.063454669360026, -5.350575996462811e-9, -19.046061621618772)
        ]
        for (law, x, d, l, u) in rows {
            let value = try law.logDensity(at: x)
            let t = try law.tails(at: x)
            #expect(abs(value - d) < 2e-12)
            #expect(abs(t.logLower - l) < 2e-12)
            #expect(abs(t.logUpper - u) < 2e-12)
        }
    }

    @Test("動差、百分之五臨界值、極端尾端與固定種子的逆轉換抽樣")
    func momentsQuantilesAndSamples() throws {
        let rows: [(Law, Double, Double, Double)] = [
            (.cramerVonMisesLimit, 1.0 / 6, 1.0 / 45, 0.46136129360587593),
            (.andersonDarlingLimit, 1, 0.5797362673929057, 2.4923671600494096),
            (.kuiperLimit, 1.2533141373155003, 0.07413774005332982, 1.7472599458506268),
            (.watsonU2Limit, 1.0 / 12, 1.0 / 360, 0.18688002468733033)
        ]
        for (law, mean, variance, q95) in rows {
            let moments = try law.moments()
            let m = try #require(moments.mean)
            let v = try #require(moments.variance)
            let q = try law.quantile(0.05, upperTail: true)
            #expect(abs(m - mean) < 2e-15)
            #expect(abs(v - variance) < 2e-15)
            #expect(abs(q - q95) < 2e-12)
            let left = try law.quantile(1e-270)
            let right = try law.quantile(1e-270, upperTail: true)
            let l = try law.tails(at: left)
            let r = try law.tails(at: right)
            #expect(abs(l.logLower - log(1e-270)) < 2e-10)
            #expect(abs(r.logUpper - log(1e-270)) < 2e-10)
            var first = SimulationRNG(seed: 370), second = first
            let xs = try law.sample(count: 8, using: &first)
            for x in xs {
                let p = try law.cdf(x)
                #expect(abs(p - second.uniform()) < 1e-12)
            }
        }
    }

    @Test("非負支撐集和無效輸入")
    func boundaries() throws {
        for law in [Law.cramerVonMisesLimit, .andersonDarlingLimit, .watsonU2Limit, .kuiperLimit] {
            #expect(try law.cdf(0) == 0)
            #expect(try law.cdf(.infinity) == 1)
            #expect(try law.logDensity(at: -1) == -.infinity)
            #expect(try law.logDensity(at: 0) == -.infinity)
            #expect(try law.logDensity(at: .infinity) == -.infinity)
            #expect(try law.quantile(0) == 0)
            #expect(try law.quantile(1) == .infinity)
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: .nan) }
            #expect(throws: ProbabilityError.self) { try law.tails(at: .nan) }
            #expect(throws: ProbabilityError.self) { try law.quantile(1.1) }
        }
    }
}
