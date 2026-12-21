import Testing
import StatSwiftDistributions

@Test("預先建表、逐次反演與獨立分位數有相同的均勻亂數消耗")
func preparedPoisson() throws {
    for rate in [0.0,0.001,1,4.5,18.69,24,100.5,1_000] {
        let table = try PoissonInversionTable(rate:rate)
        let d = CountDistribution.poisson(rate:rate)
        var a = SimulationRNG(seed:5922), b = a, c = a
        var exact = true
        for i in 0..<512 {
            let x = table.sample(using:&a)
            let y = try b.poisson(rate:rate,method:.inversion)
            let u = rate == 0 ? 0.5 : c.uniform()
            if x != y || !table.retainedRange.contains(x) { exact = false }
            if i < 48 { #expect(try d.quantile(u)==x) }
        }
        #expect(exact)
        let next = a.next()
        #expect(b.next()==next && c.next()==next)
    }
}

@Test("卜瓦松反演表的零率、支撐範圍、參數與計算上限")
func poissonTableBoundaries() throws {
    let zero = try PoissonInversionTable(rate:0)
    #expect(zero.retainedRange == 0...0)
    let near = try PoissonInversionTable(rate:1_000)
    #expect(near.retainedRange.lowerBound > 0)
    #expect(near.retainedRange.contains(1_000))
    #expect(throws: SimulationError.invalidRate) { try PoissonInversionTable(rate:-1) }
    #expect(throws: RandomGenerationError.invalidAttemptLimit) {
        try PoissonInversionTable(rate:1,maximumTerms:0)
    }
    #expect(throws: RandomGenerationError.attemptLimitExceeded(2)) {
        try PoissonInversionTable(rate:100,maximumTerms:2)
    }
    #expect(throws: RandomGenerationError.unsupportedMagnitude) {
        try PoissonInversionTable(rate:1e20)
    }
}
