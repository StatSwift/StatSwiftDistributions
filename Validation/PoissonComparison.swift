import Foundation
import StatSwiftDistributions

// 每一組種子依序使用相同的輸入。分開量測建表時間，並保留完整亂數消耗供核對。
struct Measurement: Encodable {
    let rate: Double
    let seed: UInt64
    let draws: Int
    let prepared: Bool
    let setupNanoseconds: UInt64
    let totalNanoseconds: UInt64
    let sampleMean: Double
    let sampleVariance: Double
    let meanMCSE: Double
    let exactMatch: Bool
}

func run(rate: Double, seed: UInt64, n: Int, prepared: Bool) throws -> ([Int],UInt64,UInt64,UInt64,Double,Double) {
    let start = DispatchTime.now().uptimeNanoseconds
    var rng = SimulationRNG(seed:seed)
    let table = prepared ? try PoissonInversionTable(rate:rate) : nil
    let setup = DispatchTime.now().uptimeNanoseconds-start
    var x = [Int]()
    x.reserveCapacity(n)
    var sum = 0.0, square = 0.0
    for i in 1...n {
        let y: Int
        if let table { y = table.sample(using:&rng) }
        else { y = try rng.poisson(rate:rate,method:.inversion) }
        x.append(y)
        let d = Double(y)-sum
        sum += d/Double(i)
        square = square.addingProduct(d,Double(y)-sum)
    }
    let variance = square/Double(n-1)
    let next = rng.next()
    guard sum.isFinite, variance.isFinite, variance >= 0 else { throw SimulationError.numericalOverflow }
    let elapsed = DispatchTime.now().uptimeNanoseconds-start
    return (x,next,setup,elapsed,sum,variance)
}

let encoder = JSONEncoder()
encoder.outputFormatting = [.sortedKeys]
let rate = 18.69
for j in 0...12 {
    let n = j == 0 ? 1000 : 65_000
    let seed = UInt64(565+j)
    let firstTable = j.isMultiple(of:2)
    let first = try run(rate:rate,seed:seed,n:n,prepared:firstTable)
    let second = try run(rate:rate,seed:seed,n:n,prepared:!firstTable)
    let match = first.0==second.0 && first.1==second.1 && first.4==second.4 && first.5==second.5
    if j > 0 {
        for (mode,result) in [(firstTable,first),(!firstTable,second)] {
            let row = Measurement(rate:rate,seed:seed,draws:n,prepared:mode,setupNanoseconds:result.2,
                                  totalNanoseconds:result.3,sampleMean:result.4,sampleVariance:result.5,
                                  meanMCSE:sqrt(result.5/Double(n)),exactMatch:match)
            print(String(decoding:try encoder.encode(row),as:UTF8.self))
        }
    }
    if !match { exit(1) }
}
