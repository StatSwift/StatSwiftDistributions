import Foundation
import StatSwiftDistributions

for df in [30.0, 1e6, 1e9, 1e12, 1e15, 1e18] {
    let law = ContinuousDistribution.studentT(degreesOfFreedom: df)
    for x in [0.1, 1.0, 1.7320507, 1.7320509, 1.96, 3.0, 8.0, 20.0, 40.0] {
        print("logTail", df, x, try law.tails(at: x).logUpper, separator: "\t")
    }
    print("quantile", df, 0.975, try law.quantile(0.975), separator: "\t")
}
