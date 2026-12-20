struct CompensatedSum {
    private(set) var high: Double
    private(set) var low = 0.0
    var value: Double { high + low }

    init(_ value: Double = 0) { high = value }

    mutating func add(_ x: Double) {
        let next = high + x
        low += abs(high) >= abs(x) ? (high - next) + x : (x - next) + high
        high = next
    }
}

func compensatedSum(_ values: some Sequence<Double>) -> Double {
    var total = CompensatedSum()
    for value in values { total.add(value) }
    return total.value
}
