import Foundation

/// 實數向量的聯合分配。密度的參考測度由個別分配指定。
public protocol VectorLaw: Sendable {
    func logDensity(at x: [Double]) throws -> Double
    func sample(using rng: inout SimulationRNG) throws -> [Double]
}

/// 非負整數向量的聯合分配。
public protocol IntegerVectorLaw: Sendable {
    func logProbability(of counts: [Int]) throws -> Double
    func sample(using rng: inout SimulationRNG) throws -> [Int]
}

/// 矩陣以 x[列][欄] 儲存。可直接查詢任兩元素的共變異數，避免建立四維陣列。
public protocol MatrixLaw: Sendable {
    var mean: [[Double]]? { get }
    func covariance(between first: (Int,Int), and second: (Int,Int)) throws -> Double?
    func logDensity(at x: [[Double]]) throws -> Double
    func sample(using rng: inout SimulationRNG) throws -> [[Double]]
}

extension VectorLaw {
    public func density(at x: [Double]) throws -> Double { exp(try logDensity(at: x)) }

    public func sample(count: Int, using rng: inout SimulationRNG) throws -> [[Double]] {
        try ProbabilityMath.draws(count) { try self.sample(using: &rng) }
    }

    public func logLikelihood(_ observations: some Sequence<[Double]>) throws -> Double {
        try ProbabilityMath.likelihood(observations, logValue: logDensity(at:))
    }
}

extension IntegerVectorLaw {
    public func probability(of counts: [Int]) throws -> Double { exp(try logProbability(of: counts)) }

    public func sample(count: Int, using rng: inout SimulationRNG) throws -> [[Int]] {
        try ProbabilityMath.draws(count) { try self.sample(using: &rng) }
    }

    public func logLikelihood(_ observations: some Sequence<[Int]>) throws -> Double {
        try ProbabilityMath.likelihood(observations, logValue: logProbability(of:))
    }
}

extension MatrixLaw {
    public func density(at x: [[Double]]) throws -> Double { exp(try logDensity(at: x)) }

    public func sample(count: Int, using rng: inout SimulationRNG) throws -> [[[Double]]] {
        try ProbabilityMath.draws(count) { try self.sample(using: &rng) }
    }

    public func logLikelihood(_ observations: some Sequence<[[Double]]>) throws -> Double {
        try ProbabilityMath.likelihood(observations, logValue: logDensity(at:))
    }
}

extension EllipticalDistribution: VectorLaw {}
extension DirichletDistribution: VectorLaw {}
extension MultinomialDistribution: IntegerVectorLaw {}
