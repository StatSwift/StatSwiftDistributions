// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name: "StatSwiftDistributionsValidation",
    platforms: [.macOS(.v14)],
    dependencies: [.package(name: "StatSwiftDistributions", path: "..")],
    targets: [
        .executableTarget(name: "PoissonComparison",
            dependencies: [.product(name: "StatSwiftDistributions", package: "StatSwiftDistributions")],
            path: ".", exclude: ["LargeShapeProbe.swift","large_shape.py"], sources: ["PoissonComparison.swift"]),
        .executableTarget(name: "LargeShapeProbe",
            dependencies: [.product(name: "StatSwiftDistributions", package: "StatSwiftDistributions")],
            path: ".", exclude: ["PoissonComparison.swift","large_shape.py"], sources: ["LargeShapeProbe.swift"])
    ]
)
