// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name: "StatSwiftDistributions",
    platforms: [.macOS(.v14)],
    products: [
        .library(name: "StatSwiftDistributions", targets: ["StatSwiftDistributions"])
    ],
    targets: [
        .target(name: "StatSwiftDistributions"),
        .testTarget(name: "StatSwiftDistributionsTests", dependencies: ["StatSwiftDistributions"])
    ]
)
