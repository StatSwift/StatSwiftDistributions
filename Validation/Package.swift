// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name:"StatSwiftDistributionsValidation",
    platforms:[.macOS(.v14)],
    dependencies:[.package(name:"StatSwiftDistributions",path:"..")],
    targets:[
        .executableTarget(name:"PoissonComparison",
            dependencies:[.product(name:"StatSwiftDistributions",package:"StatSwiftDistributions")],
            path:".",sources:["PoissonComparison.swift"])
    ]
)
