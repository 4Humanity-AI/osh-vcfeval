# Security Policy

## Supported Versions

| Version | Supported |
| --- | --- |
| `1.1.x` | Yes |
| `< 1.1.0` | No |

## Supply-Chain & Memory Safety

- **`#![forbid(unsafe_code)]`** is enforced across every module and binary target.
- **Zero third-party crate dependencies** (`std` only) eliminates transitive supply-chain exposure.

## Reporting a Vulnerability

If you discover a security vulnerability (such as a denial-of-service / panic trigger on malformed `.vcf.gz`, `.fa.gz`, `.bed.gz`, or `.tbi` inputs), please report it privately before opening a public issue:

- **Email:** [osh@4humanity.ai](mailto:osh@4humanity.ai)
- Please include the `osh-vcfeval --version` output, OS/architecture, and a minimal synthetic input file if available.
