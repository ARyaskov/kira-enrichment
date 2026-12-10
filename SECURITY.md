# Security policy

Report suspected vulnerabilities privately through the repository's GitHub Security advisories page using “Report a vulnerability”. Include affected versions, a reproducible case, impact, and any proposed mitigation. Avoid publishing sensitive details before maintainers can assess the report. If private reporting is unavailable, contact the repository owner through an established private channel.

The project is in early development and has not completed a security audit. The current main branch is the supported development line. Resource files and result inputs can be untrusted, so review parsers, size limits, checksums, temporary-file handling, HTML and XML escaping, SIMD safety, and statistical workload limits. Respect the terms of biological data providers. Do not include confidential datasets in reports.

The scheduled security workflow runs RustSec and dependency policy checks. Parser fuzzing exercises bounded synthetic inputs under AddressSanitizer and LeakSanitizer. High-level results and reproducible commands are recorded in the parser fuzzing guide. A clean dependency scan does not establish that the application is free of vulnerabilities. Review any proposed exception for its advisory, affected dependency, applicability, mitigation, tracking issue, and expiry before applying it.
