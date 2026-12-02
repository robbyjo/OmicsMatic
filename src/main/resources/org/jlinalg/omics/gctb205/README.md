# Original GCTB 2.05beta R-eigen workflow

Analysis never installs or downloads. Separately provide the permitted unmodified
Linux x86_64 executable whose SHA256 is
`feab142dccf914a992ad832c8111bc74980ee15d8b8861ae17c86023cff2fe7d`
(2,535,280 bytes), from the official `gctb_2.05beta_Linux.zip` distribution.
Bind that executable and its existing ldd-resolved libraries using
`org.jlinalg.cli.GctbToolsCli --bind-runtime EXECUTABLE --out NEW`.
Keep WSL disabled; use an existing authorized native Linux host.

Only single-chain default-prior scaled R-eigen is qualified. RC, S, sparse,
explicit robust, restarted and overridden-prior workflows remain pending.
The complete effective summary must contain every LD-reference SNP exactly once.
If appropriate, perform the official original `--impute-summary` step explicitly,
retain its original and imputed files, and supply the complete imputed file.
The adapter never fills missing rows or changes models to obtain a result.

Read WARNINGS.md and both original logs. Missing/forbidden prerequisites or
unsupported profiles: SKIP3/exit3, dependent analysis skipped. Data, integrity,
capacity, process or numerical errors: FAIL2/exit2, no result admitted, including
scientific errors reported with original exit0. Correct the cause and retry NEW
paths. Require COMPLETED.json and identical-producing-JAR verification.
Native verification checks all populations and projects sparse posterior moments;
it does not independently fit the Bayesian model or establish convergence.
See docs/gctb-tools.md and the source-audit qualification in the repository.
