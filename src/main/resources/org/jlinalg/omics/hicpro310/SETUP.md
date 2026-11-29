# Exact original HiC-Pro 3.1.0 runtime

Execution requires Ubuntu 24.04 x86_64, including Linux Java inside WSL. Windows can export these assets and verify saved bundles. Setup and analysis are separate operations. If downloading, compiling or installing is forbidden, retain **SKIP3**, skip the dependent analysis, and ask the environment administrator to prepare the exact permitted runtime.

The export includes the complete frozen lock: 109 original source entries, all 259 dependency packages and four separate build-helper packages. `DEPENDENCIES.explicit` and `BUILD_HELPERS.explicit` contain their exact version/build URLs. The binder checks every package's original version, build and archive SHA256, all original source/Git identities, the whole installed namespace, core health, all installed file hashes/modes/links and the resolved host-library closure. A different or incomplete installation is refused.

Use separate NEW absolute Linux paths for HOME, WORK, REPORT and EVIDENCE. Keep WORK, REPORT and EVIDENCE outside HOME. Preserve existing runtimes and reports. The original scientific source must remain unmodified. Required host build utilities include permitted `make` and `g++`; the separate locked helper prefix supplies `unzip`.

1. Obtain the exact manager and complete source archive named in `LOCK.json`. Check their complete byte counts and SHA256 before executing or extracting them:

   - micromamba 2.10.0-0: SHA256 `701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd`, 19,028,608 bytes.
   - HiC-Pro source commit `de77ff9cc9dd927989e661f74454aeac24a61791`: SHA256 `859f175e90dfef4ddd19e880936131276f4eb407fdb86943dc03126c77945187`, 15,573,718 bytes.

2. Prepare the two isolated prefixes using the exported explicit files. Use the exact manager. These commands require installation/download permission; they do not install into system Python:

   ```sh
   MAMBA_ROOT_PREFIX="$WORK/mamba-root" "$WORK/micromamba" create --no-rc --always-copy -y -p "$HOME_PROFILE/dependencies" -f "$EXPORTED/DEPENDENCIES.explicit"
   MAMBA_ROOT_PREFIX="$WORK/mamba-root" "$WORK/micromamba" create --no-rc --always-copy -y -p "$HOME_PROFILE/build-helpers" -f "$EXPORTED/BUILD_HELPERS.explicit"
   ```

   Here `HOME_PROFILE` is your new runtime prefix, `WORK` your new private setup directory, and `EXPORTED` this exported directory. Keep all package archives and complete setup logs. The source's original 15 direct dependency pins and every transitive version/build are retained in the lock; do not solve against another environment or substitute newer packages to pass.

3. Extract the verified complete source into a new directory outside HOME_PROFILE. With its exact dependencies first on PATH, run the original build without source patches:

   ```sh
   export PATH="$HOME_PROFILE/dependencies/bin:$HOME_PROFILE/build-helpers/bin:/usr/bin:/bin"
   export PYTHONDONTWRITEBYTECODE=1
   export R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null R_ENVIRON_SITE=/dev/null R_PROFILE_SITE=/dev/null
   make configure prefix="$HOME_PROFILE"
   make install
   ```

   Run both commands from the complete extracted source directory. The installed source is HOME_PROFILE/HiC-Pro_3.1.0. Retain the original archive, source, build directory, logs and licenses. Do not manually repair the generated system configuration or edit installed package metadata.

4. Bind the completed exact installation using Ubuntu's `/usr/bin/python3` (3.9 or newer):

   ```sh
   /usr/bin/python3 -B "$EXPORTED/bind_runtime.py" --home "$HOME_PROFILE" --report "$REPORT" --evidence "$EVIDENCE"
   ```

   REPORT and EVIDENCE must be new, separate paths outside the runtime. Binding reads and probes the installation; it neither downloads nor installs anything. It never overwrites an old report. Keep the exact resulting report and runtime together, and put their absolute paths in the analysis request's `runtime_setup_report` and `runtime_home` fields.

**A successful binding is not an analysis result.** The analysis command checks the entire runtime before and after execution, runs every original stage on all requested inputs, and requires complete original ICE API replay agreement and convergence at every requested resolution. The producing JAR is also required for subsequent portable verification.

**Errors and required actions:** Missing/forbidden prerequisites produce SKIP3/exit3; skip dependent analysis. Invalid identities, input, source behavior, capacity or nonconverged normalization produce FAIL2/exit2; no complete result is admitted. Read WARNINGS.md, FAILURE.json, original process stderr and normalization/SUMMARY.json. Retain all original and failed artifacts. Resolve the actual cause before a NEW attempt; never subset the cohort/reference, replace NaN values, change settings or refresh saved identities to force a pass.

Original DNase 3.1.0 ignores GET_PROCESS_SAM, including a retained `process_bam=true` setting; use the complete class TSVs and native reports. Its source provides no DNase interaction BAM. Restriction-mode interaction BAMs are checked record by record, including every original field and CT tag.
