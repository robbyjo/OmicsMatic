# Original scDblFinder 1.23.4 private runtime

**Missing, forbidden or unqualified prerequisites cause SKIP3/exit3. Skip dependent
analysis until an administrator supplies the complete qualified profile or an
allowed installation succeeds.** Analysis never installs software.

This GPL-3 original source and exact Linux x86_64 dependency profile use R 4.4.3,
scDblFinder 1.23.4, XGBoost 2.1.4, 131 R packages and 228 conda packages. The
complete original GitHub archive is retained; matching the reported package
version does not establish an author's exact commit or historical runtime.

Check existing tools first. Supply an existing permitted micromamba executable.
Allow at least 30 GB free for dependency caches, installation and evidence.
All destinations must be new, absolute and disjoint. Review a plan first:

```sh
python3 -B prepare_runtime.py --manager /permitted/micromamba --prefix /new/private/scdblfinder --build-root /new/private/scdblfinder-setup --out /new/setup-plan
```

Where installation is allowed, repeat using a NEW output and add `--install`.
The explicit dependency file includes the declared MASS import. Dependency
download, installation, import or original-source failure leaves a retained
SKIP3 attempt. Do not patch upstream, modify a bound runtime or repair an old
binding to get a pass. The complete unchanged imported profile must match LOCK.json.

Bind an installed, unmodified runtime using a NEW binding destination:

```sh
python3 -B bind_runtime.py /absolute/export/LOCK.json 1.23.4 /new/private/scdblfinder /new/private/scdblfinder/bin/Rscript /new/private/scdblfinder-binding
```

Binding checks all 81 original ordinary/S4 definitions, package versions,
contained links, whole runtime bytes and loaded host libraries. Keep the
runtime and its archives. OpenSSL's contained executable supplies file SHA256s;
no additional R digest package is needed. Do not install into system Python.

Read request-example.json and docs/scdblfinder-tools.md. The input must be a
trusted complete SingleCellExperiment RDS with a counts assay, unique supplied
gene/cell IDs and explicit sample/cluster choices. The example uses an 8 GiB RSS
and 16 GiB address-space limit; choose permitted capacities for the complete
population before analysis. No automatic resource increase or row subset occurs.

**Invalid data, nonfinite results, numerical/convergence warnings, capacity or
integrity failures cause FAIL2/exit2 and no complete result.** Read WARNINGS.md,
FAILURE.json, bundle/SOURCE-FAILURE.json, source/diagnostics.json and process
stderr. Preserve the whole input, original raw/partial/failed result, actual
producing JAR and runtime. Diagnose before a NEW output. No identifier/nonfinite
repair, hidden argument change or saved-identity refresh is allowed.
