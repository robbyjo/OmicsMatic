# Warnings and required actions

**Native prepared-value component only.** MinfiValues performs no raw-IDAT
reading, probe mapping, normalization or biological-model fit. No minfi family
or paper-use completion is admitted. Check every returned Value marker before
inference. NA, NaN, signed zero and infinities remain literal; do not turn missing
values into zeros, stabilize the original overflowing inverse logit, or repair
inconsistent stored assays. Detection uses already prepared control medians/MADs;
it does not independently estimate those summaries or authenticate a manifest.

**Legacy minfi1.40 normalization is unavailable in the tested modern runtimes.**
Both actual namespace installations failed with the required Seqinfo class no
longer exported by GenomeInfoDb. Windows used R4.6.1/GenomeInfoDb1.50.0; Linux
used R4.6.2/GenomeInfoDb1.48.0. Each setup exited1, before any normalization
analysis. Keep dependent analysis skipped until a compatible legacy environment
is separately qualified. Do not update shared libraries, patch the namespace
or silently replace the paper's1.40 edition with1.58. The unchanged1.58 namespace
was explicitly selected only for the scalar reference calculations. Nine
selected function/method ASTs match1.40 exactly; that proves no full-package,
class-export, normalization or historical-runtime compatibility.

The original reference calculation produced1332 NaN warnings for deliberately
invalid numeric domains. Those outcomes remain explicit, with all3747 cases
retained. Reference preparation also emitted coercion warnings while parsing
literal NA strings through R as.numeric; no fixture value was repaired. The
initial Java CDF test failed because it gave NaN precedence over NA; the final
implementation follows R's distribution-wrapper rule and all14298 comparisons
pass without changing any numeric reference table.

For the eventual whole workflow: unavailable/forbidden prerequisites mean SKIP3
and dependent analysis stays skipped. Invalid input, integrity, capacity,
process or numerical failure means FAIL2 with no complete result. Preserve the
failure cause, resolve it using permitted exact prerequisites and NEW paths,
and keep local WSL disabled. P185's literal detection-P removal rule needs its
actual author recipe; do not silently reverse the written inequality. Full
Noob, control-based, quantile and functional normalization remain required work.
