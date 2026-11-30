> Superseded checkpoint: public Linux execution and scoped catalog admission now
> passed. See the [current guide](../../bismark-yap-tools.md) and
> [qualification](../bismark-yap-workflow-validation/QUALIFICATION.json).
> The pending/failure statements below describe the original checkpoint only.

# Public Bismark/YAP command checkpoint

**Catalog admission and Linux execution through the new public aliases remain
pending.** This checkpoint adds `bismark-tools` and `yap168-tools` to the main
OmicsMatic command dispatcher. The underlying standalone mapping workflows
retain their earlier, separately scoped qualifications. No catalog family or
review credit is added here.

```text
java -jar omicsmatic-0.4.1.jar bismark-tools --help
java -jar omicsmatic-0.4.1.jar yap168-tools --help
java -jar omicsmatic-0.4.1.jar yap168-tools --example
```

Windows compiled all project and test sources and passed129 focused tests, with
one optional saved-original-controls test skipped. Four tests exercise the
public dispatcher, exact standalone help/example/setup behavior, prerequisite
skipping and preservation of existing output directories. Actual packaged help
and example smoke checks passed. These checks do not establish execution of the
upstream Linux analysis through the new aliases.

[CHECKPOINT.json](CHECKPOINT.json) records exact source deltas, the producing JAR
identity and the full unchanged198-family predecessor catalog check. The four
`*-before.*.txt` files are exact published predecessor source inputs retained
for compatibility checks, rather than compiler/test outputs. Prior
qualification pins have not been refreshed. The complete predecessor replay
uses the saved pre-dispatch `JLinAlgCli` source and verifies that only the
declared dispatch/help additions differ.

## Warnings and next actions

The new `bismark_yap_source_audit.py` currently stops on an unreviewed YAP alias
outside the main paragraph census. It writes no completed audit result and
makes no catalog changes. Inspect the complete reported primary context before
classifying it; YAP gene/protein mentions must not receive software credit.
Keep all existing reviews and observations, including both P061 reviews.

Run fresh complete original-tool and packaged controls using the new
`--main-dispatch` option on an authorized Linux runner. Keep local WSL disabled.
Only after source review, complete runtime controls and catalog preservation
tests pass may the pending three paper-tool reviews and two scoped upstream
families be admitted. Demultiplexing, automatic biological cell QC and broader
ALLCools roles remain outside these mapping qualifications.

The catalog remains250 papers,2067 reviewed uses and677 pending uses, with198
scoped families (37 native and161 upstream) and234 missing labels. Whole-paper
and whole-goal completion remain open.

See the [YAP execution guide](../../yap168-execution-development.md) and
[previous mapping qualification](../bismark-paused-checkpoint/YAP-MAPPING-QUALIFICATION-20261130.json).
