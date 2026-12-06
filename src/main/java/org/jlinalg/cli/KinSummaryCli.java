/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class KinSummaryCli {
    private KinSummaryCli() { }
    private static final String SUMMARY_HELP = """
        kin summarize --input ORIGINAL_KIN_OUTPUT --targets TARGET_LIST --out NEW_DIR
        Rebuilds the three KIN relationship/IBD reports from original likelihoods, winning-model
        posteriors and Viterbi paths. Use the target list in the order used in the HMM. Read
        WARNINGS.md and pair-diagnostics.tsv for tied likelihoods, -9 sentinels and empty tracts.
        """;
    private static final String COMPARE_HELP = """
        kin compare --expected REPORT.tsv --observed REPORT.tsv --out NEW_DIR
        Compare original KIN results or equivalent exported tables. Include Pair and Relatedness.
        The optional KIN report fields are compared when present in both files. ID1 and ID2
        may specify the two sample IDs separately. Reversed KIN pairs match. Other pair names
        without the KIN separator are matched literally. Supply tab- or comma-delimited reports.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) { return report("summarize",args,out,err); }
    static int compare(String[] args, PrintStream out, PrintStream err) { return report("compare",args,out,err); }

    private static int report(String op,String[] args,PrintStream out,PrintStream err) {
        boolean summarize=op.equals("summarize");
        if (Arrays.asList(args).contains("--help")) { out.print(summarize ? SUMMARY_HELP : COMPARE_HELP); return 0; }
        try {
            Set<String> keys=summarize ? Set.of("input","targets","out") : Set.of("expected","observed","out");
            var options=FollowupSupport.options(args,keys);
            for (String key:keys) FollowupSupport.required(options,key);
            int[] code={0};
            FollowupSupport.externalTransaction(options,"kin-"+op,(stage,manifest) -> {
                Path work=Files.createDirectory(stage.resolve("work"));
                List<Path> published=new ArrayList<>();
                try {
                    if (summarize) KinSummary.run(Path.of(options.get("input")),Path.of(options.get("targets")),work,manifest);
                    else KinComparison.run(Path.of(options.get("expected")),Path.of(options.get("observed")),work,manifest);
                    try (var finished=Files.list(work)) {
                        for (Path p:finished.toList()) published.add(Files.move(p,stage.resolve(p.getFileName())));
                    }
                    boolean warned=Files.isRegularFile(stage.resolve("WARNINGS.md"));
                    manifest.put("analysis_status",warned ? "completed-with-warnings" : "completed");
                    if (warned) err.println("WARNING. Inspect "+Path.of(options.get("out"),"WARNINGS.md"));
                } catch (IOException | IllegalArgumentException failure) {
                    for (Path p:published) Files.deleteIfExists(p);
                    boolean missing=failure instanceof NoSuchFileException || failure instanceof AccessDeniedException;
                    code[0]=missing ? 3 : 2;
                    String action=summarize ? "Check the target order and the original likfiles, gammafiles and resfiles."
                        : "Supply readable tables with distinct pair identifiers and labeled relationship columns.";
                    String warning=(missing ? "SKIP3. " : "FAIL2. ")+failure.getMessage()+"\n"+action+" Rerun in a fresh output directory.\n";
                    Files.writeString(stage.resolve("WARNINGS.md"),warning);
                    manifest.put("analysis_status", missing ? "skipped" : "failed");
                    err.print(warning);
                } finally {
                    try (var contents=Files.list(work)) { for (Path p:contents.toList()) Files.delete(p); }
                    Files.delete(work);
                }
            });
            if (code[0]==0) out.println("Wrote KIN "+op+" results to "+options.get("out"));
            return code[0];
        } catch (Exception e) { err.println("FAIL2. "+e.getMessage()+". See kin "+op+" --help."); return 2; }
    }
}
