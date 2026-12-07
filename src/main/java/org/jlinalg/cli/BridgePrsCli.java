/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class BridgePrsCli {
    private BridgePrsCli() {}
    private static final Set<String> OPTIONS=Set.of("out","populations","runtime-dir","phenotype","trait","cores","fst",
            "release","seed","strand-check","genotype-layout","ld-layout","summary-suffix","plink","rscript","r-library",
            "covariates","timeout-seconds","snp-column","p-column","beta-column","effect-allele-column",
            "other-allele-column","sample-size-column","se-column","frequency-column","thinned-snplist","max-locus-snps");
    static final String HELP = """
            bridgeprs run --populations TSV --phenotype NAME --out NEW [--runtime-dir DIR --release 0.1|2023-11-13]
              [--trait continuous|binary --fst 0.15 --cores 1 --seed N --strand-check true|false]
              [--genotype-layout chromosome|combined --ld-layout chromosome|combined --summary-suffix .glm.linear.gz|combined]
              [--covariates AGE,PC1 --plink FILE --rscript FILE --r-library DIR --timeout-seconds N]
            Input columns: population, sumstats, qc_snplist, bfile, ld_bfile, ld_ids, test_data, valid_data.
            Supply two rows ordered by discovery and target population, with tabs between fields.
            The original workflow fits both populations and transfers the prior to the target. See docs/literature/bridgeprs/ADAPTER.md.
            """ + BridgePrsNative.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);return 0;}
        if (Set.of("fit-locus","transfer-locus","score-weights").contains(args[0])) return BridgePrsNative.run(args,out,err);
        int[] code={0};
        try {
            if (!args[0].equals("run")) throw new IOException("Unknown bridgeprs command "+args[0]);
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            FollowupSupport.externalTransaction(opts,"bridgeprs-run",(stage,manifest)->{
                List<String> warnings=new ArrayList<>();
                var analysis=new LinkedHashMap<String,Object>();
                manifest.put("analysis",analysis);
                try {
                    BridgePrsOriginal.run(opts,stage,analysis,warnings);
                } catch (NoSuchFileException missing) {
                    code[0]=3;
                    warnings.add("SKIP3. "+missing.getMessage()+". Restore the named input or install the required runtime, then retry with a fresh --out.");
                } catch (Exception error) {
                    code[0]=2;
                    warnings.add("FAIL2. "+error.getMessage()+". Verify the indicated files or options and inspect runtime.log before retrying with a fresh --out.");
                } finally {
                    for (String dir:List.of("engine","inputs","controls")) FollowupSupport.removeTree(stage.resolve(dir));
                }
                if (code[0]!=0 && Files.isDirectory(stage.resolve("original"))) {
                    Files.move(stage.resolve("original"),stage.resolve("diagnostic-original"));
                    warnings.add("Partial upstream files are in diagnostic-original for inspection. No final model is admitted.");
                }
                String status=code[0]==3 ? "skipped" : code[0]==2 ? "failed" : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",status);
                manifest.put("warnings",warnings);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of(
                        "operation","run","status",status,"exit_code",code[0]))+"\n");
            });
            Path dst=Path.of(opts.get("out"));
            if(Files.isRegularFile(dst.resolve("WARNINGS.md"))) err.print(Files.readString(dst.resolve("WARNINGS.md")));
            if(code[0]==0) out.println("Wrote BridgePRS model results to "+dst);
        } catch(Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See bridgeprs --help.");
            return 2;
        }
        return code[0];
    }
}
