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

final class EwceCli {
    private EwceCli() {}
    private static final Set<String> OPTIONS=Set.of("ctd","hits","background","level","reps","seed","cores","out",
            "genes-species","ctd-species","ctd-origin-species","output-species","method","gene-size-control","controlled-celltype",
            "mtc-method","sort-results","standardise-ctd","standardise-hits","store-gene-data","local-hub","rscript","r-library","timeout-seconds");
    static final String HELP = """
            ewce run --ctd FILE.rds --hits GENES --out NEW [--background GENES --level 1 --reps 100 --seed N --cores 1]
              [--genes-species human --ctd-species human --ctd-origin-species human --output-species human --method homologene]
              [--gene-size-control true|false --controlled-celltype NAME --mtc-method BH --sort-results true|false]
              [--standardise-ctd true|false --standardise-hits true|false --store-gene-data true|false --local-hub true|false]
              [--rscript FILE --r-library DIR --timeout-seconds 86400]
            Gene lists have one symbol per line and no header. Run the original EWCE 1.16.0 bootstrap enrichment test.
            """ + EwceNative.HELP;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {out.print(HELP);return 0;}
        if (Set.of("enrich", "adjust-study").contains(args[0])) return EwceNative.run(args,out,err);
        try {
            if (!args[0].equals("run")) throw new IOException("Unknown ewce operation " + args[0]);
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            int[] exit={0};
            FollowupSupport.externalTransaction(opts,"ewce-run",(stage,manifest)->{
                var warnings=new ArrayList<String>();
                var details=new LinkedHashMap<String,Object>();
                manifest.put("analysis",details);
                try {
                    EwceOriginal.run(opts,stage,details,warnings);
                } catch (NoSuchFileException missing) {
                    exit[0]=3;
                    warnings.add("SKIP3. "+missing.getMessage()+". Restore the named input or install the required software, then choose a fresh --out.");
                } catch (Exception invalid) {
                    exit[0]=2;
                    warnings.add("FAIL2. "+invalid.getMessage()+". Check the gene identifiers, species, CTD annotation level and optional controls. Inspect runtime.log and rerun with a new --out.");
                }
                if (exit[0]!=0) {
                    Files.deleteIfExists(stage.resolve("results.tsv"));
                    Path products=stage.resolve("original");
                    if(Files.isDirectory(products)) {
                        boolean partial;
                        try(var paths=Files.walk(products)) { partial=paths.anyMatch(Files::isRegularFile); }
                        if(partial) {
                            Files.move(products,stage.resolve("diagnostic-original"));
                            warnings.add("Partial original outputs are available in diagnostic-original. No completed enrichment table was admitted.");
                        } else FollowupSupport.removeTree(products);
                    }
                }
                String status=exit[0]==3?"skipped":exit[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                manifest.put("warnings",warnings);
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("operation","run",
                        "status",status,"exit_code",exit[0]))+"\n");
            });
            Path dest=Path.of(opts.get("out"));
            if(Files.isRegularFile(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(exit[0]==0) out.println("Wrote EWCE results to "+dest);
            return exit[0];
        } catch(Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See ewce --help.");
            return 2;
        }
    }
}
