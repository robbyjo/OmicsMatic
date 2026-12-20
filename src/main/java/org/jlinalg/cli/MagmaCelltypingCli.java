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

final class MagmaCelltypingCli {
    private MagmaCelltypingCli() {}
    private static final Set<String> OPTIONS = Set.of("genes-raw","genes-out","ctd","level","mode","prepared-ctd","ctd-species","out",
            "runtime-dir","rscript","r-library","magma","upstream-kb","downstream-kb","timeout-seconds");
    static final String HELP = """
            magma-celltyping run --genes-raw FILE --genes-out FILE --ctd CTD.rds --out NEW
              [--mode linear|top-decile|both --level 1 --prepared-ctd true|false --ctd-species human|mouse]
              [--upstream-kb 35 --downstream-kb 10 --runtime-dir DIR --r-library DIR --magma FILE --rscript FILE]
              [--timeout-seconds 3600]
            Run MAGMA.Celltyping 2.0.15 with private MAGMA 1.10 gene results and an EWCE CellTypeDataset.
            """ + MagmaCelltypingNative.HELP;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {out.print(HELP);return 0;}
        if (Set.of("prepare-covariates","combine-results","compare-associations").contains(args[0])) return MagmaCelltypingNative.run(args,out,err);
        try {
            if (!args[0].equals("run")) throw new IOException("Unknown magma-celltyping operation " + args[0]);
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            int[] exit={0};
            FollowupSupport.externalTransaction(opts,"magma-celltyping-run",(stage,manifest)->{
                var warnings=new ArrayList<String>();
                var details=new LinkedHashMap<String,Object>();
                manifest.put("analysis",details);
                try {
                    MagmaCelltypingOriginal.run(opts,stage,details,warnings);
                } catch (NoSuchFileException missing) {
                    exit[0]=3;
                    warnings.add("SKIP3. "+missing.getMessage()+". Restore the named input or install the required software, then choose a fresh --out.");
                } catch (Exception invalid) {
                    exit[0]=2;
                    warnings.add("FAIL2. "+invalid.getMessage()+". Verify the selected gene files, annotation level, cell-type labels and expression IDs. Inspect runtime.log and rerun with a fresh --out.");
                }
                if (exit[0]!=0) {
                    Files.deleteIfExists(stage.resolve("results.tsv"));
                    Path products=stage.resolve("original");
                    if(Files.isDirectory(products)) {
                        boolean partial;
                        try(var paths=Files.walk(products)) { partial=paths.anyMatch(Files::isRegularFile); }
                        if(partial) {
                            Files.move(products,stage.resolve("diagnostic-original"));
                            warnings.add("Partial original outputs are available in diagnostic-original. No completed association table was admitted.");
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
            if(exit[0]==0) out.println("Wrote MAGMA.Celltyping results to "+dest);
            return exit[0];
        } catch(Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See magma-celltyping --help.");
            return 2;
        }
    }
}
