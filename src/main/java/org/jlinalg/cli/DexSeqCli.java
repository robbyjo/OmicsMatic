/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

final class DexSeqCli {
    private DexSeqCli() {}
    static final String HELP = """
            dexseq original --counts TSV --samples TSV --reference LABEL --test LABEL --out NEW
                --profile standard|p201 --covariates COLUMN,... --fit-type parametric|local|mean --exon-reference this|others
                --alternative-counts TSV --fold-changes true|false --independent-filtering true|false
                --abundance TSV or --fractions TSV; --correct-abundance true|false
                --release VERSION --r-library DIR --rscript FILE --timeout-seconds N
                Count and abundance tables start with gene_id and feature_id followed by sample columns.
                Metadata starts with sample_id and condition. See docs/literature/dexseq/ADAPTER.md.
            """ + DexSeqNative.HELP;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {out.print(HELP); return 0;}
        if (Set.of("prepare-counts","per-gene-qvalue","usage","switches").contains(args[0]))
            return DexSeqNative.run(args,out,err);
        try {
            if (!"original".equals(args[0])) throw new IllegalArgumentException("Unknown DEXSeq operation "+args[0]);
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),DexSeqOriginal.OPTIONS);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"dexseq-original",(dir,manifest)->{
                var notes=new ArrayList<String>();
                var details=new LinkedHashMap<String,Object>();
                manifest.put("analysis",details);
                try {
                    DexSeqOriginal.run(opts,dir,details,notes);
                } catch (NoSuchFileException unavailable) {
                    code[0]=3;
                    notes.add("SKIP3. "+unavailable.getMessage()+". Restore the named input, or install the required Bioconductor package and select its --r-library and --rscript. Rerun with a new --out.");
                } catch (Exception invalid) {
                    code[0]=2;
                    notes.add("FAIL2. "+invalid.getMessage()+". Check sample/feature keys, the two groups, covariate confounding and original R diagnostics in runtime.log; rerun with a new --out.");
                }
                if (code[0]!=0) {
                    for (String name:DexSeqOriginal.PRODUCTS) Files.deleteIfExists(dir.resolve(name));
                    if (Files.exists(dir.resolve("original"))) Files.move(dir.resolve("original"),dir.resolve("diagnostic-original"));
                }
                String state=code[0]==3?"skipped":code[0]==2?"failed":notes.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);
                manifest.put("warnings",notes);
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",state,"exit_code",code[0]))+"\n");
                if (!notes.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",notes)+"\n");
            });
            Path dir=Path.of(opts.get("out"));
            if (Files.isRegularFile(dir.resolve("WARNINGS.md"))) err.print(Files.readString(dir.resolve("WARNINGS.md")));
            if (code[0]==0) out.println("Wrote DEXSeq differential usage results to "+dir);
            return code[0];
        } catch (Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See dexseq --help.");
            return 2;
        }
    }
}
