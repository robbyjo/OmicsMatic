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

final class StaarCli {
    private StaarCli() {}
    static final String HELP = """
            staar original --genotypes TSV --samples TSV --sets TSV --out NEW
                --profile standard|p154 --trait phenotype --family auto|gaussian|binomial --covariates COL,...
                --annotations TSV --kinship TSV --rare-maf NUMBER --min-variants N
                --release VERSION --r-library DIR --rscript FILE --timeout-seconds N
                Sample and genotype tables start with sample_id. Sets contain gene, mask, variant_id.
                The optional annotation table starts with variant_id and contains PHRED-scaled columns.
                See docs/literature/staar/ADAPTER.md for software setup, input and output examples.
            """ + StaarNative.HELP;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {out.print(HELP); return 0;}
        if (StaarNative.supports(args[0]))
            return StaarNative.run(args,out,err);
        try {
            if (!"original".equals(args[0])) throw new IllegalArgumentException("Unknown STAAR operation "+args[0]);
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),StaarOriginal.OPTIONS);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"staar-original",(dir,manifest)->{
                var notes=new ArrayList<String>();
                var details=new LinkedHashMap<String,Object>();
                manifest.put("analysis",details);
                try {
                    StaarOriginal.run(opts,dir,details,notes);
                } catch (NoSuchFileException unavailable) {
                    code[0]=3;
                    notes.add("SKIP3. "+unavailable.getMessage()+". Restore a missing input or supported STAAR R library. If no masks qualified, inspect diagnostic-sets.tsv and verify the cohort, variant masks and rarity limits. Rerun with a new --out.");
                } catch (Exception invalid) {
                    code[0]=2;
                    notes.add("FAIL2. "+invalid.getMessage()+". Check sample and variant keys, phenotype coding, covariate rank, genotype dosages and runtime.log; rerun with a new --out.");
                }
                if (code[0]!=0) {
                    if (Files.exists(dir.resolve("set-tests.tsv"))) Files.move(dir.resolve("set-tests.tsv"),dir.resolve("diagnostic-sets.tsv"));
                    for (String name:StaarOriginal.PRODUCTS) Files.deleteIfExists(dir.resolve(name));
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
            if (code[0]==0) out.println("Wrote STAAR rare-variant association results to "+dir);
            return code[0];
        } catch (Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See staar --help.");
            return 2;
        }
    }
}
