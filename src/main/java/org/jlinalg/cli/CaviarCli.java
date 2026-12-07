/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;

final class CaviarCli {
    private CaviarCli() {}
    static final String HELP = """
            caviar original --z FILE --ld FILE --out NEW_DIRECTORY
                [--ld-variants AXIS] [--alignment alleles|ids|raw] [--profile standard|p104]
                [--model-version 2.0|2.2] [--max-causal N] [--gamma 0.01] [--rho 0.95]
                [--executable /path/to/CAVIAR] [--timeout-seconds N]
                Allele-aware input: rsid chromosome position allele1 allele2 z, separate LD axis, signed dense LD.
                ids accepts a keyed matrix or dense LD with an ID axis. raw uses Z-file order for both LD axes.
                P104 filters zero Z and requires at least two variants and a maximum absolute Z of at least 2.
                See docs/literature/caviar/ADAPTER.md for source versions, warnings and results.
            """ + CaviarNative.HELP + CaviarPrepareLd.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("-h","--help","help").contains(args[0])) {out.print(HELP);return 0;}
        if ("prepare-ld".equals(args[0])) return CaviarPrepareLd.run(args,out,err);
        if ("finemap".equals(args[0])) return CaviarNative.run(args,out,err);
        try {
            if (!"original".equals(args[0])) throw new IllegalArgumentException("Unknown CAVIAR operation "+args[0]);
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),CaviarOriginal.OPTIONS);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"caviar-original",(dir,manifest)->{
                var warnings=new ArrayList<String>();
                Path work=Files.createDirectory(dir.resolve("work"));
                Path attempt=Files.createDirectory(work.resolve("analysis"));
                try {
                    CaviarOriginal.fit(opts,work,attempt,manifest,warnings);
                    try (var files=Files.list(attempt)) {
                        for (Path product:files.toList()) Files.move(product,dir.resolve(product.getFileName()));
                    }
                } catch (NoSuchFileException missing) {
                    code[0]=3;
                    warnings.add("SKIP3. "+missing.getMessage()+" Check the locus eligibility, restore named inputs or install the matching CAVIAR executable. Choose a fresh --out for the next run.");
                } catch (Exception failure) {
                    if (failure instanceof InterruptedException) Thread.currentThread().interrupt();
                    code[0]=2;
                    warnings.add("FAIL2. "+failure.getMessage()+" Inspect the signed LD and Z alignment, model settings and diagnostics/original/external.log, then rerun in a new directory.");
                } finally {
                    if (code[0]!=0) {
                        for (String name:java.util.List.of("original","posterior.tsv","credible-set.tsv","count-histogram.tsv","summary.tsv")) {
                            Path moved=dir.resolve(name);
                            if (Files.exists(moved)) Files.move(moved,attempt.resolve(name));
                        }
                        if (Files.isDirectory(attempt.resolve("original"))) Files.move(attempt,dir.resolve("diagnostics"));
                    }
                    FollowupSupport.removeTree(work);
                }
                String state=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",state,"exit_code",code[0]))+"\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            Path dir=Path.of(opts.get("out"));
            if (Files.isRegularFile(dir.resolve("WARNINGS.md"))) err.print(Files.readString(dir.resolve("WARNINGS.md")));
            if (code[0]==0) out.println("Wrote original CAVIAR fine-mapping results to "+dir);
            return code[0];
        } catch (Exception e) {err.println("FAIL2. "+e.getMessage()+". See caviar --help.");return 2;}
    }
}
