/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class MetaBatCli {
    private MetaBatCli() {}
    static final String HELP = """
        metabat2 depth-original --bams LIST [--assembly FASTA] [--percent-identity 97 --min-mapq 0]
          [--include-edge-bases true|false --max-edge-bases 75 --no-variance true|false --min-contig-length BP]
          [--runtime-dir DIR --timeout-seconds N] --out NEW
        metabat2 bin-original --assembly FASTA[.gz] [--depth depth.tsv] [--min-contig 2500 --min-bin-size 200000]
          [--min-cv 1 --min-cv-sum 1 --seed UINT64 --threads N --unbinned true|false]
          [--runtime-dir DIR --timeout-seconds N] --out NEW
        The original 2.12.1 depth program reads coordinate-sorted BAMs in LIST order (one local path per line).
        Binning without an abundance table uses composition only. See docs/literature/metabat2/ADAPTER.md.
        Native operations: depth --bams LIST, bin-depths --depth TABLE --bins FILELIST.
        """;
    private static final Set<String> COMMON = Set.of("assembly","out","runtime-dir","timeout-seconds");
    private static final Set<String> DEPTH = Set.of("bams","percent-identity","min-mapq","include-edge-bases","max-edge-bases","no-variance","min-contig-length","min-contig");
    private static final Set<String> BIN = Set.of("depth","min-contig","min-bin-size","min-cv","min-cv-sum","seed","threads","unbinned");
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        if (Set.of("depth","bin-depths").contains(args[0])) return MetaBatNative.run(args,out,err);
        try {
            boolean bin = args[0].equals("bin-original");
            if (!bin && !args[0].equals("depth-original")) throw new IOException("Unknown metabat2 command " + args[0]);
            var allowed = new HashSet<>(COMMON);
            allowed.addAll(bin ? BIN : DEPTH);
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            if (!bin && opts.containsKey("min-contig")) {
                if (opts.containsKey("min-contig-length")) throw new IOException("Specify only one minimum contig length");
                opts.put("min-contig-length",opts.remove("min-contig"));
            }
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"metabat2-" + args[0],(dir,manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dir,"original-");
                try {
                    var analysis = MetaBatOriginal.run(bin,opts,work,dir,warnings);
                    manifest.put("analysis",analysis);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Restore the indicated input or pinned runtime and retry in a new directory.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Inspect runtime.log if present. See ADAPTER.md.");
                } finally {
                    FollowupSupport.removeTree(work);
                    if (code[0] != 0) for (String product : List.of("bins","bin-summary.tsv","bin-contigs.tsv","depth.tsv"))
                        FollowupSupport.removeTree(dir.resolve(product));
                }
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed" : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",status);
                manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("operation",args[0],"status",status,"exit_code",code[0],"release","2.12.1"))+"\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            Path dest = Path.of(opts.get("out"));
            if (Files.isRegularFile(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote MetaBAT2 results to " + dest);
            return code[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See metabat2 --help.");
            return 2;
        }
    }
}
