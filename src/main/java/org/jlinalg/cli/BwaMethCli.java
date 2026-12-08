/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class BwaMethCli {
    private BwaMethCli() {}
    static final String HELP = """
        bwa-meth index --reference HUMAN.fa[.gz] --out NEW
        bwa-meth align --index INDEX_DIR --read1 FASTQ[.gz] [--read2 FASTQ[.gz]] --out NEW
            [--threads N] [--read-group ID_OR_SAM_RG] [--interleaved true|false]
            [--set-as-failed f|r] [--sort-bam true|false]
        Both original commands use bwa-meth 0.2.2, BWA MEM and samtools on a POSIX host.
        --bwameth /path/to/bwameth.py selects a local installation. Its bin directory is
        searched before PATH. --timeout-seconds N applies separately to each process.
        Index copies the reference and produces reference.fa.bwameth.c2t and BWA index files.
        Align retains alignment.sam. --sort-bam true also writes coordinate-sorted alignment.bam.
        See WARNINGS.md for SKIP3 (install/restore a prerequisite) or FAIL2 (correct input/run).
        """ + BwaMethNative.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        if (BwaMethNative.supports(op)) return BwaMethNative.run(args,out,err);
        try {
            Set<String> allowed = new HashSet<>(Set.of("bwameth","out","timeout-seconds"));
            if ("index".equals(op)) allowed.add("reference");
            else if ("align".equals(op))
                allowed.addAll(Set.of("index","read1","read2","threads","read-group","interleaved","set-as-failed","sort-bam"));
            else throw new IllegalArgumentException("Unknown BWA-meth command " + op);
            var opts = options(Arrays.copyOfRange(args,1,args.length),allowed);
            List<String> warnings = new ArrayList<>();
            int[] code = {0};
            externalTransaction(opts,"bwa-meth " + op,(dir,manifest) -> {
                Path products = Files.createDirectory(dir.resolve("work"));
                try {
                    BwaMethOriginal.run(op,opts,products,dir,manifest,warnings);
                } catch (NoSuchFileException e) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + e.getFile() + ". Install or restore the indicated prerequisite, then retry with a new --out.");
                } catch (IOException | IllegalArgumentException e) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + e.getMessage() + ". Inspect runtime.log if present, correct the input or environment and retry with a new --out.");
                }
                if (code[0] == 0) {
                    try (var list = Files.list(products)) {
                        for (Path file : list.filter(p -> Files.isRegularFile(p, LinkOption.NOFOLLOW_LINKS)).toList())
                            Files.move(file,dir.resolve(file.getFileName()));
                    }
                }
                removeTree(products);
                String status = code[0]==3 ? "skipped" : code[0]==2 ? "failed" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",status);
                manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# BWA-meth " + status + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            warnings.forEach(err::println);
            if (code[0]==0) out.println("Wrote BWA-meth " + op + " results to " + opts.get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See bwa-meth --help.");
            return 2;
        }
    }
}
