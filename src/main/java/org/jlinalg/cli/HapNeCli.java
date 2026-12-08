/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.hapne.HapNeRegions;
import static org.jlinalg.cli.FollowupSupport.*;

final class HapNeCli {
    private HapNeCli() {}
    static final String HELP = """
        hapne-ibd split-vcf --vcf PHASED.vcf[.gz] --build grch37|grch38 --out NEW
            [--keep IID_OR_PLINK_KEEP_FILE] [--min-maf 0.01]
            Writes 39 chromosome-arm BGZF VCFs and per-arm marker counts.
        hapne-ibd histogram (--segments ARM_DIRECTORY | --ibd-file GENOMEWIDE.ibd.gz)
            --build grch37|grch38 --out NEW [--min-cm 0]
            Directory input: [--cm-column 8] [--include-hbd false] [--missing-regions error|empty]
            Genome-wide hap-IBD: [--keep WITHIN_POPULATION_IIDS] [--hbd-file GENOMEWIDE.hbd.gz] [--outside skip|error]
            Writes 39 files under HIST. Use --min-cm 3 for the reported Armenian study threshold.
        """ + HapNeModelCli.HELP + HapNeOriginal.HELP;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (Set.of("predict","fit-constant","fit-history").contains(op)) return HapNeModelCli.run(args,out,err);
        if (op.equals("original") || op.equals("original-hist")) return HapNeOriginal.run(op,rest,out,err);
        try {
            Set<String> keys=switch(op) {
                case "histogram" -> Set.of("out","segments","ibd-file","hbd-file","keep","build","cm-column","min-cm","include-hbd","missing-regions","outside");
                case "split-vcf" -> Set.of("out","vcf","build","keep","min-maf");
                default -> throw new IllegalArgumentException("Unknown HapNe-IBD operation " + op);
            };
            var opts=options(rest,keys);
            var warnings=new ArrayList<String>();
            int[] rc={0};
            externalTransaction(opts,"hapne-ibd " + op,(dir,manifest)->{
                Path products=Files.createDirectory(dir.resolve("products"));
                try {
                    String build=required(opts,"build");
                    var arms=HapNeRegions.read(build);
                    manifest.put("genome_build",build);
                    manifest.put("hapne_release","1.20240807");
                    if (op.equals("split-vcf")) HapNeVcf.split(opts,arms,products,manifest,warnings);
                    else HapNeHistogram.write(opts,arms,products,manifest,warnings);
                } catch (NoSuchFileException missing) {
                    rc[0]=3;warnings.add("SKIP3. Missing input " + missing.getFile() + ". Restore the named input and rerun in a new --out directory.");
                } catch (IOException | IllegalArgumentException invalid) {
                    rc[0]=2;warnings.add("FAIL2. " + invalid.getMessage() + ". Correct the inputs or options and rerun in a new --out directory.");
                }
                if (rc[0]==0) try (var files=Files.list(products)) {
                    for (Path f : files.toList()) Files.move(f,dir.resolve(f.getFileName()));
                }
                removeTree(products);
                String status=rc[0]==3?"skipped":rc[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+rc[0]+"}\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# HapNe-IBD "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            if (rc[0]==0) out.println("Wrote HapNe-IBD "+op+" results to "+opts.get("out"));
            return rc[0];
        } catch (Exception failure) { err.println("FAIL2. "+failure.getMessage()+". See hapne-ibd --help."); return 2; }
    }

    static Path file(String path) throws IOException {
        Path p=Path.of(path);
        if (!Files.exists(p)) throw new NoSuchFileException(path);
        if (!Files.isRegularFile(p)) throw new IOException("Expected a regular file at "+path);
        return p;
    }
}
