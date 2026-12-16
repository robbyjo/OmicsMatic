/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Run the original R040 providers and expose both successful and failed projections. */
final class GwasLiftoverProvider {
    private GwasLiftoverProvider() {}

    static void run(String op, Map<String,String> opts, Map<String,Pin> inputs, Path dir,
                    Map<String,Object> manifest, List<String> warnings) throws Exception {
        boolean bcf = op.equals("bcftools"), genes = op.equals("transanno-genes");
        String tool = bcf ? "bcftools" : "transanno";
        String executable = FollowupSupport.executable(FollowupSupport.required(opts,tool));
        String format = genes ? FollowupSupport.required(opts,"format") : "vcf";
        if (genes && !Set.of("gtf","gff3").contains(format)) throw new IOException("Use --format gtf or gff3");
        int timeout = FollowupSupport.integer(opts,"timeout",3600,1,604800);
        Path original = inputs.get("input").path(), chain = inputs.get("chain").path();
        Path success = dir.resolve("mapped."+format), reject = dir.resolve("rejected."+format);
        long total = check(original,genes);
        if (total == 0) throw new IOException("Supply nonempty " + format + " records");
        var probe = dir.resolve("provider.txt");
        var versionArgs = bcf ? List.of(executable,"+liftover","--version") : List.of(executable,"--version");
        int rc = process(versionArgs,probe,dir,60);
        String version = Files.readString(probe);
        if (rc != 0 || !version.contains(bcf ? "plugin at 1.22 " : "transanno 0.4.5 "))
            throw new VariantScoreAnalysis.Unavailable(bcf
                    ? "Install matching BCFtools and bcftools-liftover-plugin 1.22. Check BCFTOOLS_PLUGINS"
                    : "Use transanno 0.4.5 from the public release");
        manifest.put("runtime",version.strip());
        List<String> cmd;
        if (genes) {
            cmd = List.of(executable,"liftgene","--chain",chain.toString(),"--format",format,
                    "--output",success.toString(),"--failed",reject.toString(),original.toString());
        } else {
            String from = inputs.get("source").path().toString(), to = inputs.get("target").path().toString();
            if (bcf) {
                var help = dir.resolve("plugin.txt");
                if (process(List.of(executable,"+liftover","-h"),help,dir,60) != 0
                        || !Files.readString(help).contains("version 2024-09-27"))
                    throw new VariantScoreAnalysis.Unavailable("Install the verified 2024-09-27 BCFtools liftover implementation");
                cmd = List.of(executable,"+liftover","-Ov","-o",success.toString(),original.toString(),"--",
                        "-s",from,"-f",to,"-c",chain.toString(),"--write-reject","--write-src","--reject",reject.toString());
            } else {
                cmd = List.of(executable,"liftvcf","--original-assembly",from,"--new-assembly",to,"--chain",
                        chain.toString(),"--vcf",original.toString(),"--output",success.toString(),"--fail",reject.toString());
            }
        }
        var log = dir.resolve("provider.log");
        int exit = process(cmd,log,dir,timeout);
        if (exit != 0) throw new IOException(tool + " exited " + exit + ". " + diagnostic(log));
        long ok = check(success,genes), failed = check(reject,genes);
        if (total != ok + failed) throw new IOException("Input and output " + (genes ? "gene" : "variant")
                + " counts disagree. Inspect the assembly, file structure and provider version");
        manifest.put("unit",genes ? "gene" : "variant");
        manifest.put("input_records",total);
        manifest.put("mapped",ok);
        manifest.put("rejected",failed);
        try (var report = output(dir,"summary.tsv","unit","input","mapped","rejected")) {
            report.printRecord(genes ? "gene" : "variant",total,ok,failed);
        }
        if (failed != 0) warnings.add("WARNING. " + failed + " of " + total + " records rejected. Inspect rejected." + format
                + " and confirm chain direction before proceeding.");
        if (genes) warnings.add("WARNING. Counts refer to top-level genes. Check provider.log and both files for partial transcript mappings.");
        else warnings.add(bcf
                ? "WARNING. Verify SRC fields, FLIP, SWAP and GWAS effect and frequency tags before using the unsorted VCF."
                : "WARNING. Check REF_CHANGED and missing FORMAT values. transanno can clear allele-specific statistics after a reference change. Review both raw VCFs.");
    }

    private static long check(Path file, boolean genes) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Expected output file " + file.getFileName());
        long count = 0;
        boolean header = false;
        int columns = 0;
        try (var t = FollowupSupport.textReader(file)) {
            String line;
            while ((line = t.readLine()) != null) {
                if (line.isBlank()) continue;
                if (line.startsWith("#")) {
                    if (!genes && line.startsWith("#CHROM\t")) {
                        if (header || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"))
                            throw new IOException("Invalid VCF header in " + file.getFileName());
                        header = true;
                        columns = line.split("\t",-1).length;
                    }
                    continue;
                }
                String[] f = line.split("\t",-1);
                if (genes) {
                    if (f.length != 9 || f[0].isBlank() || f[2].isBlank() || Long.parseLong(f[3]) < 1
                            || Long.parseLong(f[4]) < Long.parseLong(f[3]))
                        throw new IOException("Check nine-column gene annotations in " + file.getFileName());
                    if (f[2].equals("gene")) count++;
                } else {
                    if (!header || f.length != columns || f[0].isBlank() || Long.parseLong(f[1]) < 1
                            || f[3].isBlank() || f[4].isBlank())
                        throw new IOException("Check VCF structure in " + file.getFileName());
                    count++;
                }
            }
        }
        if (!genes && !header) throw new IOException("Missing VCF header in " + file.getFileName());
        return count;
    }
}
