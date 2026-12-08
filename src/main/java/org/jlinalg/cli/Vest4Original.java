/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class Vest4Original {
    static final String HELP = """
        vest4 original --input VARIANTS.tsv|VCF[.gz] --build GRCh37|GRCh38 --out NEW
          [--runtime-dir DIR] [--python FILE] [--modules-dir DIR] [--threads N] [--timeout-seconds N]
          Runs local OpenCRAVAT 3.2.4, original VEST 4.5.2 / data 4.0.0 and GENCODE 47.
          Supply an installed runtime with permission to use the VEST database.
          annotations.tsv gives the original maximum. transcripts.tsv preserves each scored transcript.
          See docs/literature/vest4/ORIGINAL.md for installation and interpretation.
        """;
    private static final Set<String> OPTIONS = Set.of("input","build","out","runtime-dir","modules-dir","python","threads","timeout-seconds");
    private Vest4Original() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            Map<String,String> options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("VEST4", "original", options, out, err,
                    (work, manifest, warnings) -> annotate(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See vest4 original --help.");
            return 2;
        }
    }

    private static void stop(Process process) {
        var children=process.descendants().toList();
        process.destroyForcibly();
        for (var child: children) if (child.isAlive()) child.destroyForcibly();
    }

    private static void annotate(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String build = BayesDelInputs.build(FollowupSupport.required(options,"build"));
        Path input = Path.of(FollowupSupport.required(options,"input"));
        var variants = BayesDelInputs.read(input, build);
        int threads = FollowupSupport.integer(options,"threads",1,1,128);
        int seconds = FollowupSupport.integer(options,"timeout-seconds",7200,1,604800);
        String defaultRuntime = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","vest4","4.5.2").toString();
        Path runtime = Path.of(options.getOrDefault("runtime-dir",defaultRuntime)).toAbsolutePath();
        Path modules = Path.of(options.getOrDefault("modules-dir",runtime.resolve("modules").toString())).toAbsolutePath();
        String python = options.getOrDefault("python",runtime.resolve("bin/python").toString());
        if (!Files.isDirectory(modules))
            throw new VariantScoreAnalysis.Unavailable("Supply the installed VEST4 module database with --runtime-dir or --modules-dir");
        String executable = FollowupSupport.executable(python);
        if (!Files.isRegularFile(Path.of(executable)) || !Files.isExecutable(Path.of(executable)))
            throw new VariantScoreAnalysis.Unavailable("Supply the OpenCRAVAT 3.2.4 interpreter with --python or --runtime-dir");
        Path original = Files.createDirectory(work.resolve("original"));
        try (var table = VariantScoreAnalysis.output(original,"input.tsv","query_row","alt_index","id","chrom","pos","ref","alt","reason");
             var vcf = Files.newBufferedWriter(original.resolve("variants.vcf"))) {
            vcf.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
            int n=0;
            for (var q : variants.queries()) {
                n++;
                var key=q.key();
                String reason=variants.sites().get(key).reason;
                table.printRecord(q.row(),q.altIndex(),q.id(),q.chrom(),key.pos(),key.ref(),key.alt(),reason);
                if (reason==null) {
                    String contig=key.chr().equals("MT")?"M":key.chr();
                    vcf.write("chr"+contig+"\t"+key.pos()+"\tV"+n+"\t"+key.ref()+"\t"+key.alt()+"\t.\t.\t.\n");
                }
            }
        }
        Path script = work.resolve("vest4-original.py");
        try (InputStream embedded = Vest4Original.class.getResourceAsStream("/org/jlinalg/cli/vest4-original.py")) {
            if (embedded == null) throw new IOException("Packaged VEST4 worker missing");
            Files.copy(embedded,script);
        }
        var command = List.of(executable,"-B",script.toAbsolutePath().toString(),modules.toString(),
                build.equals("GRCh38")?"hg38":"hg19",Integer.toString(threads),Integer.toString(seconds));
        Path log=original.resolve("worker.log");
        var process=new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        int code;
        try {
            if (!process.waitFor(seconds + 10L,java.util.concurrent.TimeUnit.SECONDS)) {
                stop(process);
                throw new IOException("VEST4 worker exceeded --timeout-seconds plus cleanup grace; split the input or increase the timeout");
            }
            code=process.exitValue();
        }
        catch (InterruptedException ex) {
            stop(process); throw ex;
        }
        if (code!=0) {
            String message;
            try (var lines=Files.lines(log)) { message=lines.reduce((a,b)->b).orElse("VEST4 worker failed"); }
            if (code==3) throw new VariantScoreAnalysis.Unavailable(message);
            throw new IOException(message);
        }
        Files.delete(script);
        JsonObject summary=JsonParser.parseString(Files.readString(work.resolve("source-summary.json"))).getAsJsonObject();
        if (summary.get("input_alleles").getAsInt()!=variants.queries().size()) throw new IOException("Incomplete original annotation table");
        for (var entry : summary.getAsJsonObject("states").entrySet()) {
            if (!entry.getKey().equals("scored")) warnings.add("WARNING. "+entry.getValue()+" allele(s) have status "+entry.getKey()
                +". Inspect annotations.tsv and check the assembly, alleles and available transcript consequences.");
        }
        if (summary.get("upstream_input_errors").getAsInt()>0)
            warnings.add("WARNING. OpenCRAVAT reported input conversion errors. Inspect original/result.err and the unmapped allele rows.");
        manifest.put("assembly",build); manifest.put("input_sha256",FollowupSupport.hash(input));
        manifest.put("opencravat_version","3.2.4"); manifest.put("vest_module","4.5.2"); manifest.put("vest_data","4.0.0");
        manifest.put("genome_mapper","hg38 1.47.1"); manifest.put("input_alleles",variants.queries().size());
    }
}
