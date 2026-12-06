/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class PlotsrInspectCli {
    private PlotsrInspectCli() { }
    private static final String HELP = """
        plotsr inspect|draw --genomes GENOMES.txt (--sr ALIGNMENT ... | --bp BEDPE ...) --out NEW_DIR
        Supply SyRI or BEDPE files in adjacent-genome order. Use --input-root DIR for paths in the genome manifest.
        Inspect writes blocks.tsv, homologs.tsv and counts.tsv. Draw also writes plot.svg using native Java.
        Select with -s MIN_SIZE, --chr NAME (repeatable), --chrord FILE, --reg GENOME:CHR:START-END,
          --rtr, --itx, --nosyn, --noinv, --notr, --nodup and -R. The default size is 10000.
        Draw supports -v for vertical chromosomes and -S for genome spacing. Use plotsr render for
        original Matplotlib presentation, tracks, markers, custom layout and PDF/PNG output.
        The two starts in BEDPE are converted to 1-based coordinates. Query endpoints keep plotting orientation.
        """;
    static int run(String[] args, PrintStream out, PrintStream err) { return execute(args,out,err,false); }
    static int draw(String[] args, PrintStream out, PrintStream err) { return execute(args,out,err,true); }

    private static int execute(String[] args, PrintStream out, PrintStream err, boolean draw) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var request = PlotsrCli.parse(args);
            String stageName = draw ? "draw" : "inspect";
            int[] code = {0};
            FollowupSupport.transaction(request.options(),"plotsr-"+stageName,(stage,manifest) -> {
                Set<String> messages = new LinkedHashSet<>();
                var hashes = new LinkedHashMap<String,String>();
                try {
                    var supported = new HashSet<>(Set.of("out","genomes","input-root","chrord","reg","rtr","itx","nosyn","noinv","notr","nodup","s","R"));
                    if (draw) supported.addAll(List.of("S","v"));
                    for (String key : request.options().keySet()) {
                        if (!supported.contains(key)) throw new IOException("Option " + key + " is unavailable for native " + stageName + ". Use plotsr render for original figure options.");
                    }
                    var selected = PlotsrBlocks.select(request,hashes,messages);
                    if (draw) PlotsrSvg.write(stage.resolve("plot.svg"),selected,request.options());
                    writeReports(stage,selected);
                    for (var input : hashes.entrySet()) {
                        try {
                            if (!FollowupSupport.hash(Path.of(input.getKey())).equals(input.getValue()))
                                throw new IOException("Input changed while calculating the result: " + input.getKey());
                        } catch (NoSuchFileException | AccessDeniedException changed) {
                            throw new IOException("Input became unavailable during the analysis: " + input.getKey(),changed);
                        }
                    }
                    manifest.put("source_release","plotsr 1.0.0");
                    manifest.put("coordinate_system","one-based inclusive; query endpoints oriented for plotting");
                    manifest.put("genomes",selected.genomes().stream().map(PlotsrGenomes.Genome::id).toList());
                    manifest.put("alignments",request.pairFiles().stream().map(Path::toString).toList());
                    manifest.put("selected_chromosomes",request.chromosomes());
                    manifest.put("blocks",selected.pairs().stream().mapToLong(List::size).sum());
                    manifest.put("analysis_status",messages.isEmpty() ? "completed" : "completed-with-warnings");
                } catch (IOException | IllegalArgumentException error) {
                    for (String name : List.of("plot.svg","blocks.tsv","homologs.tsv","counts.tsv")) Files.deleteIfExists(stage.resolve(name));
                    boolean missing=error instanceof NoSuchFileException || error instanceof AccessDeniedException;
                    code[0]=missing ? 3 : 2;
                    manifest.put("analysis_status",missing ? "skipped" : "failed");
                    messages.add((missing ? "SKIP3. " : "FAIL2. ") + error.getMessage()
                        + " Check the genome table, chromosome lengths, adjacent alignment order and selection. Retry in a new output directory.");
                }
                manifest.put("input_sha256",hashes);
                if (!messages.isEmpty()) {
                    String text=String.join("\n",messages)+"\n";
                    Files.writeString(stage.resolve("WARNINGS.md"),text);
                    err.print(text);
                }
            });
            if (code[0]==0) out.println("Wrote plotsr " + stageName + " results to " + request.options().get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". Check plotsr --help and choose a new output directory.");
            return 2;
        }
    }

    private static void writeReports(Path stage, PlotsrBlocks.Selection s) throws IOException {
        try (var blocks=Files.newBufferedWriter(stage.resolve("blocks.tsv")); var counts=Files.newBufferedWriter(stage.resolve("counts.tsv"))) {
            blocks.write("pair_index\treference_genome\tquery_genome\treference_chr\treference_start\treference_end\tquery_chr\tquery_start\tquery_end\ttype\n");
            counts.write("pair_index\treference_genome\tquery_genome\ttype\tblocks\n");
            for (int i=0; i<s.pairs().size(); i++) {
                String pair=(i+1)+"\t"+s.genomes().get(i).id()+"\t"+s.genomes().get(i+1).id()+"\t";
                Map<String,Integer> byType=new HashMap<>();
                for (var b : s.pairs().get(i)) {
                    blocks.write(pair+b.a()+"\t"+b.a0()+"\t"+b.a1()+"\t"+b.b()+"\t"+b.b0()+"\t"+b.b1()+"\t"+b.type()+"\n");
                    byType.merge(b.type(),1,Integer::sum);
                }
                for (String type : List.of("SYN","INV","TRANS","INVTR","DUP","INVDP")) counts.write(pair+type+"\t"+byType.getOrDefault(type,0)+"\n");
            }
        }
        try (var hom=Files.newBufferedWriter(stage.resolve("homologs.tsv"))) {
            hom.write("group\tgenome_index\tgenome\tchromosome\tlength_bp\n");
            for (var group : s.groups()) for (int i=0; i<group.size(); i++) {
                var genome=s.genomes().get(i);
                Long length=genome.lengths().get(group.get(i));
                if (length==null) throw new IOException("Missing chromosome length for " + group.get(i) + " in " + genome.id());
                hom.write(group.get(0)+"\t"+(i+1)+"\t"+genome.id()+"\t"+group.get(i)+"\t"+length+"\n");
            }
        }
    }
}
