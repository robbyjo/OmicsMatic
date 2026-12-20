/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import java.util.function.ToLongFunction;
import org.apache.commons.csv.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Per-sample barcode ranks and three rounds of well statistics for Parse expression exports. */
final class TrailmakerRanks {
    record Cell(String id, String sample, int genes, long transcripts, long reads, boolean keep) {}
    private static final class Totals {
        long cells, transcripts, reads;
        void add(Cell c) {
            cells++;
            transcripts=Math.addExact(transcripts,c.transcripts);
            reads=Math.addExact(reads,c.reads);
        }
    }

    private final Map<String,List<Cell>> samples=new TreeMap<>();
    private final Map<String,Totals> wells=new TreeMap<>();
    private final Map<String,Long> cutoffs=new HashMap<>();
    private final Set<String> ids=new HashSet<>();
    private final boolean unfiltered;
    long retained;

    TrailmakerRanks(Map<String,String> opts,Map<String,Object> meta) throws IOException {
        String stage=FollowupSupport.required(opts,"stage");
        if (!Set.of("filtered","unfiltered").contains(stage))
            throw new IOException("Declare --stage filtered or unfiltered for the input");
        unfiltered=stage.equals("unfiltered");
        if (opts.containsKey("cutoffs")) {
            if (!unfiltered) throw new IOException("Use --cutoffs only with unfiltered input");
            var f=input(opts,"cutoffs");
            try (var table=open(f.path(),"sample","min_transcripts")) {
                for (var r:table) {
                    String name=field(r,"sample");
                    long min=Long.parseLong(field(r,"min_transcripts"));
                    if (min<10 || cutoffs.put(name,min)!=null)
                        throw new IOException("Use one minimum of at least 10 per sample");
                }
            }
            if (cutoffs.isEmpty()) throw new IOException("Empty cutoff table");
            f.check();
            meta.put("cutoffs_sha256",f.sha256());
        }
    }

    String resultStage() {
        return unfiltered && cutoffs.isEmpty() ? "unfiltered" : "filtered";
    }

    static CSVParser csv(Path file) throws IOException {
        var parser=CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreEmptyLines(false).setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW).get()
                .parse(FollowupSupport.textReader(file));
        return parser;
    }

    static String text(CSVRecord row,String key) throws IOException {
        if (!row.isConsistent() || !row.isSet(key)) throw new IOException("Missing or incomplete CSV column "+key);
        String s=row.get(key);
        if (s.isBlank() || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check "+key+" at CSV record "+row.getRecordNumber());
        return s;
    }

    Cell add(CSVRecord r,String library) throws IOException {
        String name=text(r,"sample"), id=text(r,"bc_wells");
        if (!library.equals("combined")) {
            String suffix="__"+library;
            if (id.contains("__")) {
                if (!id.endsWith(suffix) || id.indexOf("__")!=id.length()-suffix.length())
                    throw new IOException("Barcode suffix disagrees with sublibrary "+library);
            } else id+=suffix;
        }
        if (!ids.add(id)) throw new IOException("Repeated qualified bc_wells. Separate sublibraries and check the manifest");
        int genes=Integer.parseInt(text(r,"gene_count"));
        long umi=Long.parseLong(text(r,"tscp_count")), reads=Long.parseLong(text(r,"mread_count"));
        if (genes<0 || umi<genes || reads<0) throw new IOException("Check reported gene, transcript and read counts");
        if (!cutoffs.isEmpty() && !cutoffs.containsKey(name)) throw new IOException("Missing cutoff for "+name);
        boolean pass=!unfiltered || umi>=cutoffs.getOrDefault(name,10L);
        var group=samples.computeIfAbsent(name,k->new ArrayList<>());
        var c=new Cell(id,group.isEmpty()?name:group.get(0).sample,genes,umi,reads,pass);
        group.add(c);
        if (pass) retained++;
        for (int i=1;i<=3;i++) {
            String well=text(r,"bc"+i+"_well");
            var sums=wells.computeIfAbsent(i+"\t"+well,k->new Totals());
            if (pass) sums.add(c);
        }
        return c;
    }

    private static String median(List<Cell> rows,int n,ToLongFunction<Cell> metric) {
        if (n==0) return "";
        long[] v=new long[n];
        int i=0;
        for (var row:rows) if (row.keep) v[i++]=metric.applyAsLong(row);
        Arrays.sort(v);
        return BigDecimal.valueOf(v[(n-1)/2]).add(BigDecimal.valueOf(v[n/2]))
                .divide(BigDecimal.valueOf(2)).toPlainString();
    }

    void write(Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        if (ids.isEmpty()) throw new IOException("No barcode metadata");
        if (!cutoffs.isEmpty() && !cutoffs.keySet().equals(samples.keySet()))
            throw new IOException("Cutoff samples must exactly match the input");
        try (var summary=output(dir,"samples.tsv","sample","cells","transcripts","reads","median_genes",
                        "median_transcripts","median_reads");
             var ranks=output(dir,"ranks.tsv","sample","rank","bc_wells","genes","transcripts","reads","pass");
             var plates=output(dir,"wells.tsv","round","well","cells","transcripts","reads")) {
            for (var entry:samples.entrySet()) {
                var group=entry.getValue();
                group.sort(Comparator.comparingLong(Cell::transcripts).reversed());
                int rank=0;
                var total=new Totals();
                for (var c:group) {
                    if (c.keep) total.add(c);
                    ranks.printRecord(c.sample,++rank,c.id,c.genes,c.transcripts,c.reads,c.keep);
                }
                int n=Math.toIntExact(total.cells);
                summary.printRecord(entry.getKey(),n,total.transcripts,total.reads,
                        median(group,n,Cell::genes),median(group,n,Cell::transcripts),median(group,n,Cell::reads));
            }
            for (var entry:wells.entrySet()) {
                var v=entry.getValue();
                plates.printRecord(entry.getKey().substring(0,1),entry.getKey().substring(2),v.cells,v.transcripts,v.reads);
            }
        }
        meta.put("samples",samples.size());
        meta.put("barcodes",ids.size());
        meta.put("retained",retained);
        meta.put("result_stage",resultStage());
        if (retained==0) warnings.add("NO_RESULT. No retained barcodes. Review input stage and transcript thresholds.");
        if (unfiltered && cutoffs.isEmpty()) warnings.add("Unfiltered output uses a ten-transcript minimum. "
                +"These are candidate barcodes. Supply reviewed per-sample cutoffs for an explicit selection.");
        if (!cutoffs.isEmpty()) warnings.add("Selection uses supplied inclusive transcript cutoffs. Check ties at the boundary.");
    }

    static int run(String mode,Map<String,String> opts,PrintStream out,PrintStream err) {
        return execute("splitpipe",mode,Map.of("out",FollowupSupport.required(opts,"out")),out,err,
                (dir,m,w)->{
                    m.put("options",opts);
                    w.add("Original Trailmaker execution skipped. Use matching Parse expression exports. "
                            +"FASTQ alignment, barcode correction, molecule deduplication and automatic cell calling "
                            +"remain upstream. See trailmaker.md.");
                    var ranks=new TrailmakerRanks(opts,m);
                    if (mode.equals("ranks")) {
                        var f=input(opts,"cells");
                        m.put("cells_sha256",f.sha256());
                        try (var t=csv(f.path())) {
                            for (var row:t) ranks.add(row,"combined");
                        }
                        f.check();
                        w.add("Metadata only. No molecule counts were checked against the expression matrix.");
                    } else TrailmakerDge.combine(ranks,opts,dir,m,w);
                    ranks.write(dir,m,w);
                });
    }
}
