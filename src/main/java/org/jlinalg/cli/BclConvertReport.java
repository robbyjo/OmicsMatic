/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;

/** Reviews pass-filter yield and barcode assignments from a BCL Convert report. */
final class BclConvertReport {
    private BclConvertReport() {}
    private static final String READS="# Reads", PERFECT="# Perfect Index Reads", ONE="# One Mismatch Index Reads",
            TWO="# Two Mismatch Index Reads", Q30="# of >= Q30 Bases (PF)";
    private static final String HELP="""
            bcl-convert report --input Reports/Demultiplex_Stats.csv --out NEW
            Read original BCL Convert demultiplexing statistics. rows.tsv preserves each original field.
            summary.tsv reports run, lane and sample pass-filter yield, assigned/Undetermined counts
            and assigned barcode match counts. Fractions range from 0 to 1. NA means unavailable.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP); return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("input","out"));
            Path input=Path.of(FollowupSupport.required(opts,"input"));
            return VariantScoreAnalysis.execute("BCL Convert","report",opts,out,err,
                    (dir,manifest,warnings)->read(input,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See bcl-convert report --help.");
            return 2;
        }
    }

    private record SampleIndex(int lane,String sample,String index) {}
    private record Yield(long reads,Long perfect,Long one,Long two,Long q30,boolean undetermined) {}

    private static final class OptionalCount {
        long total;
        boolean known;
        OptionalCount(boolean known) { this.known=known; }
        void add(Long amount) {
            if (amount==null) known=false;
            else total=Math.addExact(total,amount);
        }
        String text() { return known ? Long.toString(total) : "NA"; }
    }

    private static final class Total {
        long reads,assigned,undetermined,rows;
        final OptionalCount perfect,one,two,q30;
        Total(Set<String> columns) {
            perfect=new OptionalCount(columns.contains(PERFECT));
            one=new OptionalCount(columns.contains(ONE));
            two=new OptionalCount(columns.contains(TWO));
            q30=new OptionalCount(columns.contains(Q30));
        }
        void add(Yield row) {
            rows++;
            reads=Math.addExact(reads,row.reads());
            q30.add(row.q30());
            if (row.undetermined()) undetermined=Math.addExact(undetermined,row.reads());
            else {
                assigned=Math.addExact(assigned,row.reads());
                perfect.add(row.perfect());
                one.add(row.one());
                two.add(row.two());
            }
        }
        void write(VariantScoreAnalysis.TableWriter writer,String level,String id) throws IOException {
            String fraction=reads==0 ? "NA" : BigDecimal.valueOf(assigned)
                    .divide(BigDecimal.valueOf(reads),MathContext.DECIMAL128).stripTrailingZeros().toPlainString();
            writer.printRecord(level,id,rows,reads,assigned,undetermined,fraction,perfect.text(),one.text(),two.text(),q30.text());
        }
    }

    private static Long count(CSVRecord row,String field,boolean required) throws IOException {
        String s=row.isMapped(field) ? row.get(field).strip() : "";
        if (!required && (s.isEmpty() || s.equalsIgnoreCase("NA") || s.equals("."))) return null;
        try {
            long n=Long.parseLong(s);
            if (n>=0) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a nonnegative integer in "+field+" at report row "+row.getRecordNumber());
    }

    private static void read(Path input,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String before=FollowupSupport.hash(input);
        try (BufferedReader reader=FollowupSupport.textReader(input)) {
            reader.mark(1);
            if (reader.read()!=0xfeff) reader.reset();
            CSVFormat fmt=CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true)
                    .setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW).get();
            try (CSVParser csv=fmt.parse(reader)) {
                var headers=csv.getHeaderNames();
                var columns=Set.copyOf(headers);
                if (!columns.containsAll(Set.of("Lane","SampleID","Index",READS,PERFECT,ONE)))
                    throw new IOException("Supply the lane-level Demultiplex_Stats.csv containing Lane, SampleID, Index and read-count columns");
                var run=new Total(columns);
                Map<Integer,Total> lanes=new TreeMap<>();
                Map<String,Total> samples=new LinkedHashMap<>();
                var seen=new HashSet<SampleIndex>();
                try (var output=VariantScoreAnalysis.output(dir,"rows.tsv",headers.toArray(String[]::new));
                     var summary=VariantScoreAnalysis.output(dir,"summary.tsv","level","id","source_rows","pf_reads",
                         "assigned_pf_reads","undetermined_pf_reads","assigned_fraction","assigned_perfect_index_reads",
                         "assigned_one_mismatch_index_reads","assigned_two_mismatch_index_reads","q30_pf_bases")) {
                    for (CSVRecord row:csv) {
                        if (!row.isConsistent()) throw new IOException("Column count differs from header at report row "+row.getRecordNumber());
                        long laneValue=count(row,"Lane",true);
                        if (laneValue==0 || laneValue>Integer.MAX_VALUE) throw new IOException("Invalid lane at row "+row.getRecordNumber());
                        int lane=(int)laneValue;
                        String sample=row.get("SampleID"), index=row.get("Index");
                        if (sample.isBlank()) throw new IOException("Blank SampleID at row "+row.getRecordNumber());
                        if (!seen.add(new SampleIndex(lane,sample,index)))
                            throw new IOException("Duplicate lane, sample and index at report row "+row.getRecordNumber());
                        long reads=count(row,READS,true);
                        Long perfect=count(row,PERFECT,false), one=count(row,ONE,false), two=count(row,TWO,false);
                        var y=new Yield(reads,perfect,one,two,count(row,Q30,false),sample.equals("Undetermined"));
                        if (!y.undetermined()) {
                            long matched=Math.addExact(Objects.requireNonNullElse(perfect,0L),Objects.requireNonNullElse(one,0L));
                            if (Math.addExact(matched,Objects.requireNonNullElse(two,0L))>reads)
                                throw new IOException("Barcode class counts exceed assigned reads at row "+row.getRecordNumber());
                        }
                        output.printRecord((Object[])row.values());
                        run.add(y);
                        lanes.computeIfAbsent(lane,k->new Total(columns)).add(y);
                        samples.computeIfAbsent(sample,k->new Total(columns)).add(y);
                    }
                    if (run.rows==0) throw new IOException("No lane/sample records in the report");
                    run.write(summary,"run","all");
                    for (var lane:lanes.entrySet()) lane.getValue().write(summary,"lane",lane.getKey().toString());
                    for (var sample:samples.entrySet()) sample.getValue().write(summary,"sample",sample.getKey());
                }
                manifest.put("source_rows",run.rows);
                manifest.put("lanes",lanes.size());
                manifest.put("sample_ids_including_undetermined",samples.size());
                manifest.put("input_sha256",before);
                manifest.put("source_columns",headers);
                if (run.reads==0) warnings.add("Reported run yield is zero. Assignment fraction is NA; inspect the original report and the run status.");
                else if (run.assigned==0) warnings.add("Every reported PF read is Undetermined. Review sample-sheet indexes, index orientation and the original run reports.");
                if (!samples.containsKey("Undetermined")) warnings.add("The report contains no Undetermined sample row. Assignment fractions describe only the rows supplied; check that the report is complete.");
            }
        }
        if (!before.equals(FollowupSupport.hash(input))) throw new IOException("Source report changed during analysis");
    }
}
