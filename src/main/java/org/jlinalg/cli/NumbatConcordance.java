/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import org.jlinalg.genetics.GenomicIntervals;
import org.jlinalg.genetics.GenomicIntervals.Index;
import org.jlinalg.genetics.GenomicIntervals.Interval;

/** Base-weighted concordance of CNV ranges as in Numbat evaluate_calls and compare_segs. */
final class NumbatConcordance {
    private NumbatConcordance() {}

    private static List<Interval> read(BufferedReader reader, boolean gaps, String state) throws IOException {
        String left=gaps?"start":"seg_start", right=gaps?"end":"seg_end";
        List<String> header=ExpansionHunterCli.header(reader.readLine(),"CHROM",left,right);
        int chr=header.indexOf("CHROM"), a=header.indexOf(left), b=header.indexOf(right);
        int stateIndex=header.indexOf("cnv_state");
        if (!gaps && !state.equals("all") && stateIndex<0)
            throw new IOException("--state requires a cnv_state column in each segment table.");
        List<Interval> result=new ArrayList<>();
        var sampleIds=new HashSet<String>();
        int sample=header.indexOf("sample");
        String line; long row=1;
        while ((line=reader.readLine())!=null) {
            row++;
            if (line.isBlank()) continue;
            String[] fields=line.split("\t",-1);
            if (fields.length!=header.size() || fields[chr].isBlank())
                throw new IOException("Invalid TSV field count or blank CHROM at row "+row);
            if (!gaps && sample>=0) {
                sampleIds.add(fields[sample]);
                if (sampleIds.size()>1) throw new IOException("Compare one specimen at a time. Split the input by sample before pooling base counts.");
            }
            long start=ExpansionHunterCli.count(fields[a],left), end=ExpansionHunterCli.count(fields[b],right);
            // Add one to the inclusive end. Keep coordinate zero, including any as distributed in a gap table.
            if (start>end || end>Integer.MAX_VALUE || end-start>=Integer.MAX_VALUE)
                throw new IOException("Require inclusive start <= end and coordinates/width within the original IRanges integer range, row "+row);
            if (!gaps && !state.equals("all")) {
                String value=fields[stateIndex];
                if (value.isBlank() || value.equals("NA")) continue;
                if (state.equals("nonneutral")?value.equals("neu"):!state.equals(value)) continue;
            }
            result.add(new Interval(fields[chr],start,end+1,"row"+row,"."));
        }
        return result;
    }

    private static List<Interval> input(Map<String,String> options,String key,Map<String,Object> meta,String state) throws IOException {
        try (var reader=FollowupSupport.textReader(ExpansionHunterCli.input(options,key,meta))) {
            return read(reader,key.equals("gaps"),state);
        }
    }

    private static List<Interval> reduced(List<Interval> ranges, Index gapIndex) {
        List<Interval> answer=new ArrayList<>();
        for (var merged:GenomicIntervals.merge(ranges,0,false))
            answer.addAll(GenomicIntervals.subtract(merged.interval(),gapIndex,false));
        return answer;
    }

    private static final class Counts {
        long truth,calls,overlap;
        void add(Counts c) {
            truth=Math.addExact(truth,c.truth); calls=Math.addExact(calls,c.calls); overlap=Math.addExact(overlap,c.overlap);
        }
        long union() { return Math.addExact(truth-overlap,calls); }
        double precision() { return (double)overlap/calls; }
        double recall() { return (double)overlap/truth; }
        double jaccard() { return (double)overlap/union(); }
    }

    static void run(Map<String,String> options, Path work, Map<String,Object> meta, List<String> warnings) throws Exception {
        String state=options.getOrDefault("state","all"),gaps=options.get("gaps");
        if (state.isBlank()) throw new IOException("Choose all, nonneutral or an exact cnv_state label.");
        var truthInput=input(options,"truth",meta,state);
        var callsInput=input(options,"calls",meta,state);
        List<Interval> gapRows;
        if (gaps==null) {
            var stream=NumbatConcordance.class.getResourceAsStream("/org/jlinalg/numbat/gaps_hg38.tsv");
            if (stream==null) throw new IOException("Packaged Numbat GRCh38 gap table unavailable.");
            try (var reader=new BufferedReader(new InputStreamReader(stream,StandardCharsets.UTF_8))) {
                gapRows=read(reader,true,state);
            }
        } else gapRows=gaps.equals("none")?List.of():input(options,"gaps",meta,state);
        var gapIndex=new Index(gapRows);
        var truth=reduced(truthInput,gapIndex);
        var calls=reduced(callsInput,gapIndex);
        var truthIndex=new Index(truth);
        Map<String,Counts> chromosomes=new HashMap<>();
        for (Interval r:truth) chromosomes.computeIfAbsent(r.chromosome(),k->new Counts()).truth+=r.length();
        for (Interval r:calls) {
            Counts c=chromosomes.computeIfAbsent(r.chromosome(),k->new Counts());
            c.calls+=r.length(); c.overlap+=GenomicIntervals.coveredBases(r,truthIndex,false);
        }
        Counts total=new Counts();
        try (var per=VariantScoreAnalysis.output(work,"chromosomes.tsv","CHROM","truth_bp","call_bp","overlap_bp","union_bp","precision","recall","jaccard");
             var summary=VariantScoreAnalysis.output(work,"summary.tsv","truth_bp","call_bp","overlap_bp","union_bp","precision","recall","jaccard")) {
            for (String chrom:new TreeSet<>(chromosomes.keySet())) {
                Counts c=chromosomes.get(chrom); total.add(c);
                per.printRecord(chrom,c.truth,c.calls,c.overlap,c.union(),c.precision(),c.recall(),c.jaccard());
            }
            summary.printRecord(total.truth,total.calls,total.overlap,total.union(),total.precision(),total.recall(),total.jaccard());
        }
        if (total.truth==0 || total.calls==0) warnings.add("Empty selected or gap-masked ranges. A zero denominator produces NaN, as in Numbat. Check state, assembly and input coverage.");
        if (!gapRows.isEmpty() && (!truth.isEmpty() || !calls.isEmpty()) &&
                gapRows.stream().noneMatch(r->chromosomes.containsKey(r.chromosome())))
            warnings.add("No gap chromosome labels match the retained segments. Check assembly and contig naming before interpreting the scores.");
        meta.put("state_selection",state); meta.put("gap_profile",gaps==null?"numbat gaps_hg38":gaps.equals("none")?"none":"supplied");
        meta.put("input_truth_ranges_after_state_selection",truthInput.size()); meta.put("input_call_ranges_after_state_selection",callsInput.size());
        meta.put("gap_ranges",gapRows.size()); meta.put("coordinates","Inclusive start and end on matching CHROM labels");
    }
}
