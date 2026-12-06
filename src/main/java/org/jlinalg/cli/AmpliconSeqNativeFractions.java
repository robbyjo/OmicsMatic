package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;

/** Match per-library four-base pileups to allele-specific calls, as in add_pileup_allele_fractions.R. */
final class AmpliconSeqNativeFractions {
    private AmpliconSeqNativeFractions() {}
    private static final List<String> LOCUS=List.of("ID","Amplicon","Chromosome","Position");
    private static final List<String> FIELDS=List.of("Depth (pileup)","Alt depth (pileup)",AmpliconSeqNative.VAF);
    private record Measurement(String depth,String alt,String fraction) {}

    static void run(AmpliconSeqNative.Table calls,Path pileup,Path out,AmpliconSeqNative.Diagnostics diag,
                    Map<String,Object> info) throws IOException {
        int[] loci=AmpliconSeqNative.columns(calls.header(),LOCUS);
        int ref=AmpliconSeqNative.column(calls.header(),"Ref"), alt=AmpliconSeqNative.column(calls.header(),"Alt");
        var wanted=new HashSet<List<String>>();
        var alleles=new HashSet<List<String>>();
        for (List<String> call : calls.rows()) {
            List<String> location=AmpliconSeqNative.key(call,loci);
            wanted.add(location);
            alleles.add(allele(location,call.get(ref),call.get(alt)));
        }
        Map<List<String>,List<Measurement>> observations=new HashMap<>();
        AmpliconSeqNative.stream(pileup,header->{
            int[] pk=AmpliconSeqNative.columns(header,LOCUS);
            int refBase=AmpliconSeqNative.column(header,"Reference base"), depth=AmpliconSeqNative.column(header,"Depth");
            int first=AmpliconSeqNative.column(header,"A count"), last=AmpliconSeqNative.column(header,"T count");
            // Original tidyselect spans the columns from A count through T count in physical order.
            int dir=first<=last ? 1 : -1;
            return row->{
                List<String> pos=AmpliconSeqNative.key(row,pk);
                if (!wanted.contains(pos)) return;
                Integer dp=integer(row.get(depth),diag);
                for (int i=first; ; i+=dir) {
                    String base=header.get(i).replaceFirst(" count$","");
                    List<String> key=allele(pos,row.get(refBase),base);
                    if (alleles.contains(key)) {
                        Integer count=integer(row.get(i),diag);
                        double f=dp==null || count==null ? Double.NaN : (double)count / dp;
                        observations.computeIfAbsent(key,k->new ArrayList<>()).add(new Measurement(
                                dp==null ? "" : dp.toString(),count==null ? "" : count.toString(),AmpliconSeqNative.formatted(f)));
                    }
                    if (i==last) break;
                }
            };
        });
        int matched=0, rows=0;
        try (var w=Files.newBufferedWriter(out.resolve("variants.tsv"))) {
            List<String> header=new ArrayList<>(calls.header());
            for (String name : FIELDS) {
                int idx=calls.header().indexOf(name);
                if (idx>=0) header.set(idx,name+".x");
                header.add(idx>=0 ? name+".y" : name);
            }
            if (new HashSet<>(header).size()!=header.size()) throw new IOException("Ambiguous pileup output columns after joining variant input.");
            AmpliconSeqNative.record(w,header);
            for (List<String> call : calls.rows()) {
                List<String> k=allele(AmpliconSeqNative.key(call,loci),call.get(ref),call.get(alt));
                List<Measurement> hit=observations.get(k);
                if (hit==null) {
                    AmpliconSeqNative.record(w,concat(call,Collections.nCopies(3,"")));
                    rows++;
                } else {
                    matched++;
                    for (Measurement m : hit) {
                        AmpliconSeqNative.record(w,concat(call,List.of(m.depth,m.alt,m.fraction)));
                        rows++;
                    }
                }
            }
        }
        if (rows>calls.rows().size()) diag.warnings.add("Repeated matching pileups expanded output rows in the original left join.");
        info.put("matched_input_rows",matched);
        info.put("output_rows",rows);
    }

    private static List<String> allele(List<String> locus,String ref,String alt) {
        return concat(locus,List.of(ref,alt));
    }

    private static List<String> concat(List<String> a,List<String> b) {
        List<String> row=new ArrayList<>(a.size()+b.size());
        row.addAll(a);
        row.addAll(b);
        return row;
    }

    private static Integer integer(String s, AmpliconSeqNative.Diagnostics diag) {
        if (s.isEmpty()) return null;
        try {
            int value=Integer.parseInt(s);
            if (value!=Integer.MIN_VALUE) return value;
        } catch (NumberFormatException ignored) { /* Record readr's missing-integer outcome. */ }
        diag.invalid++;
        return null;
    }
}
