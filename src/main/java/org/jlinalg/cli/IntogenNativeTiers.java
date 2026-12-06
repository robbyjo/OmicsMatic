/*
 * Java implementation of IntOGen v2023 create_tiers_drivers.py.
 * Original method copyright (c) 2020 Fundacio Institut de Recerca Biomedica (IRB Barcelona).
 * SPDX-License-Identifier: Apache-2.0
 */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.ToDoubleFunction;

/** IntOGen v2023's create_tiers_drivers.run on the computed Stouffer ranking table. */
final class IntogenNativeTiers {
    private IntogenNativeTiers() {}

    private record Row(String symbol,double q,double cgc,double rank,String[] fields) {}

    static Map<String,Object> write(Map<String,String> opts,Path out) throws IOException {
        String qName=opts.getOrDefault("q-column","QVALUE_stouffer_w"), cgcName=opts.getOrDefault("cgc-q-column","QVALUE_CGC_stouffer_w");
        double threshold=FollowupSupport.number(opts,"threshold",.01), rescue=FollowupSupport.number(opts,"threshold-cgc",.25);
        var names=List.of("SYMBOL","TIER","All_Bidders","Significant_Bidders",qName,cgcName,"RANKING","MUTS","SAMPLES",
                "wmis_cv","wnon_cv","wspl_cv","n_mis","n_non");
        List<Row> rows=new ArrayList<>();
        int[] index=new int[names.size()];
        try (var input=new IntogenNative.Table(Path.of(FollowupSupport.required(opts,"combined")),Set.of())) {
            for (int i=0;i<index.length;i++) if (i!=1) index[i]=input.index(names.get(i));
            String line;
            while ((line=input.next())!=null) {
                String[] fields=line.split("\t",-1);
                if (fields.length!=input.fields.size()) throw new IOException("Expected the full Stouffer output table at line "+input.line);
                rows.add(new Row(input.value(fields,index[0]),number(fields[index[4]]),number(fields[index[5]]),number(fields[index[6]]),fields));
            }
        }
        int sourceRows=rows.size();
        sort(rows,Row::q,false);
        rows.removeIf(r->!(r.q<.5));
        int eligible=rows.size();
        double maxRank=rows.stream().mapToDouble(Row::rank).filter(r->!Double.isNaN(r)).max().orElse(Double.NaN);
        // The source excludes every row tied for the highest ranking among q < 0.5.
        if (eligible<=1 || maxRank==0 || Double.isNaN(maxRank)) rows.clear();
        else rows.removeIf(r->!(r.rank<maxRank) || !Double.isFinite(r.q));
        sort(rows,Row::rank,true);
        double rejected=rows.size(), accepted=1;
        for (Row r:rows) if (r.q<=threshold) {rejected=r.rank+1;break;}
        sort(rows,Row::rank,false);
        for (Row r:rows) if (r.q>threshold) {accepted=r.rank-1;break;}
        var tiers=new HashMap<String,Integer>();
        var recovered=new HashSet<String>();
        var lastRank=new HashMap<String,Double>();
        var ambiguous=new HashSet<String>();
        int equalRankRows=0;
        double precedingRank=Double.NaN;
        for (Row row:rows) {
            int tier=4;
            if (row.rank<=accepted) tier=1;
            else if (row.rank<rejected && row.q<=threshold) tier=3;
            if (row.rank==precedingRank) equalRankRows++;
            precedingRank=row.rank;
            Double oldRank=lastRank.put(row.symbol,row.rank);
            Integer oldTier=tiers.put(row.symbol,tier);
            if (oldRank==null || oldRank!=row.rank) ambiguous.remove(row.symbol);
            else if (oldTier!=tier) ambiguous.add(row.symbol);
            if (row.cgc<rescue) recovered.add(row.symbol);
        }
        ambiguous.removeAll(recovered);
        if (!ambiguous.isEmpty()) throw new IOException("Repeated symbols have conflicting tier assignments at the same final rank: "+ambiguous
                +". Retain one original combined row per gene or use the original v2023 classifier for its NumPy tie order.");
        int[] numbers=new int[5];
        try (var writer=Files.newBufferedWriter(out.resolve("tiers.tsv"))) {
            writer.write(String.join("\t",names)+(rows.isEmpty()?"":"\tROLE")+"\n");
            for (Row r:rows) {
                int tier=tiers.get(r.symbol);
                if (tier!=1 && recovered.contains(r.symbol)) tier=2;
                List<String> values=new ArrayList<>();
                for (int i=0;i<index.length;i++) values.add(i==1?Integer.toString(tier):text(r.fields[index[i]]));
                values.add(role(number(r.fields[index[9]]),number(r.fields[index[10]]),number(r.fields[index[12]]),number(r.fields[index[13]])));
                writer.write(String.join("\t",values)+"\n");numbers[tier]++;
            }
        }
        List<String> warnings=new ArrayList<>();
        if (rows.isEmpty()) warnings.add("The original tier classifier retained no rows. It returns its 14-column header without ROLE. Inspect the q-values and ranking boundary.");
        if (equalRankRows>0) warnings.add("Some results share RANKING. Tied rows are emitted in ascending q-value and input order. NumPy quicksort can display them in a different order.");
        return Map.of("source_rows",sourceRows,"below_half",eligible,"tiered_rows",rows.size(),"tiers",
                Map.of("1",numbers[1],"2",numbers[2],"3",numbers[3],"4",numbers[4]),"warnings",warnings);
    }

    private static String text(String s) {
        return switch(s) {
            case "", "NA", "N/A", "#N/A", "NULL", "null", "NaN", "nan", "<NA>", "None" -> "";
            default -> s;
        };
    }

    private static double number(String field) throws IOException {
        String s=text(field).strip();
        if (s.isEmpty()) return Double.NaN;
        if (s.equalsIgnoreCase("inf")||s.equalsIgnoreCase("+inf")) return Double.POSITIVE_INFINITY;
        if (s.equalsIgnoreCase("-inf")) return Double.NEGATIVE_INFINITY;
        try { return Double.parseDouble(s); }
        catch (NumberFormatException e) { throw new IOException("Invalid numeric value in IntOGen's combined table: "+field,e); }
    }

    private static String role(double missense,double nonsense,double nMiss,double nNon) {
        if (missense<1 && nonsense<1) return "ambiguous";
        if (missense>=1 && nMiss==0) missense=1;
        if (nonsense>=1 && nNon==0) nonsense=1;
        if (missense<=1 && nonsense<=1) return "ambiguous";
        double distance=(missense-nonsense)/Math.sqrt(2);
        if (Math.abs(distance)<.1) return "ambiguous";
        if (distance>0) return "Act";
        if (distance<0) return "LoF";
        return "ambiguous";
    }

    private static void sort(List<Row> rows,ToDoubleFunction<Row> field,boolean desc) {
        Comparator<Row> comparator=Comparator.comparingDouble(field);
        rows.sort(desc?comparator.reversed():comparator);
    }
}
