/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.regex.Pattern;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P137 pooled versus matched-normal HLA genotypes, both kept in unphased comparisons. */
final class PolysolverSelection {
    private PolysolverSelection() {}

    private static final List<String> LOCI=List.of("HLA-A","HLA-B","HLA-C");
    private static final String FIELD="(?:0[1-9]|[1-9][0-9]+)";
    private static final Pattern NAME=Pattern.compile(
            "(hla_([abc])_"+FIELD+"_"+FIELD+")(?:_"+FIELD+"){0,2}[nlscaq]?");

    private record Allele(String raw,String twoField) {
        String value(boolean two) { return two ? twoField : raw; }
    }

    private record Pair(Allele a,Allele b) {
        boolean heterozygous(boolean two) { return !a.value(two).equals(b.value(two)); }
        boolean same(Pair other,boolean two) {
            String x=a.value(two),y=b.value(two),u=other.a.value(two),v=other.b.value(two);
            return (x.equals(u) && y.equals(v)) || (x.equals(v) && y.equals(u));
        }
        String comparison(Pair normal,boolean two) {
            if (same(normal,two)) return "SAME";
            String x=a.value(two),y=b.value(two),u=normal.a.value(two),v=normal.b.value(two);
            if (!(x.equals(u) || x.equals(v) || y.equals(u) || y.equals(v))) return "NO_SHARED_ALLELE";
            return direction(heterozygous(two)?1:0,normal.heterozygous(two)?1:0);
        }
    }

    private static String direction(int pooled,int normal) {
        if (pooled==normal) return "TIE";
        return pooled>normal ? "POOLED" : "NORMAL";
    }

    private static Allele allele(String label,String locus,String raw) throws IOException {
        var name=NAME.matcher(raw);
        if (!name.matches() || !locus.equals("HLA-"+name.group(2).toUpperCase(Locale.ROOT)))
            throw new IOException("Check "+label+" "+locus+" identifiers and locus labels. "
                    +"Use complete lowercase POLYSOLVER names with two to four numeric fields.");
        return new Allele(raw,name.group(1));
    }

    private static Map<String,Pair> read(Path path,String label) throws IOException {
        Map<String,Pair> result=new HashMap<>();
        try (var in=FollowupSupport.textReader(path)) {
            for (String line;(line=in.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                String locus=fields[0];
                if (fields.length!=3 || !LOCI.contains(locus) || result.containsKey(locus))
                    throw new IOException("Check "+label+" winners file. Supply exactly one headerless "
                            +"three-column tab-separated row for each of HLA-A, HLA-B and HLA-C.");
                result.put(locus,new Pair(allele(label,locus,fields[1]),allele(label,locus,fields[2])));
            }
        }
        if (result.size()!=LOCI.size()) throw new IOException("Incomplete "+label+" calls. Supply HLA-A, HLA-B and HLA-C.");
        return result;
    }

    private static String yes(boolean value) { return value ? "yes" : "no"; }

    static void run(Path pooled,Path normal,Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        if (Files.isSameFile(pooled,normal))
            warnings.add("Same file supplied twice. Agreement here gives no independent validation. "
                    +"Check the matched pooled and normal files.");
        var p=read(pooled,"pooled");
        var n=read(normal,"normal");
        int fullP=0,fullN=0,twoP=0,twoN=0,fullMatches=0,twoMatches=0;
        boolean incompatible=false,resolutionChange=false;
        try (var table=output(dir,"comparison.tsv","locus","pooled_1","pooled_2","normal_1","normal_2",
                "pooled_het_full","normal_het_full","pooled_het_two_field","normal_het_two_field",
                "comparison_full","comparison_two_field")) {
            for (String locus:LOCI) {
                Pair x=p.get(locus), y=n.get(locus);
                String full=x.comparison(y,false),two=x.comparison(y,true);
                if (x.heterozygous(false)) fullP++;
                if (y.heterozygous(false)) fullN++;
                if (x.heterozygous(true)) twoP++;
                if (y.heterozygous(true)) twoN++;
                if (full.equals("SAME")) fullMatches++;
                if (two.equals("SAME")) twoMatches++;
                if (!full.equals(two)) resolutionChange=true;
                if (!full.equals("SAME")) {
                    if (full.equals("TIE") || full.equals("NO_SHARED_ALLELE")) incompatible=true;
                    warnings.add(locus+" differs. Full comparison "+full+", two-field comparison "+two
                            +". Check both calls, coverage and downstream findings.");
                }
                table.printRecord(locus,x.a.raw,x.b.raw,y.a.raw,y.b.raw,
                        yes(x.heterozygous(false)),yes(y.heterozygous(false)),
                        yes(x.heterozygous(true)),yes(y.heterozygous(true)),full,two);
            }
        }

        // Display the study's count rule independently of conservative handling
        // of conflicts and cases outside the reported pattern of one extra locus.
        String full=direction(fullP,fullN),two=direction(twoP,twoN);
        boolean opposing=fullMatches<LOCI.size() && Math.abs(fullP-fullN)<LOCI.size()-fullMatches;
        String decision,source;
        if (fullMatches==LOCI.size()) {
            decision="CONCORDANT";
            source="POOLED";
        } else if (incompatible || opposing || resolutionChange || !full.equals(two) || full.equals("TIE")) {
            decision="MANUAL_REVIEW";
            source="NONE";
            warnings.add("NO_RESULT. No single unambiguous profile. Check ties, conflicting loci, "
                    +"unshared alleles and differences between resolutions. Review both inputs manually.");
        } else {
            decision="MORE_HETEROZYGOUS";
            source=full;
            if (!full.equals("POOLED") || fullP-fullN!=1)
                warnings.add("The direction or size of the difference goes beyond the P137 observation "
                        +"of one extra heterozygous locus in pooled data. Review the candidate.");
        }
        try (var table=output(dir,"selection.tsv","pooled_het_full","normal_het_full",
                "pooled_het_two_field","normal_het_two_field","matching_loci_full","matching_loci_two_field",
                "more_heterozygous_full","more_heterozygous_two_field","decision","candidate_source")) {
            table.printRecord(fullP,fullN,twoP,twoN,fullMatches,twoMatches,full,two,decision,source);
        }
        if (!source.equals("NONE")) {
            var selected=source.equals("POOLED")?p:n;
            try (var out=Files.newBufferedWriter(dir.resolve("candidate.hla.txt"))) {
                for (String locus:LOCI) {
                    Pair pair=selected.get(locus);
                    out.write(locus+"\t"+pair.a.raw+"\t"+pair.b.raw+"\n");
                }
            }
        }
        meta.put("selection_decision",decision);
        meta.put("candidate_source",source);
        meta.put("matching_loci_full",fullMatches);
        meta.put("matching_loci_two_field",twoMatches);
        warnings.add("Research comparison only. Confirm both files refer to the same case. The winners "
                +"files carry no sample identifier. Full names include expression suffixes. Two-field "
                +"comparisons use only the first two numeric fields. P137 does not specify resolution. "
                +"Review both profiles before using a candidate. No final adjudication.");
    }
}
