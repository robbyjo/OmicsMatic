/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Aligns independent munged traits to trait 1, retaining an explicit per-reference decision. */
final class LcvHarmonize {
    private LcvHarmonize() {}
    private record Effect(String a1,String a2,double z,String issue) {}
    private static final class Variant {
        final int chr,bp;
        final String id;
        final double ld,weight;
        final Effect[] traits=new Effect[2];
        Variant(int chr,int bp,String id,double ld,double weight) {
            this.chr=chr; this.bp=bp; this.id=id; this.ld=ld; this.weight=weight;
        }
    }
    private record Region(int chr,int start,int end) {
        static Region parse(String text) {
            if(text==null) return null;
            var match=java.util.regex.Pattern.compile("(?:chr)?([0-9]+):([0-9]+)-([0-9]+)").matcher(text);
            if(!match.matches()) throw new IllegalArgumentException("--exclude-region requires CHR:START-END in the reference build");
            var r=new Region(Integer.parseInt(match.group(1)),Integer.parseInt(match.group(2)),Integer.parseInt(match.group(3)));
            if(r.chr<1 || r.chr>22 || r.start<1 || r.end<r.start)throw new IllegalArgumentException("Invalid exclusion region");
            return r;
        }
        boolean contains(Variant v){return chr==v.chr && v.bp>=start && v.bp<=end;}
    }
    static void run(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Region exclude=Region.parse(o.get("exclude-region"));
        boolean trusted=switch(o.getOrDefault("palindromic","drop")) {
            case "drop"->false; case "same-strand"->true;
            default->throw new IllegalArgumentException("--palindromic requires drop or same-strand");
        };
        Map<String,Variant> variants=new HashMap<>();List<Variant> order=new ArrayList<>();
        boolean weighted;
        try(var t=new LcvInput.Table(SpageCli.input(o,"ld",manifest),"CHR","BP","SNP","L2")) {
            weighted=t.has("WEIGHT");
            while(t.next()) {
                var id=t.snp();double w=weighted?t.number("WEIGHT"):0;
                if(w<0) throw t.invalid("Negative regression weight");
                var v=new Variant(t.integer("CHR"),t.integer("BP"),id,t.number("L2"),w);
                if(variants.putIfAbsent(id,v)!=null)throw t.invalid("Nonunique LD reference SNP "+id);
                order.add(v);
            }
        }
        for(int i=0;i<2;i++) {
            String name="trait"+(i+1);long unmatched=0;
            try(var t=new LcvInput.Table(SpageCli.input(o,name,manifest),"SNP","A1","A2","Z")) {
                while(t.next()) {
                    var v=variants.get(t.snp());
                    if(v==null){unmatched++;continue;}
                    String a=t.get("A1").toUpperCase(Locale.ROOT), b=t.get("A2").toUpperCase(Locale.ROOT);
                    String issue=null;double z=Double.NaN;
                    if(v.traits[i]!=null)issue="duplicate";
                    else if(t.has("CHR") && t.integer("CHR")!=v.chr || t.has("BP") && t.integer("BP")!=v.bp)issue="coordinate_mismatch";
                    else if(!Set.of("A","C","G","T").contains(a) || !Set.of("A","C","G","T").contains(b) || a.equals(b))issue="invalid_alleles";
                    else if(Set.of("NA","NAN",".","").contains(t.get("Z").toUpperCase(Locale.ROOT)))issue="missing_z";
                    else z=t.number("Z");
                    v.traits[i]=new Effect(a,b,z,issue);
                }
            }
            manifest.put(name+"_outside_reference",unmatched);
        }
        order.sort(Comparator.comparingInt((Variant v)->v.chr).thenComparingInt(v->v.bp));
        var counts=new TreeMap<String,Integer>();
        var cols=new ArrayList<>(List.of("CHR","BP","SNP","L2","Z1","Z2","A1","A2"));
        if(weighted)cols.add("WEIGHT");
        int retained=0,flipped=0;
        try(var data=VariantScoreAnalysis.output(dir,"aligned.tsv",cols.toArray(String[]::new));
            var qc=VariantScoreAnalysis.output(dir,"decisions.tsv","SNP","decision","trait2_sign")) {
            for(var v:order) {
                var a=v.traits[0];var b=v.traits[1];
                String status="retained";int sign=0;
                if(exclude!=null && exclude.contains(v))status="excluded_region";
                else if(a==null || b==null)status=a==null?"missing_trait1":"missing_trait2";
                else if(a.issue()!=null || b.issue()!=null)status=a.issue()!=null?"trait1_"+a.issue():"trait2_"+b.issue();
                else {
                    boolean ambiguous=Set.of("AT","TA","CG","GC").contains(a.a1()+a.a2());
                    if(ambiguous && !trusted)status="palindromic";
                    else {
                        sign=BridgePrsLocusData.orientation(a.a1(),a.a2(),b.a1(),b.a2(),!ambiguous);
                        if(sign==0)status="allele_mismatch";
                    }
                }
                qc.printRecord(v.id,status,sign);counts.merge(status,1,Integer::sum);
                if(sign!=0) {
                    if(weighted)data.printRecord(v.chr,v.bp,v.id,v.ld,a.z(),sign*b.z(),a.a1(),a.a2(),v.weight);
                    else data.printRecord(v.chr,v.bp,v.id,v.ld,a.z(),sign*b.z(),a.a1(),a.a2());
                    retained++;if(sign<0)flipped++;
                }
            }
        }
        if(retained==0) throw new IOException("No aligned variants; check identifiers, reference coordinates and allele encodings");
        manifest.put("variant_decisions",counts);manifest.put("trait2_sign_flips",flipped);
        if(retained<order.size())warnings.add("Retained "+retained+" of "+order.size()+" reference SNPs. Inspect decisions.tsv for each exclusion.");
        if(trusted)warnings.add("Palindromic pairs assumed to use the same strand. Verify strand from the two source datasets.");
    }
}
