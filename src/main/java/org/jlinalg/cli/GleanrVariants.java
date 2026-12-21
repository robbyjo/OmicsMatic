/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P244 raw variant QC, GRCh37 matching and lead-to-rsID back-mapping. */
final class GleanrVariants {
    private GleanrVariants() {}
    record Variant(String rsid,String chr,int pos,String ref,String alt,double info) {
        String key() { return chr+":"+pos; }
        String allele(boolean swap) { return key()+":"+(swap ? alt+":"+ref : ref+":"+alt); }
        boolean hla() { return chr.equals("6") && pos>28477796 && pos<33448354; }
        boolean palindromic() { return Set.of("AT","TA","CG","GC").contains(ref+alt); }
    }

    private static double frequency(CSVRecord row,String field) throws IOException {
        String text=PhmTables.field(row,field);
        if (text.equals("NA") || text.equals(".")) return Double.NaN;
        double number=PhmTables.number(text,field);
        if (number<0 || number>1) throw new IOException("Check "+field+" at QC row "+row.getRecordNumber());
        return number;
    }

    // The published R filter removes repeated rsIDs before applying the INFO threshold.
    private static Variant candidate(CSVRecord row) throws IOException {
        String hq=PhmTables.field(row,"high_quality");
        if (hq.equalsIgnoreCase("false") || hq.equals("0") || hq.equals("NA")) return null;
        if (!(hq.equalsIgnoreCase("true") || hq.equals("1")))
            throw new IOException("Expected a boolean high_quality at QC row "+row.getRecordNumber());
        String ref=PhmTables.field(row,"ref"), alt=PhmTables.field(row,"alt");
        if (ref.length()!=1 || alt.length()!=1) return null;
        double af=frequency(row,"af_EUR");
        if (!(Math.min(af,1-af)>.01)) return null;
        String id=PhmTables.field(row,"rsid"), chr=PhmTables.field(row,"chrom");
        int pos=PhmTables.positive(PhmTables.field(row,"pos"),"pos");
        return new Variant(id,chr,pos,ref,alt,frequency(row,"info"));
    }

    private static org.apache.commons.csv.CSVParser qc(Path file) throws IOException {
        return PhmTables.open(file,"chrom","pos","ref","alt","rsid","high_quality","af_EUR","info");
    }

    static Map<String,Variant> prepare(Path out,Path qc,Path hm,Path ref,
            Map<String,GleanrPriority.Hit> hits,int studies,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        var matches=new HashMap<String,Variant>();
        var duplicate=new HashSet<String>();
        try (var table=qc(qc)) {
            for (var row:table) {
                String id=PhmTables.field(row,"rsid");
                if (!hits.containsKey(id)) continue;
                Variant v=candidate(row);
                if (v!=null && matches.putIfAbsent(id,v)!=null) duplicate.add(id);
            }
        }
        var hapmap=new HashSet<String>();
        try (var table=PhmTables.open(hm,"ID")) {
            for (var row:table) {
                String id=PhmTables.field(row,"ID");
                if (hits.containsKey(id)) hapmap.add(id);
            }
        }
        var alleleKeys=new HashSet<String>();
        for (var v:matches.values()) {
            alleleKeys.add(v.allele(false));
            alleleKeys.add(v.allele(true));
        }
        var present=new HashSet<String>();
        try (var lines=FollowupSupport.textReader(ref)) {
            for (String line;(line=lines.readLine())!=null;) {
                if (line.isBlank()) continue;
                int first=line.indexOf(':'),second=line.indexOf(':',first+1),third=line.indexOf(':',second+1);
                if (first<1 || second<=first+1 || third<=second+1 || third==line.length()-1 || line.indexOf(':',third+1)>=0
                        || line.indexOf('\t')>=0 || line.indexOf(' ')>=0)
                    throw new IOException("Use one headerless chromosome:position:allele:allele ID per reference line");
                if (alleleKeys.contains(line)) present.add(line);
            }
        }
        var decisions=new HashMap<String,String>();
        var positions=new HashSet<String>();
        var repeated=new HashSet<String>();
        for (String id:hits.keySet()) {
            Variant v=matches.get(id);
            String reason;
            if (!hapmap.contains(id)) reason="NOT_HAPMAP3";
            else if (duplicate.contains(id)) reason="REPEATED_RSID";
            else if (v==null || !(v.info>.9)) reason="NO_QC_MATCH";
            else if (!(present.contains(v.allele(false)) || present.contains(v.allele(true)))) reason="NO_REFERENCE_ALLELES";
            else if (v.hla()) reason="HLA";
            else {
                reason="ELIGIBLE";
                if (!positions.add(v.key())) repeated.add(v.key());
            }
            decisions.put(id,reason);
        }
        Map<String,Variant> selected=new TreeMap<>();
        var counts=new TreeMap<String,Integer>();
        try (var table=output(out,"candidates.tsv","rsid","hit_studies","studies","min_p","priority","SNP","decision",
                "palindromic","reference_order")) {
            for (String id:new TreeSet<>(hits.keySet())) {
                var hit=hits.get(id);
                Variant v=duplicate.contains(id) ? null : matches.get(id);
                String reason=decisions.get(id);
                if (reason.equals("ELIGIBLE")) {
                    if (repeated.contains(v.key())) reason="REPEATED_POSITION";
                    else selected.put(v.key(),v);
                }
                counts.merge(reason,1,Integer::sum);
                String order=v==null ? "NA" : present.contains(v.allele(false)) ? "REF_ALT" :
                        present.contains(v.allele(true)) ? "ALT_REF" : "NA";
                table.printRecord(id,hit.studies,studies,hit.minP,hit.score(studies),v==null ? "NA" : v.key(),
                        reason,v==null ? "NA" : v.palindromic(),order);
            }
        }
        manifest.put("gleanr_decisions",counts);
        if (!duplicate.isEmpty() || !repeated.isEmpty())
            warnings.add("Excluded repeated QC rsIDs or candidate positions. Review candidates.tsv for all decisions.");
        try (var score=output(out,"priority.tsv","SNP","P")) {
            for (var v:selected.values()) score.printRecord(v.key(),hits.get(v.rsid).score(studies));
        }
        return selected;
    }


    // Check every candidate that will be looked up by position. A GRCh38 or
    // differently encoded panel must not silently supply LD for a different SNP.
    static void validatePanel(Path file,Map<String,Variant> selected) throws IOException {
        try (var in=FollowupSupport.textReader(file)) {
            for (String line;(line=in.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] f=line.strip().split("\\s+");
                if (f.length!=6) throw new IOException("Expected six fields in the BIM panel");
                Variant v=selected.get(f[1]);
                if (v==null) continue;
                if (!v.chr.equals(f[0].replaceFirst("(?i)^chr","")) || v.pos!=Integer.parseInt(f[3])
                        || !(v.ref.equals(f[4]) && v.alt.equals(f[5]) || v.alt.equals(f[4]) && v.ref.equals(f[5])))
                    throw new IOException("BIM coordinates or alleles disagree for "+v.key()+". Verify the GRCh37 panel and allele order");
            }
        }
    }
    static void exportLeads(Path dir,Map<String,Variant> selected,Map<String,GleanrPriority.Hit> hits,
                            Path qc,List<String> warnings,Map<String,Object> manifest) throws IOException {
        if (!Files.exists(dir.resolve("clumped.tsv"))) return;
        var leads=new HashSet<String>();
        int singleton=0, ten=0;
        try (var in=PhmTables.open(dir.resolve("clumped.tsv"),"SNP","P");
             var out=output(dir,"leads.tsv","SNP","rsid","hit_studies","min_p","priority")) {
            for (var row:in) {
                String key=PhmTables.field(row,"SNP");
                Variant v=selected.get(key);
                var hit=hits.get(v.rsid);
                leads.add(key);
                if (hit.studies==1) singleton++;
                if (hit.studies>=10) ten++;
                out.printRecord(key,v.rsid,hit.studies,hit.minP,row.get("P"));
            }
        }
        manifest.put("one_hit_leads",singleton);
        manifest.put("at_least_ten_hit_leads",ten);
        // The authors map all high-quality entries at lead positions in QC order.
        // A non-nominated alternate allele can also map. Keep it separate from leads.tsv.
        var possible=new ArrayList<Variant>();
        var ids=new HashMap<String,Integer>();
        try (var table=qc(qc)) {
            for (var row:table) {
                if (!leads.contains(PhmTables.field(row,"chrom")+":"+PhmTables.field(row,"pos"))) continue;
                Variant v=candidate(row);
                if (v!=null && v.info>.9) { possible.add(v); ids.put(v.rsid,0); }
            }
        }
        try (var table=qc(qc)) {
            for (var row:table) {
                String id=PhmTables.field(row,"rsid");
                if (ids.containsKey(id) && candidate(row)!=null) ids.merge(id,1,Integer::sum);
            }
        }
        int extras=0;
        try (var map=output(dir,"mapped-rsids.tsv","SNP","rsid","nominated_lead")) {
            for (Variant v:possible) if (ids.get(v.rsid)==1) {
                boolean exact=v.rsid.equals(selected.get(v.key()).rsid);
                if (!exact) extras++;
                map.printRecord(v.key(),v.rsid,exact);
            }
        }
        if (extras!=0) warnings.add("AMBIGUOUS BACK-MAPPING. "+extras+" additional high-quality rsIDs at lead positions. "
                +"Inspect mapped-rsids.tsv before using the authors' position-only mapping. leads.tsv retains nominated IDs.");
        manifest.put("additional_position_mappings",extras);
    }
}
