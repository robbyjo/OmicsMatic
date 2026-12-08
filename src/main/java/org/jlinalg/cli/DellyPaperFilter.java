/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.DellyVcf.*;

/** Four inclusive evidence gates reported for somatic SVs in the P042 breast cancer study. */
final class DellyPaperFilter implements Rule {
    private final int tumor,normal;
    private final String mode,tag;
    private final int[] panelColumns;
    private final Map<String,Double> frequencies;
    private final Set<String> matchedIds=new HashSet<>();

    DellyPaperFilter(Map<String,String> opt,List<String> samples,Map<String,Object> manifest,List<String> warnings) throws IOException {
        tumor=sampleColumn(samples,FollowupSupport.required(opt,"tumor"));
        normal=sampleColumn(samples,FollowupSupport.required(opt,"normal"));
        if(tumor==normal)throw new IllegalArgumentException("Tumor and matched normal must be different samples.");
        mode=FollowupSupport.required(opt,"support-mode");
        if(!Set.of("delly","dv","rv","sum").contains(mode))throw new IllegalArgumentException("Expected --support-mode delly, dv, rv or sum.");
        if(List.of("panel-af-info","panel-file","panel-samples").stream().filter(opt::containsKey).count()!=1)
            throw new IllegalArgumentException("Choose exactly one of --panel-af-info, --panel-file and --panel-samples.");
        tag=opt.get("panel-af-info");
        if(tag!=null && !tag.matches("[A-Za-z_][A-Za-z0-9_.]*"))throw new IllegalArgumentException("Invalid INFO name for --panel-af-info.");
        frequencies=opt.containsKey("panel-file") ? loadFrequencies(input(opt,"panel-file",manifest)) : null;
        if(opt.containsKey("panel-samples")) {
            Set<Integer> ids=new LinkedHashSet<>();
            try(var in=FollowupSupport.textReader(input(opt,"panel-samples",manifest))) {
                String name;
                while((name=in.readLine())!=null) {
                    if(name.isBlank() || name.startsWith("#"))continue;
                    int index=sampleColumn(samples,name.strip());
                    if(!ids.add(index) || index==tumor)throw new IOException("Repeated normal-panel identifier or selected tumor in panel: "+name);
                }
            }
            if(ids.isEmpty())throw new IOException("No normal-panel samples supplied.");
            if(ids.contains(normal))warnings.add("WARNING. The selected matched normal also contributes alleles to the reference panel.");
            panelColumns=ids.stream().mapToInt(Integer::intValue).toArray();
            manifest.put("panel_samples",panelColumns.length);
        } else panelColumns=null;
        manifest.put("paper","10.1038/s41586-025-09812-3");
        manifest.put("support_mode",mode);
        manifest.put("tumor",samples.get(tumor-9));manifest.put("normal",samples.get(normal-9));
        manifest.put("panel_source",tag!=null ? "INFO/"+tag : frequencies!=null ? "exact variant ID table" : "called normal-panel alleles");
        warnings.add("Study interpretation: P042 does not specify the read-support formula, the panel construction, or its manual review decisions. Retain the chosen --support-mode and panel provenance.");
        if(mode.equals("sum"))warnings.add("WARNING. DV+RV sums evidence counts. The file does not establish that these counts represent distinct fragments.");
    }
    private static Map<String,Double> loadFrequencies(Path f) throws IOException {
        Map<String,Double> result=new HashMap<>();
        try(var in=FollowupSupport.textReader(f)) {
            if(!"id\tpanel_af".equals(in.readLine()))throw new IOException("Expected external panel header id<TAB>panel_af.");
            String line;
            while((line=in.readLine())!=null) {
                String[] row=line.split("\t",-1);
                if(row.length!=2 || row[0].isBlank() || row[0].equals(DOT) || result.containsKey(row[0]))
                    throw new IOException("Empty, repeated or invalid event ID in "+f);
                result.put(row[0],af(row[1],row[0]));
            }
        }
        return result;
    }
    private static Double af(String value,String id) {
        if(value==null || value.equals(DOT))return null;
        double v=Double.parseDouble(value);
        if(!(v>=0 && v<=1))throw new IllegalArgumentException("Panel AF must be a fraction in [0,1] for "+id);
        return v;
    }
    @Override public String columns() {
        return "support_field\ttumor_reads\tnormal_reads\tmapq\tpanel_af\tpanel_ac\tpanel_an";
    }
    private Long support(Row r,String[] sample,String key) {
        if(key.equals("DV+RV")) {
            Integer dv=r.count(sample,"DV"),rv=r.count(sample,"RV");
            return dv==null || rv==null ? null : (long)dv+rv;
        }
        Integer n=r.count(sample,key);
        return n==null ? null : n.longValue();
    }
    private record Frequency(Double value, Long ac, Long an) {}
    private Frequency panel(Row r) throws IOException {
        if(tag!=null)return new Frequency(af(r.info.get(tag),r.locus()),null,null);
        if(frequencies!=null) {
            if(frequencies.containsKey(r.f[2]) && !matchedIds.add(r.f[2]))
                throw new IOException("External panel ID matches multiple input records: "+r.f[2]);
            return new Frequency(frequencies.get(r.f[2]),null,null);
        }
        long ac=0,an=0;
        for(int id:panelColumns) {
            String[] gt=r.get(r.sample(id),"GT").split("[|/]",-1);
            for(String a:gt) {
                if(a.equals(DOT))continue;
                if(!a.equals("0") && !a.equals("1"))
                    throw new IOException("A joint normal panel requires biallelic GT at "+r.locus());
                an++;
                if(a.equals("1"))ac++;
            }
        }
        return new Frequency(an==0?null:(double)ac/an,ac,an);
    }
    @Override public Decision evaluate(Row r) throws IOException {
        if(r.type().equals(DOT))return new Decision("UNTESTABLE","missing_SVTYPE",".\t.\t.\t.\t.\t.\t.",null);
        if(r.f[4].contains(","))return new Decision("UNTESTABLE","multiallelic_evidence",".\t.\t.\t.\t.\t.\t.",null);
        String key=switch(mode) {
            case "dv" -> "DV";
            case "rv" -> "RV";
            case "sum" -> "DV+RV";
            default -> r.precise() ? "RV" : "DV";
        };
        Long t=support(r,r.sample(tumor),key),n=support(r,r.sample(normal),key);
        Integer mq=r.count(r.info.get("MAPQ"),"MAPQ");
        Frequency p=panel(r);
        List<String> reasons=new ArrayList<>();
        if(t==null)reasons.add("missing_tumor_support");else if(t<2)reasons.add("tumor_support");
        if(n==null)reasons.add("missing_normal_support");else if(n>1)reasons.add("normal_support");
        if(mq==null)reasons.add("missing_MAPQ");else if(mq<15)reasons.add("mapping_quality");
        if(p.value==null)reasons.add("missing_panel_AF");else if(p.value>.05)reasons.add("panel_frequency");
        boolean unknown=t==null || n==null || mq==null || p.value==null;
        String status=unknown?"UNTESTABLE":reasons.isEmpty()?"PASS":"REJECT";
        return new Decision(status,reasons.isEmpty()?DOT:String.join(",",reasons),
                fields(key,t,n,mq,p.value,p.ac,p.an),null);
    }
}
