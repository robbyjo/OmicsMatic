/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.DellyVcf.*;

/** DELLY 0.7.6 somatic test and its tumor-to-control depth annotation. */
final class DellySomatic implements Rule {
    private final String type;
    private final int minSize,maxSize,coverage;
    private final float minAf,maxControlAf,minGenotyped;
    private final boolean passOnly;
    private final Map<Integer,Boolean> roles = new LinkedHashMap<>();

    DellySomatic(Map<String,String> opt,List<String> samples,Map<String,Object> manifest,List<String> warnings) throws IOException {
        type=opt.getOrDefault("svtype","DEL");
        if(!Set.of("DEL","DUP","INV","TRA","INS").contains(type)) throw new IllegalArgumentException("Unsupported --svtype " + type);
        minSize=integer(opt,"min-size",500);
        maxSize=integer(opt,"max-size",500000000);
        if(maxSize<minSize)throw new IllegalArgumentException("--max-size must be at least --min-size");
        coverage=integer(opt,"min-coverage",10);
        minAf=fraction(opt,"min-af",.2f);
        maxControlAf=fraction(opt,"max-control-af",0);
        minGenotyped=fraction(opt,"min-genotyped",.75f);
        String pass=opt.getOrDefault("pass-only","false");
        if (!Set.of("true","false").contains(pass))throw new IllegalArgumentException("--pass-only must be true or false");
        passOnly=Boolean.parseBoolean(pass);
        Path path=input(opt,"samples",manifest);
        Map<String,Boolean> assignments=new LinkedHashMap<>();
        try(var reader=FollowupSupport.textReader(path)) {
            String line;
            while((line=reader.readLine())!=null) {
                if(line.isBlank() || line.startsWith("#")) continue;
                String[] f=line.trim().split("[,\\s]+");
                if(f.length!=2 || !Set.of("tumor","control").contains(f[1]))
                    throw new IOException("Sample roles require sample identifier and tumor or control.");
                boolean tumor=f[1].equals("tumor");
                Boolean prior=assignments.putIfAbsent(f[0],tumor);
                if(prior!=null && prior!=tumor)throw new IOException("Conflicting roles for sample "+f[0]);
            }
        }
        for(int i=0;i<samples.size();i++) {
            Boolean tumor=assignments.get(samples.get(i));
            if(tumor!=null)roles.put(i+9,tumor);
        }
        if(!roles.containsValue(true) || !roles.containsValue(false))
            throw new IOException("At least one tumor and one control in the role file must match the VCF.");
        if(roles.size()!=samples.size() || roles.size()!=assignments.size())
            warnings.add("WARNING. Using "+roles.size()+" matched roles among "+samples.size()+
                        " VCF samples and "+assignments.size()+" listed roles. Check sample identifiers.");
        manifest.put("release_semantics","DELLY 0.7.6");
        manifest.put("thresholds",Map.of("type",type,"min_size",minSize,"max_size",maxSize,
            "min_coverage",coverage,"min_af",minAf,"max_control_af",maxControlAf,"min_genotyped",minGenotyped,"pass_only",passOnly));
    }
    private static int integer(Map<String,String> opts,String name,int def) {
        int v=Integer.parseInt(opts.getOrDefault(name,Integer.toString(def)));
        if(v<0)throw new IllegalArgumentException("--"+name+" must be nonnegative");
        return v;
    }
    private static float fraction(Map<String,String> opts,String name,float def) {
        float v=Float.parseFloat(opts.getOrDefault(name,Float.toString(def)));
        if(!(v>=0 && v<=1))throw new IllegalArgumentException("--"+name+" must be in [0,1]");
        return v;
    }
    @Override public String columns() {
        return "evidence_type\tcalled_tumors\tcalled_controls\tpassing_tumors\tpassing_controls\tgenotyped_fraction\trd_ratio";
    }
    private static Decision early(boolean missing,String why) {
        return new Decision(missing?"UNTESTABLE":"REJECT",why,".\t.\t.\t.\t.\t.\t.",null);
    }
    private static Float depth(Row r,String[] s) {
        Integer rc=r.count(s,"RC");
        if(rc==null)return null;
        Integer left=r.count(s,"RCL"), right=r.count(s,"RCR");
        if(left!=null && right!=null && (long)left+right!=0)
            return (float)rc/((long)left+right);
        return rc.floatValue();
    }
    private static float upperMedian(List<Float> values) {
        values.sort(Float::compare);
        return values.get(values.size()/2);
    }
    @Override public Decision evaluate(Row r) throws IOException {
        if(r.type().equals(DOT))return early(true,"missing_SVTYPE");
        if(r.f[4].contains(","))return early(true,"requires_biallelic_SV");
        if(!type.equals(r.type()))return early(false,"sv_type");
        if(passOnly && !r.f[6].equals(DOT) && !Arrays.asList(r.f[6].split(";")).contains("PASS"))
            return early(false,"site_filter");
        if(!type.equals("TRA")) {
            Integer end=r.count(r.info.get("END"),"END");
            long length=end==null ? 1 : (long)end-r.pos+1;
            if(length<minSize || length>maxSize)return early(false,"sv_size");
        }
        int tumorCount=0,controlCount=0,tumorPass=0,controlPass=0;
        List<Float> tumorDepth=new ArrayList<>(),controlDepth=new ArrayList<>();
        String altKey=r.precise()?"RV":"DV", refKey=r.precise()?"RR":"DR";
        for (var entry : roles.entrySet()) {
            String[] s=r.sample(entry.getKey());
            String gt=r.get(s,"GT");
            if(gt.equals(DOT))continue;
            String[] alleles=gt.split("[/|]",-1);
            if(Arrays.asList(alleles).contains(DOT))continue;
            if(alleles.length!=2 || Arrays.stream(alleles).anyMatch(a->!a.equals("0") && !a.equals("1")))
                return early(true,"requires_diploid_biallelic_GT");
            boolean tumor=entry.getValue();
            if(tumor)tumorCount++; else controlCount++;
            if(!tumor && !(alleles[0].equals("0") && alleles[1].equals("0")))continue;
            Integer alt=r.count(s,altKey), ref=r.count(s,refKey);
            if(alt==null || ref==null)return early(true,"missing_"+altKey+"_or_"+refKey);
            long total=(long)ref+alt;
            float af=(float)alt/total;
            Float depth=depth(r,s);
            if(tumor) {
                tumorDepth.add(depth);
                if(total>=coverage && af>=minAf)tumorPass++;
            } else {
                controlDepth.add(depth);
                if(af<=maxControlAf)controlPass++;
            }
        }
        float genotyped=(float)(controlCount+tumorCount)/roles.size();
        List<String> reasons=new ArrayList<>();
        if(tumorPass==0)reasons.add("tumor_support");
        if(controlPass==0 || controlPass!=controlCount)reasons.add("control_support_or_genotype");
        if(genotyped<minGenotyped)reasons.add("genotyped_fraction");
        String rd=null;
        if(reasons.isEmpty()) {
            if(tumorDepth.contains(null) || controlDepth.contains(null))return early(true,"missing_RC_for_RDRATIO");
            float control=upperMedian(controlDepth);
            rd=Float.toString(control==0 ? 1 : upperMedian(tumorDepth)/control);
        }
        return new Decision(reasons.isEmpty()?"PASS":"REJECT",reasons.isEmpty()?DOT:String.join(",",reasons),
                fields(altKey,tumorCount,controlCount,tumorPass,controlPass,genotyped,rd),rd);
    }
}
