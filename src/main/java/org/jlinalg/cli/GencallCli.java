/* SPDX-License-Identifier: GPL-3.0-or-later */
// Numerical behavior adapted from Giulio Genovese's idat2gtc.c at cc4898976c11dda6c7bfb3473d13afea11c48a1c.
/* The MIT License

   Copyright (c) 2024-2026 Giulio Genovese

   Author: Giulio Genovese <giulio.genovese@gmail.com>

   Permission is hereby granted, free of charge, to any person obtaining a copy
   of this software and associated documentation files (the "Software"), to deal
   in the Software without restriction, including without limitation the rights
   to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
   copies of the Software, and to permit persons to whom the Software is
   furnished to do so, subject to the following conditions:

   The above copyright notice and this permission notice shall be included in
   all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
   OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
   THE SOFTWARE.

 */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** One normalized Illumina batch at a time. Marker-major output feeds the existing zCall command. */
final class GencallCli {
    private GencallCli() {}
    static final String[] TYPES={"AA","AB","BB","NC"};
    static final String[] PREFIX={"aa","ab","bb"};

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                gencall call --input normalized.tsv (--clusters clusters.tsv | --egt model.egt)
                              [--cutoff 0.15] --out NEW
                One batch per invocation. Input columns Name, Chr, Position, intensity_only (0/1),
                followed by sample.X and sample.Y pairs of normalized nonnegative intensities.
                Use the matching model and marker identifiers. Stages before normalization are excluded.
                Writes calls.tsv, sample and assay lists and zcall.tsv for downstream review.
                Missing files skip (3). Invalid batches fail (2). See docs/literature/gencall.md.
                """);
            return 0;
        }
        try {
            if (!args[0].equals("call")) throw new IOException("Use gencall call");
            var opt=options(Arrays.copyOfRange(args,1,args.length),Set.of("input","clusters","egt","cutoff","out"));
            return execute("gencall","call",opt,out,err,(dir,m,w)->analyze(opt,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See gencall --help.");
            return 2;
        }
    }

    record Cluster(int n,float theta,float dt,float r,float dr) {}
    record Model(float score,float threshold,Cluster[] groups,int total,float adjustment) {}
    record Call(int candidate,int genotype,float score,float theta,float r,String reason) {}

    private static float number32(String raw,String name) throws IOException {
        float v=(float)finite(raw,name);
        if (!Float.isFinite(v) || v<0) throw new IOException("Expected finite nonnegative "+name);
        return v==0?0:v;
    }

    static Model model(float score,float threshold,Cluster[] groups) throws IOException {
        int total=0,nonempty=0;
        for (Cluster c:groups) {
            if (c.n<0) throw new IOException("Negative cluster count");
            total=Math.addExact(total,c.n);
            if (c.n>0) nonempty++;
        }
        if (score>1) throw new IOException("GenTrain score must be in [0,1]");
        Cluster a=groups[0],b=groups[1],c=groups[2];
        float left=.5f*(b.theta-a.theta)/(a.dt+b.dt);
        float right=.5f*(c.theta-b.theta)/(b.dt+c.dt);
        float separation=Float.isNaN(left)?right:Float.isNaN(right)?left:Math.min(left,right);
        float scale=(1f/3)*separation;
        if (Float.isNaN(scale)) scale=1;
        float median=Math.max(Math.min(a.dt,b.dt),Math.min(Math.max(a.dt,b.dt),c.dt));
        Cluster[] adjusted=new Cluster[3];
        for (int i=0;i<3;i++) {
            Cluster v=groups[i];
            float dt=v.dt*scale;
            // Zero dispersion in every cluster makes the rescaled widths undefined.
            if (!Float.isFinite(dt)) return new Model(score,threshold,groups,0,0);
            adjusted[i]=new Cluster(v.n,v.theta,Math.max(.02f,dt),v.r,
                    Math.max(Math.max(.2f,median),Math.max(v.r/7,v.dr)));
        }
        float factor=nonempty==1 && b.n==0 ? .7f : nonempty==3 ? 1 : .95f;
        return new Model(score,threshold,adjusted,total,factor);
    }

    private static float sq(float x) {return x*x;}
    private static float rising(float x,float a,float b) {
        if (a>=b) return x>=(a+b)/2?1:0;
        if (x<=a) return 0;
        if (x<=(a+b)/2) return 2*sq((x-a)/(b-a));
        if (x<=b) return 1-2*sq((x-b)/(b-a));
        return 1;
    }
    private static float falling(float x,float a,float b) {
        if (!(a<b)) throw new IllegalArgumentException("Check model dispersion");
        if (x<=a) return 1;
        if (x<=(a+b)/2) return 1-2*sq((x-a)/(b-a));
        if (x<=b) return 2*sq((x-b)/(b-a));
        return 0;
    }

    private static double density(float value,float mean,float width,boolean lower) {
        double z=(lower?value<mean:value>mean)?0:(value-mean)/width;
        return Math.exp(-.5*z*z)*.5*1.1283791670955126*.7071067811865476/width;
    }
    private static double distance(Cluster c,float t,float r) {
        return 100.0*Math.abs(t-c.theta)+Math.abs(r-c.r);
    }
    private static void pair(double[] weights,Cluster[] groups,int i,int j,float t,float r) {
        Cluster x=groups[i],y=groups[j];
        boolean increasing=x.r<=y.r;
        weights[i]=density(t,x.theta,x.dt,true)*density(r,x.r,x.dr,increasing);
        weights[j]=density(t,y.theta,y.dt,false)*density(r,y.r,y.dr,!increasing);
    }

    static Call call(Model m,float x,float y,float cutoff) {
        float r=x+y;
        if (!Float.isFinite(r)) throw new IllegalArgumentException("Overflow in normalized intensity sum");
        if (r==0) return new Call(3,3,0,Float.NaN,Float.NaN,"zero_signal");
        float t=(float)(Math.atan2(y,x)*(2/Math.PI));
        if (r<m.threshold) return new Call(3,3,0,t,r,"low_intensity");
        if (Float.isNaN(m.score)) return new Call(3,3,0,t,r,"missing_training_score");
        if (m.total==0) return new Call(3,3,0,t,r,"untrained");
        var groups=m.groups;
        Cluster a=groups[0],b=groups[1],c=groups[2];
        double da=distance(a,t,r),db=distance(b,t,r),dc=distance(c,t,r);
        // Preserve all eligible comparisons and their order in the event of tied distances.
        double[] w=new double[3];
        boolean ab=da<=dc && db<=dc,ac=da<=db && dc<=db,bc=db<=da && dc<=da;
        if (ab && a.r<=b.r) pair(w,groups,0,1,t,r);
        if (ac && a.r<=c.r) pair(w,groups,0,2,t,r);
        if (bc && b.r<=c.r) pair(w,groups,1,2,t,r);
        if (ab && a.r>b.r) pair(w,groups,0,1,t,r);
        if (bc && b.r>c.r) pair(w,groups,1,2,t,r);
        if (ac && a.r>c.r) pair(w,groups,0,2,t,r);
        for (int i=0;i<3;i++) w[i]*=(1.0+(float)groups[i].n/m.total)/4;
        double evidence=w[0]+w[1]+w[2];
        if (!(evidence>0)) return new Call(3,3,0,t,r,"no_evidence");
        for (int i=0;i<3;i++) w[i]/=evidence;
        int winner=w[0]>=w[1]?0:1;
        if (w[2]>w[winner]) winner=2;
        double second=Math.max(w[(winner+1)%3],w[(winner+2)%3]);
        float confidence=rising((float)Math.log10(w[winner]/(second+Double.MIN_VALUE)),0,2);
        Cluster z=groups[winner];
        float angular=switch(winner) {
            case 0 -> falling(t,z.theta+2*z.dt,z.theta+6*z.dt);
            case 1 -> falling(Math.abs((t-z.theta)/z.dt),2,6);
            default -> rising(t,z.theta-6*z.dt,z.theta-2*z.dt);
        };
        float radial=rising(r,0,.1f)*rising(r,0,z.r/10)*rising(r,z.r-6*z.dr,z.r-2*z.dr)
                *falling(r,z.r+6*z.dr,z.r+12*z.dr);
        float raw=confidence*m.score*angular*radial*m.adjustment;
        double d=(raw-1.08)/.504;
        float score=(float)(Math.pow(raw,.35)*(1/(1+Math.pow(d*d,1.71))));
        if (!Float.isFinite(score)) throw new IllegalArgumentException("Non-finite genotype confidence");
        int type=score<cutoff ? 3:winner;
        return new Call(winner,type,score,t,r,type==3?"below_cutoff":"called");
    }

    private static String id(String raw,String name) throws IOException {
        if (raw.isBlank() || raw.indexOf('"')>=0 || raw.chars().anyMatch(c->Character.isWhitespace(c) || Character.isISOControl(c)))
            throw new IOException("Use a nonempty "+name+" without quotes or whitespace");
        return raw;
    }

    private static float field(CSVRecord row,String key) throws IOException {
        return number32(row.get(key),key+" for "+row.get("marker"));
    }
    static Map<String,Model> readModels(Path path) throws IOException {
        var data=new HashMap<String,Model>();
        var fmt=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreSurroundingSpaces(false).setDuplicateHeaderMode(org.apache.commons.csv.DuplicateHeaderMode.DISALLOW).get();
        try (var reader=textReader(path);var records=fmt.parse(reader)) {
            for (var row:records) {
                if (!row.isConsistent()) throw new IOException("Incomplete model row "+row.getRecordNumber());
                String key=id(row.get("marker"),"marker");
                Cluster[] groups=new Cluster[3];
                for (int i=0;i<3;i++) {
                    String prefix=PREFIX[i];
                    groups[i]=new Cluster(Integer.parseInt(row.get(prefix+"_n")),field(row,prefix+"_theta_mean"),
                        field(row,prefix+"_theta_dev"),field(row,prefix+"_r_mean"),field(row,prefix+"_r_dev"));
                }
                float score=row.get("gentrain_score").equals("NaN")?Float.NaN:field(row,"gentrain_score");
                Model m=model(score,field(row,"intensity_threshold"),groups);
                if (data.put(key,m)!=null) throw new IOException("Duplicate model "+key);
            }
        }
        if (data.isEmpty()) throw new IOException("Supply at least one trained marker");
        return data;
    }

    private static List<String> samples(String line) throws IOException {
        if (line==null || !line.startsWith("Name\tChr\tPosition\tintensity_only\t"))
            throw new IOException("Use Name, Chr, Position, intensity_only followed by normalized sample.X and sample.Y columns");
        String[] h=line.split("\t",-1);
        if (h.length<6 || h.length%2!=0) throw new IOException("Incomplete intensity pairs");
        var names=new LinkedHashSet<String>();
        for (int j=4;j<h.length;j+=2) {
            if (!h[j].endsWith(".X")) throw new IOException("Expected sample.X at column "+(j+1));
            String sample=id(h[j].substring(0,h[j].length()-2),"sample");
            if (!h[j+1].equals(sample+".Y") || !names.add(sample))
                throw new IOException("Duplicate or mismatched X and Y pair for "+sample);
        }
        return List.copyOf(names);
    }

    private static void analyze(Map<String,String> opt,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        Path file=Path.of(required(opt,"input"));
        if (!Files.isRegularFile(file)) throw new Unavailable("Restore the normalized --input file");
        boolean egt=opt.containsKey("egt");
        if (egt==opt.containsKey("clusters")) throw new IOException("Supply exactly one of --egt and --clusters");
        Path model=Path.of(required(opt,egt?"egt":"clusters"));
        if (!Files.isRegularFile(model)) throw new Unavailable("Supply a readable matching EGT model or cluster export");
        String a=hash(file),b=hash(model);
        float cutoff=number32(opt.getOrDefault("cutoff","0.15"),"cutoff");
        if (cutoff<=0 || cutoff>1) throw new IOException("Require 0 < cutoff <= 1");
        if (egt) GentrainClusters.run(opt,dir,manifest,warnings);
        var models=readModels(egt?dir.resolve("clusters.tsv"):model);
        if (egt) Files.delete(dir.resolve("clusters.tsv"));
        manifest.put("input_sha256",a);
        manifest.put(egt?"egt_sha256":"clusters_sha256",b);
        manifest.put("cutoff",cutoff);
        var seen=new HashSet<String>();
        int assayed=0;
        long untrained=0,excluded=0,weak=0,missing=0;
        try (var reader=textReader(file);
             var assay=Files.newBufferedWriter(dir.resolve("assay.txt"));
             var zcall=Files.newBufferedWriter(dir.resolve("zcall.tsv"));
             var scores=output(dir,"calls.tsv","marker","sample","genotype","GC Score","theta","r","candidate","reason");
             var summary=output(dir,"samples.tsv","sample","assayed","called","call_rate","below_98_percent")) {
            List<String> ids=samples(reader.readLine());
            int[] counts=new int[ids.size()];
            Files.write(dir.resolve("roster.txt"),ids);
            zcall.write("Name\tChr\tPosition");
            for (String sample:ids) zcall.write("\t"+sample+".GType\t"+sample+".X\t"+sample+".Y");
            zcall.write('\n');
            for (String line;(line=reader.readLine())!=null;) {
                String[] v=line.split("\t",-1);
                if (v.length!=4+ids.size()*2) throw new IOException("Check the field count at marker row "+(seen.size()+1));
                String marker=id(v[0],"marker"),chr=id(v[1],"chromosome");
                if (!seen.add(marker) || Long.parseLong(v[2])<0)
                    throw new IOException("Duplicate marker or negative position at "+marker);
                boolean only=switch (v[3]) {
                    case "0" -> false;
                    case "1" -> true;
                    default -> throw new IOException("Expected 0 or 1 for intensity_only at "+marker);
                };
                if (only) {excluded++;continue;}
                Model fitted=models.get(marker);
                if (fitted==null) throw new IOException("Marker absent from cluster model: "+marker);
                assayed++;
                assay.write(marker+"\n");
                zcall.write(marker+"\t"+chr+"\t"+v[2]);
                for (int i=0;i<ids.size();i++) {
                    float x=number32(v[4+i*2],"X at "+marker),y=number32(v[5+i*2],"Y at "+marker);
                    Call result=call(fitted,x,y,cutoff);
                    if (result.genotype!=3) counts[i]++;
                    else if (result.reason.equals("missing_training_score") || result.reason.equals("untrained") || result.reason.equals("no_evidence")) untrained++;
                    else if (result.reason.equals("zero_signal")) missing++;
                    else weak++;
                    String gt=TYPES[result.genotype];
                    scores.printRecord(marker,ids.get(i),gt,result.score,
                            Float.isFinite(result.theta)?result.theta:"NA",Float.isFinite(result.r)?result.r:"NA",
                            TYPES[result.candidate],result.reason);
                    zcall.write("\t"+gt+"\t"+x+"\t"+y);
                }
                zcall.write('\n');
            }
            if (assayed==0) throw new IOException("No genotype assays in the batch");
            for (int i=0;i<ids.size();i++)
                summary.printRecord(ids.get(i),assayed,counts[i],counts[i]/(double)assayed,100L*counts[i]<98L*assayed);
            manifest.put("samples",ids.size());
        }
        if (!hash(file).equals(a) || !hash(model).equals(b)) throw new IOException("Input or cluster model changed");
        manifest.put("assayed",assayed);
        manifest.put("intensity_only_excluded",excluded);
        manifest.put("low_score_or_intensity",weak);
        if (excluded>0) warnings.add("Excluded "+excluded+" intensity-only probes from all genotype products. Review the assay list.");
        if (missing>0) warnings.add(missing+" zero-signal entries are NC. Check batch normalization before using zCall.");
        if (untrained>0) warnings.add(untrained+" entries lack usable cluster evidence. Check the matching training model before using zCall.");
    }
}
